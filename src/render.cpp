// snow::render for the bee film: OptiX host. Context, pipeline, denoiser and buffers live for the whole process. Units and materials: render_params.h.
// Environment: SNOW_SPP overrides spp, SNOW_DEPTH bounces (8), SNOW_FUR_BOUNCES (16), SNOW_WAX steps inside wax (48), SNOW_CLAMP (8) and SNOW_CLAMP_DIRECT (60) firefly limits,
// SNOW_DENOISE 0..1 (1), SNOW_DENOISE_FUR denoiser share on hair (1; lower keeps raw strand detail and its grain), SNOW_CLOUD 0..1 (.7), SNOW_RAYS, SNOW_FOG mm (overrides when the scene has none), SNOW_EV stops (0), SNOW_BLOOM (.035),
// SNOW_CONTRAST (1.28), SNOW_SLOPE (1.03), SNOW_SAT (1.23), SNOW_LINEAR=1 also writes <output>.pfm, SNOW_AOV=1 writes albedo and normal, SNOW_SEED, SNOW_QUIET=1, SNOW_VALIDATE=1,
// BEE_LENS_NEAR mm in front of a gliding lens (renderShutter) that ride along with it and stay sharp (0 = off).
// SNOW_CURVE 0 swept segments / 1 cubic / 2 cubic rocaps, SNOW_SEGS (5) per strand.
#include <cuda_runtime.h>
#include <optix.h>
#include <optix_function_table_definition.h>
#include <optix_stack_size.h>
#include <optix_stubs.h>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <omp.h>
#include <stdexcept>
#include "render_params.h"
#include "snow.hpp"
extern "C" const unsigned char kSnowDevice[]; extern "C" const unsigned long long kSnowDeviceSize;
namespace snow {
namespace {
static_assert(sizeof(GMat) == sizeof(Mat) && sizeof(V) == sizeof(float3));
[[noreturn]] void die(const std::string& m) { throw std::runtime_error("snow::render: " + m); }
#define CU(x) do { cudaError_t e_ = (x); if (e_ != cudaSuccess) die(std::string(#x) + ": " + cudaGetErrorString(e_)); } while (0)
#define OX(x) do { OptixResult r_ = (x); if (r_ != OPTIX_SUCCESS) die(std::string(#x) + ": " + optixGetErrorName(r_)); } while (0)
double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
float env(const char* n, float d) { const char* s = std::getenv(n); return s && *s ? std::strtof(s, nullptr) : d; }
float3 f3(V a) { return {a.x, a.y, a.z}; }
struct Buf {
  void* p = nullptr; size_t cap = 0;
  void* need(size_t n) { if (n > cap) { if (p) CU(cudaFree(p)); p = nullptr; cap = n + n / 6 + 256; if (cudaMalloc(&p, cap) != cudaSuccess) { size_t f = 0, t = 0; cudaMemGetInfo(&f, &t); die("out of GPU memory: wanted " + std::to_string(cap >> 20) + " MB, free " + std::to_string(f >> 20) + " MB"); } } return p; }
  template <class T> T* put(const T* d, size_t n) { need(std::max<size_t>(n, 1) * sizeof(T)); if (n) CU(cudaMemcpy(p, d, n * sizeof(T), cudaMemcpyHostToDevice)); return static_cast<T*>(p); }
  template <class T> T* put(const std::vector<T>& v) { return put(v.data(), v.size()); }
  template <class T> T* as() const { return static_cast<T*>(p); }
  CUdeviceptr d() const { return reinterpret_cast<CUdeviceptr>(p); }
  void* exact(size_t n) { drop(); CU(cudaMalloc(&p, n)); cap = n; return p; }
  void drop() { if (p) CU(cudaFree(p)); p = nullptr; cap = 0; }
};
template <class F> void par(size_t n, F f) {
#pragma omp parallel for schedule(static) num_threads(std::min(24, omp_get_max_threads())) if (n > 20000)
  for (long long i = 0; i < (long long)n; i++) f(size_t(i));
}
int cls(int k) { return k == LIGHT ? 2 : opaqueKind(k) ? 0 : 1; }
// Mat.spec may carry a moment of the shutter: spec + 100 * N + k
struct Moment { int n = 1, k = 0; };
constexpr size_t REC = OPTIX_SBT_RECORD_HEADER_SIZE;

struct Renderer {
  OptixDeviceContext ctx = nullptr; OptixPipeline pipe = nullptr; OptixShaderBindingTable sbt{}; OptixDenoiser den = nullptr; OptixDenoiserSizes ds{}; int dw = 0, dh = 0; int mode = 0, segs = 5;
  Buf sbtB, param, tmp, ias[MAX_POSE], inst, firstB; std::vector<Buf> gas; Buf triP, triB, triM, ballB, ballM, cpB, cpI, segV, segI, furM, lightB, triL, ballL, hdr, alb, nrm, img[3], out, dst, dsc, inten;
  std::vector<GTri> tris; std::vector<GMat> tm, bm, fm; std::vector<float3> tp; std::vector<float4> bl, cp; std::vector<unsigned> ci; std::vector<GLight> li; std::vector<int> tl, bll;
  OptixPrimitiveType curveType() const { return mode == 0 ? OPTIX_PRIMITIVE_TYPE_ROUND_LINEAR : mode == 2 ? OPTIX_PRIMITIVE_TYPE_ROUND_CUBIC_BEZIER_ROCAPS : OPTIX_PRIMITIVE_TYPE_ROUND_CUBIC_BEZIER; }
  static constexpr unsigned kBuild = OPTIX_BUILD_FLAG_PREFER_FAST_TRACE;

  Renderer() {
    mode = int(env("SNOW_CURVE", 0)); segs = std::clamp(int(env("SNOW_SEGS", 5)), 1, 16); CU(cudaSetDevice(0)); CU(cudaFree(nullptr)); OX(optixInit()); OptixDeviceContextOptions co{}; co.logCallbackLevel = 3; co.logCallbackFunction = [](unsigned l, const char* t, const char* m, void*) { std::fprintf(stderr, "[optix %u %s] %s\n", l, t, m); };
    if (env("SNOW_VALIDATE", 0) > 0) co.validationMode = OPTIX_DEVICE_CONTEXT_VALIDATION_MODE_ALL; OX(optixDeviceContextCreate(nullptr, &co, &ctx));
    OptixModuleCompileOptions mo{}; mo.optLevel = OPTIX_COMPILE_OPTIMIZATION_LEVEL_3; mo.debugLevel = OPTIX_COMPILE_DEBUG_LEVEL_NONE;
    OptixPipelineCompileOptions po{}; po.traversableGraphFlags = OPTIX_TRAVERSABLE_GRAPH_FLAG_ALLOW_SINGLE_LEVEL_INSTANCING; po.numPayloadValues = 0; po.numAttributeValues = 2; po.pipelineLaunchParamsVariableName = "P";
    po.usesPrimitiveTypeFlags = unsigned(OPTIX_PRIMITIVE_TYPE_FLAGS_TRIANGLE | OPTIX_PRIMITIVE_TYPE_FLAGS_SPHERE | (mode == 0 ? OPTIX_PRIMITIVE_TYPE_FLAGS_ROUND_LINEAR : mode == 2 ? OPTIX_PRIMITIVE_TYPE_FLAGS_ROUND_CUBIC_BEZIER_ROCAPS : OPTIX_PRIMITIVE_TYPE_FLAGS_ROUND_CUBIC_BEZIER));
    char log[4096]; size_t ln = sizeof log; OptixModule mod = nullptr, isB = nullptr, isC = nullptr; OptixResult r = optixModuleCreate(ctx, &mo, &po, reinterpret_cast<const char*>(kSnowDevice), kSnowDeviceSize, log, &ln, &mod); if (r != OPTIX_SUCCESS) die(std::string("module: ") + optixGetErrorName(r) + "\n" + log);
    OptixBuiltinISOptions io{}; io.builtinISModuleType = OPTIX_PRIMITIVE_TYPE_SPHERE; io.buildFlags = kBuild; OX(optixBuiltinISModuleGet(ctx, &mo, &po, &io, &isB)); io.builtinISModuleType = curveType(); io.curveEndcapFlags = OPTIX_CURVE_ENDCAP_DEFAULT; OX(optixBuiltinISModuleGet(ctx, &mo, &po, &io, &isC));
    OptixProgramGroupDesc d[6]{}; OptixProgramGroup g[6]{}; d[5].kind = OPTIX_PROGRAM_GROUP_KIND_RAYGEN; d[5].raygen = {mod, "__raygen__tess"}; d[0].kind = OPTIX_PROGRAM_GROUP_KIND_RAYGEN; d[0].raygen = {mod, "__raygen__path"}; d[1].kind = OPTIX_PROGRAM_GROUP_KIND_MISS; d[1].miss = {mod, "__miss__none"};
    for (int i = 2; i < 5; i++) { d[i].kind = OPTIX_PROGRAM_GROUP_KIND_HITGROUP; d[i].hitgroup.moduleIS = i == 3 ? isB : i == 4 ? isC : nullptr; }
    OptixProgramGroupOptions go{}; ln = sizeof log; r = optixProgramGroupCreate(ctx, d, 6, &go, log, &ln, g); if (r != OPTIX_SUCCESS) die(std::string("groups: ") + log);
    OptixPipelineLinkOptions lo{}; lo.maxTraceDepth = 1; ln = sizeof log; r = optixPipelineCreate(ctx, &po, &lo, g, 6, log, &ln, &pipe); if (r != OPTIX_SUCCESS) die(std::string("pipeline: ") + log);
    OptixStackSizes ss{}; for (auto q : g) OX(optixUtilAccumulateStackSizes(q, &ss, pipe)); unsigned a, b, c; OX(optixUtilComputeStackSizes(&ss, 1, 0, 0, &a, &b, &c)); OX(optixPipelineSetStackSize(pipe, a, b, c, 2));
    std::vector<char> rec(REC * 6); for (int i = 0; i < 6; i++) OX(optixSbtRecordPackHeader(g[i], rec.data() + REC * i)); sbtB.put(rec);
    sbt.raygenRecord = sbtB.d(); sbt.missRecordBase = sbtB.d() + REC; sbt.missRecordStrideInBytes = REC; sbt.missRecordCount = 1; sbt.hitgroupRecordBase = sbtB.d() + 2 * REC; sbt.hitgroupRecordStrideInBytes = REC; sbt.hitgroupRecordCount = 3;
  }
  // ---- image maps: P6 files with full mip chains, cached by path
  struct Img { cudaTextureObject_t t; int w, h; }; std::map<std::string, Img> images;
  Img image(const std::string& path, bool srgb) {
    if (path.empty()) return {0, 0, 0}; auto it = images.find(path); if (it != images.end()) return it->second; double t0 = now(); FILE* f = std::fopen(path.c_str(), "rb"); if (!f) die("cannot open texture " + path); int w = 0, h = 0, mx = 0; if (std::fscanf(f, "P6 %d %d %d", &w, &h, &mx) != 3 || mx != 255 || w < 1 || h < 1) die("texture is not 8-bit P6: " + path); std::fgetc(f);
    std::vector<unsigned char> raw(size_t(w) * h * 3); if (std::fread(raw.data(), 1, raw.size(), f) != raw.size()) die("short texture " + path); std::fclose(f);
    std::vector<uchar4> a(size_t(w) * h), b; par(a.size(), [&](size_t i) { a[i] = {raw[3 * i], raw[3 * i + 1], raw[3 * i + 2], 255}; }); float lin[256]; unsigned char enc[4097]; for (int i = 0; i < 256; i++) { float x = i / 255.f; lin[i] = !srgb ? x : x <= .04045f ? x / 12.92f : std::pow((x + .055f) / 1.055f, 2.4f); } for (int i = 0; i <= 4096; i++) { float x = i / 4096.f; x = !srgb ? x : x <= .0031308f ? x * 12.92f : 1.055f * std::pow(x, 1 / 2.4f) - .055f; enc[i] = (unsigned char)(x * 255 + .5f); }
    int n = 1; while (std::max(w, h) >> n) n++; auto cd = cudaCreateChannelDesc<uchar4>(); cudaMipmappedArray_t arr; CU(cudaMallocMipmappedArray(&arr, &cd, cudaExtent{size_t(w), size_t(h), 0}, n));
    for (int l = 0, x = w, y = h; l < n; l++) {
      cudaArray_t v; CU(cudaGetMipmappedArrayLevel(&v, arr, l)); CU(cudaMemcpy2DToArray(v, 0, 0, a.data(), size_t(x) * 4, size_t(x) * 4, y, cudaMemcpyHostToDevice)); int X = std::max(1, x / 2), Y = std::max(1, y / 2); b.resize(size_t(X) * Y);
      par(b.size(), [&](size_t i) { int u = int(i % X) * 2, q = int(i / X) * 2; float s[3] = {0, 0, 0}; for (int k = 0; k < 4; k++) { const uchar4& p = a[size_t(std::min(q + (k >> 1), y - 1)) * x + std::min(u + (k & 1), x - 1)]; s[0] += lin[p.x]; s[1] += lin[p.y]; s[2] += lin[p.z]; } auto e = [&](float c) { return enc[int(c * 1024 + .5f)]; }; b[i] = {e(s[0]), e(s[1]), e(s[2]), 255}; }); a.swap(b); x = X; y = Y;
    }
    cudaResourceDesc rd{}; rd.resType = cudaResourceTypeMipmappedArray; rd.res.mipmap.mipmap = arr; cudaTextureDesc td{}; td.addressMode[0] = td.addressMode[1] = cudaAddressModeWrap; td.filterMode = td.mipmapFilterMode = cudaFilterModeLinear; td.readMode = cudaReadModeNormalizedFloat; td.normalizedCoords = 1; td.sRGB = srgb; td.maxMipmapLevelClamp = float(n - 1); td.maxAnisotropy = 1;
    Img o{0, w, h}; CU(cudaCreateTextureObject(&o.t, &rd, &td, nullptr)); std::fprintf(stderr, "texture %s %d x %d, %.1fs\n", path.c_str(), w, h, now() - t0); return images[path] = o;
  }
  struct MeshBuf { std::shared_ptr<const TexSource> src; Buf index, uv, part, p, n, mats, gas; } mesh[MAX_MESH];
  OptixTraversableHandle build(const OptixBuildInput& in, Buf& o, unsigned flags) {
    OptixAccelBuildOptions b{}; b.buildFlags = flags; b.operation = OPTIX_BUILD_OPERATION_BUILD; b.motionOptions.numKeys = 1; OptixAccelBufferSizes s{}; OX(optixAccelComputeMemoryUsage(ctx, &b, &in, 1, &s));
    tmp.need(s.tempSizeInBytes + 128); o.need(s.outputSizeInBytes + 128); OptixTraversableHandle h = 0; OX(optixAccelBuild(ctx, 0, &b, &in, 1, tmp.d(), tmp.cap, o.d(), o.cap, &h, nullptr, 0)); return h;
  }
  // ---- sets that stand still (SNOW_STATIC_CACHE=1): uploaded and built once, then only instanced
  struct FixedBuf { std::shared_ptr<const Frozen> src; Buf tri, mat, gas; OptixTraversableHandle h = 0; void drop() { tri.drop(); mat.drop(); gas.drop(); h = 0; src.reset(); } } fixed[MAX_FIXED];
  void upload(const std::shared_ptr<const Frozen>& src, FixedBuf& b) {
    const std::vector<Tri>& v = src->tris; const size_t n = v.size(), step = size_t(1) << 20; double t0 = now(); for (auto& t : v) if (cls(t.mat.kind) || t.mat.spec >= 100) die("fixed triangles must be opaque and still");
    Buf pos, temp, raw, size; b.tri.exact(n * sizeof(GTri)); b.mat.exact(n * sizeof(GMat)); pos.exact(n * 36); std::vector<GTri> a(std::min(n, step)); std::vector<GMat> m(a.size()); std::vector<float3> p(3 * a.size());
    for (size_t o = 0; o < n; o += step) { size_t k = std::min(step, n - o); par(k, [&](size_t i) { const Tri& t = v[o + i]; std::memcpy(&a[i], &t, sizeof(GTri)); std::memcpy(&m[i], &t.mat, sizeof(GMat)); std::memcpy(&p[3 * i], &t, 36); });
      CU(cudaMemcpy(b.tri.as<GTri>() + o, a.data(), k * sizeof(GTri), cudaMemcpyHostToDevice)); CU(cudaMemcpy(b.mat.as<GMat>() + o, m.data(), k * sizeof(GMat), cudaMemcpyHostToDevice)); CU(cudaMemcpy(pos.as<float3>() + 3 * o, p.data(), k * 36, cudaMemcpyHostToDevice)); }
    unsigned fl[1] = {OPTIX_GEOMETRY_FLAG_DISABLE_ANYHIT}; OptixBuildInput in{}; in.type = OPTIX_BUILD_INPUT_TYPE_TRIANGLES; auto& t = in.triangleArray; CUdeviceptr vp = pos.d(); t.vertexBuffers = &vp; t.numVertices = unsigned(n * 3); t.vertexFormat = OPTIX_VERTEX_FORMAT_FLOAT3; t.vertexStrideInBytes = 12; t.flags = fl; t.numSbtRecords = 1;
    OptixAccelBuildOptions o{}; o.buildFlags = kBuild | OPTIX_BUILD_FLAG_ALLOW_COMPACTION; o.operation = OPTIX_BUILD_OPERATION_BUILD; o.motionOptions.numKeys = 1; OptixAccelBufferSizes s{}; OX(optixAccelComputeMemoryUsage(ctx, &o, &in, 1, &s)); temp.exact(s.tempSizeInBytes); raw.exact(s.outputSizeInBytes); size.exact(8);
    OptixAccelEmitDesc e{}; e.type = OPTIX_PROPERTY_TYPE_COMPACTED_SIZE; e.result = size.d(); OX(optixAccelBuild(ctx, 0, &o, &in, 1, temp.d(), temp.cap, raw.d(), raw.cap, &b.h, &e, 1)); CU(cudaDeviceSynchronize()); size_t c = 0; CU(cudaMemcpy(&c, size.p, 8, cudaMemcpyDeviceToHost)); temp.drop(); pos.drop();
    if (c && c < raw.cap) { b.gas.exact(c); OX(optixAccelCompact(ctx, 0, b.h, b.gas.d(), b.gas.cap, &b.h)); CU(cudaDeviceSynchronize()); raw.drop(); } else std::swap(b.gas, raw);
    size.drop(); b.src = src; if (env("SNOW_QUIET", 0) <= 0) std::fprintf(stderr, "fixed set: %zu tris kept on the GPU, %zu MB, %.2fs\n", n, (b.tri.cap + b.mat.cap + b.gas.cap) >> 20, now() - t0);
  }
  void fix(const Scene& S, Launch& L, OptixTraversableHandle* h) {
    if (S.fixed.size() > MAX_FIXED) die("too many fixed sets"); auto wanted = [&](const FixedBuf& b) { for (auto& f : S.fixed) if (f == b.src) return true; return false; };
    for (auto& b : fixed) if (b.src && !wanted(b)) b.drop();  // the film has left this place: free it before the next one is built
    for (size_t k = 0; k < S.fixed.size(); k++) { FixedBuf* at = nullptr; for (auto& b : fixed) if (b.src == S.fixed[k]) at = &b; if (!at) { for (auto& b : fixed) if (!b.src) { at = &b; break; } if (!at) die("no room for a fixed set"); upload(S.fixed[k], *at); } L.fixedTri[k] = at->tri.as<GTri>(); L.fixedMat[k] = at->mat.as<GMat>(); h[k] = at->h; }
  }
  void launch(const Launch& L, int rg, unsigned w, unsigned h, unsigned d = 1) { param.put(&L, 1); OptixShaderBindingTable s = sbt; if (rg) s.raygenRecord = sbtB.d() + (4 + rg) * REC; OX(optixLaunch(pipe, 0, param.d(), sizeof L, &s, w, h, d)); CU(cudaDeviceSynchronize()); }
  void denoise(int w, int h) {
    if (w != dw || h != dh) {
      if (den) optixDenoiserDestroy(den); OptixDenoiserOptions o{}; o.guideAlbedo = 1; o.guideNormal = 1; o.denoiseAlpha = OPTIX_DENOISER_ALPHA_MODE_COPY; OX(optixDenoiserCreate(ctx, OPTIX_DENOISER_MODEL_KIND_HDR, &o, &den)); OX(optixDenoiserComputeMemoryResources(den, w, h, &ds));
      dst.need(ds.stateSizeInBytes); dsc.need(std::max(ds.withoutOverlapScratchSizeInBytes, ds.computeIntensitySizeInBytes)); inten.need(16); OX(optixDenoiserSetup(den, 0, w, h, dst.d(), ds.stateSizeInBytes, dsc.d(), dsc.cap)); dw = w; dh = h;
    }
    auto im = [&](Buf& b) { OptixImage2D i{}; i.data = b.d(); i.width = w; i.height = h; i.rowStrideInBytes = w * 16; i.pixelStrideInBytes = 16; i.format = OPTIX_PIXEL_FORMAT_FLOAT4; return i; };
    OptixDenoiserLayer l{}; l.input = im(img[0]); l.output = im(out); OptixDenoiserGuideLayer g{}; g.albedo = im(img[1]); g.normal = im(img[2]); OX(optixDenoiserComputeIntensity(den, 0, &l.input, inten.d(), dsc.d(), dsc.cap));
    OptixDenoiserParams p{}; p.hdrIntensity = inten.d(); OX(optixDenoiserInvoke(den, 0, &p, dst.d(), ds.stateSizeInBytes, &g, &l, 1, 0, 0, dsc.d(), dsc.cap));
  }
  void scene(const Scene& S, Launch& L) {
    size_t nt = S.tris.size(), nb = S.balls.size(), ns = S.strands.size(); std::vector<unsigned> ti(nt), bi(nb), si(ns);
    // A part is one class at one moment of the shutter: a run of primitives with its own acceleration structure. Still parts come first within a class, and order is kept inside a part.
    struct Part { int type, cls; Moment m; size_t at = 0, n = 0; }; std::vector<Part> parts; size_t emit[2] = {nt, nb};
    auto split = [&](int type, std::vector<unsigned>& ix, auto& v) {
      std::vector<unsigned> key(v.size()); par(v.size(), [&](size_t i) { int c = cls(v[i].mat.kind); unsigned q = 0; if (v[i].mat.spec >= 100 && c < 2) { int z = int(v[i].mat.spec); q = z / 100 <= MAX_POSE && z % 100 < z / 100 ? unsigned(z) : 9999u; } key[i] = unsigned(c) * 10000u + q; });
      std::vector<size_t> cnt(30000), at(30000); for (unsigned k : key) cnt[k]++; size_t sum = 0;
      for (int c = 0; c < 3; c++) { if (type < 2 && c == 2) emit[type] = sum; for (unsigned q = 0; q < 10000; q++) { unsigned k = unsigned(c) * 10000u + q; if (!cnt[k]) continue; if (q == 9999) die("bad pose in Mat.spec: use spec + 100 * N + k with k < N <= " + std::to_string(int(MAX_POSE))); Part p{type, c}; if (q) { p.m.n = int(q / 100); p.m.k = int(q % 100); } p.at = at[k] = sum; p.n = cnt[k]; parts.push_back(p); sum += cnt[k]; } }
      for (size_t i = 0; i < v.size(); i++) ix[i] = unsigned(at[key[i]]++);
    };
    split(0, ti, S.tris); split(1, bi, S.balls); split(2, si, S.strands);
    auto mat = [](GMat& o, const Mat& m) { std::memcpy(&o, &m, sizeof(GMat)); if (m.spec >= 100) o.spec = m.spec - std::floor(m.spec); };
    tris.resize(nt); tm.resize(nt); tp.resize(nt * 3); par(nt, [&](size_t i) { const Tri& t = S.tris[i]; size_t k = ti[i]; std::memcpy(&tris[k], &t, sizeof(GTri)); mat(tm[k], t.mat); std::memcpy(&tp[3 * k], &t, 36); });
    bl.resize(nb); bm.resize(nb); par(nb, [&](size_t i) { const Ball& b = S.balls[i]; bl[bi[i]] = {b.p.x, b.p.y, b.p.z, b.r}; mat(bm[bi[i]], b.mat); });
    cp.resize(ns * 4); fm.resize(ns); par(ns, [&](size_t i) { const Strand& s = S.strands[i]; size_t k = si[i]; const V* p = &s.p0; for (int j = 0; j < 4; j++) cp[4 * k + j] = {p[j].x, p[j].y, p[j].z, std::max(1e-6f, s.r0 + (s.r1 - s.r0) * (j / 3.f))}; mat(fm[k], s.mat); });
    size_t mx = ns; if (ci.size() < mx) { size_t o = ci.size(); ci.resize(mx + mx / 4); for (size_t i = o; i < ci.size(); i++) ci[i] = unsigned(4 * i); cpI.put(ci); }
    // lights
    li.clear(); tl.assign(nt, -1); bll.assign(nb, -1); auto lum = [](float3 c) { return .2126f * c.x + .7152f * c.y + .0722f * c.z; }; double sum = 0;
    auto addL = [&](GLight l, float area) { l.pmf = lum(l.L) * area; if (!(l.pmf > 0)) return -1; sum += l.pmf; li.push_back(l); return int(li.size()) - 1; };
    for (size_t k = emit[0]; k < nt; k++) if (tm[k].kind == LIGHT && tm[k].extra > 0) { const GTri& t = tris[k]; V a{t.a.x, t.a.y, t.a.z}, b{t.b.x, t.b.y, t.b.z}, c{t.c.x, t.c.y, t.c.z}, n{t.na.x + t.nb.x + t.nc.x, t.na.y + t.nb.y + t.nc.y, t.na.z + t.nb.z + t.nc.z}; V e1 = b - a, e2 = c - a, cr = cross(e1, e2); if (dot(cr, n) < 0) std::swap(e1, e2); GLight l{}; l.p = f3((a + b + c) / 3); l.e1 = f3(e1); l.e2 = f3(e2); l.L = tm[k].color; l.r = 0; tl[k] = addL(l, .5f * len(cr)); }
    for (size_t k = emit[1]; k < nb; k++) if (bm[k].kind == LIGHT && bm[k].extra > 0) { GLight l{}; l.p = {bl[k].x, bl[k].y, bl[k].z}; l.r = bl[k].w; l.L = bm[k].color; bll[k] = addL(l, 12.566f * l.r * l.r); }
    double acc = 0; for (auto& l : li) { l.pmf = float(l.pmf / sum); acc += l.pmf; l.cdf = float(acc); } if (!li.empty()) li.back().cdf = 1;
    L.tri = triB.put(tris); L.triMat = triM.put(tm); triP.put(tp); L.ball = ballB.put(bl); L.ballMat = ballM.put(bm); L.cp = cpB.put(cp); L.furMat = furM.put(fm); L.light = lightB.put(li); L.nLight = int(li.size()); L.triLight = triL.put(tl); L.ballLight = ballL.put(bll);
    L.hasPass = 0; int slots = 1; std::vector<int> firsts; for (auto& p : parts) { firsts.push_back(int(p.at)); L.hasPass |= p.cls == 1; slots = std::max(slots, p.m.n); } L.first = firstB.put(firsts); L.nPose = slots;
    L.curveMode = mode ? 1 : 0; L.segs = segs; L.nCurve = int(ns);
    if (ns) {
      segV.need(ns * (segs + 1) * 16); segI.need(ns * segs * 4); L.segV = segV.as<float4>(); L.segI = segI.as<unsigned>(); launch(L, 1, unsigned(ns), 1);
    }
    std::vector<OptixInstance> I; std::vector<Moment> when; auto addI = [&](int id, int part, OptixTraversableHandle h, unsigned vis, Moment m) { OptixInstance i{}; i.transform[0] = i.transform[5] = i.transform[10] = 1; i.instanceId = unsigned(id) | unsigned(part) << ID_BITS; i.sbtOffset = id < ID_COUNT ? id / 3 : 0; i.visibilityMask = vis; i.traversableHandle = h; I.push_back(i); when.push_back(m); };
    unsigned fl[1] = {OPTIX_GEOMETRY_FLAG_DISABLE_ANYHIT}; const unsigned vis[3] = {VIS_OPAQUE, VIS_PASS, VIS_EMIT}; if (gas.size() < parts.size()) gas.resize(parts.size());
    for (size_t g = 0; g < parts.size(); g++) {
      const Part& p = parts[g]; const size_t a = p.at, n = p.n; OptixBuildInput in{}; CUdeviceptr v, w; int id = p.type * 3 + p.cls;
      if (p.type == 0) { in.type = OPTIX_BUILD_INPUT_TYPE_TRIANGLES; auto& t = in.triangleArray; v = triP.d() + a * 36; t.vertexBuffers = &v; t.numVertices = unsigned(n * 3); t.vertexFormat = OPTIX_VERTEX_FORMAT_FLOAT3; t.vertexStrideInBytes = 12; t.flags = fl; t.numSbtRecords = 1; }
      else if (p.type == 1) { in.type = OPTIX_BUILD_INPUT_TYPE_SPHERES; auto& t = in.sphereArray; v = ballB.d() + a * 16; w = v + 12; t.vertexBuffers = &v; t.vertexStrideInBytes = 16; t.numVertices = unsigned(n); t.radiusBuffers = &w; t.radiusStrideInBytes = 16; t.flags = fl; t.numSbtRecords = 1; }
      else {
        in.type = OPTIX_BUILD_INPUT_TYPE_CURVES; auto& t = in.curveArray; t.curveType = curveType(); t.vertexBuffers = &v; t.vertexStrideInBytes = 16; t.widthBuffers = &w; t.widthStrideInBytes = 16; t.indexStrideInBytes = 4; t.flag = fl[0]; t.endcapFlags = OPTIX_CURVE_ENDCAP_DEFAULT;
        if (mode == 0) { v = segV.d(); t.numPrimitives = unsigned(n * segs); t.numVertices = unsigned(ns * (segs + 1)); t.indexBuffer = segI.d() + a * segs * 4; } else { v = cpB.d() + a * 64; t.numPrimitives = unsigned(n); t.numVertices = unsigned(n * 4); t.indexBuffer = cpI.d(); } w = v + 12;
      }
      addI(id, int(g), build(in, gas[g], kBuild), p.type == 2 && !p.cls ? unsigned(VIS_FUR) : vis[p.cls], p.m);
    }
    OptixTraversableHandle fh[MAX_FIXED] = {}; fix(S, L, fh); for (size_t k = 0; k < S.fixed.size(); k++) { addI(ID_FIXED + int(k), 0, fh[k], VIS_OPAQUE, {}); }
    if (S.meshes.size() > MAX_MESH) die("too many meshes");
    for (size_t k = 0; k < S.meshes.size(); k++) {
      const TexMesh& m = S.meshes[k]; MeshBuf& b = mesh[k]; GMesh& g = L.mesh[k]; if (!m.src || m.src->index.empty()) continue; const TexSource& q = *m.src; size_t nf = q.index.size() / 3, nv = m.p.size();
      if (m.n.size() != nv || (!q.uv.empty() && q.uv.size() != 2 * nv) || (!q.part.empty() && q.part.size() != nf) || m.mats.empty()) die("mesh arrays do not match");
      if (b.src != m.src) { unsigned hi = 0; for (unsigned i : q.index) hi = std::max(hi, i); if (hi >= nv) die("mesh index out of range"); for (unsigned char c : q.part) if (c >= m.mats.size()) die("mesh part without a material"); b.index.put(q.index); b.uv.put(q.uv); b.part.put(q.part); b.src = m.src; }
      g.index = b.index.as<uint3>(); g.uv = q.uv.empty() ? nullptr : b.uv.as<float2>(); g.part = q.part.empty() ? nullptr : b.part.as<unsigned char>(); b.p.put(m.p); b.n.put(m.n); g.p = b.p.as<float3>(); g.n = b.n.as<float3>(); b.mats.put(m.mats); g.mats = b.mats.as<GMat>(); g.offset = f3(m.offset); g.bump = m.normalScale; g.wet = m.wet;
      Img c = image(q.color, true), nm = image(q.normal, false), ro = image(q.rough, false); g.color = c.t; g.normal = nm.t; g.rough = ro.t; auto dim = [](const Img& i) { return float2{float(i.w), float(i.h)}; }; g.colorN = dim(c); g.normalN = dim(nm); g.roughN = dim(ro);
      OptixBuildInput in{}; in.type = OPTIX_BUILD_INPUT_TYPE_TRIANGLES; auto& t = in.triangleArray; CUdeviceptr v = b.p.d(); t.vertexBuffers = &v; t.numVertices = unsigned(nv); t.vertexFormat = OPTIX_VERTEX_FORMAT_FLOAT3; t.vertexStrideInBytes = 12; t.indexBuffer = b.index.d(); t.numIndexTriplets = unsigned(nf); t.indexFormat = OPTIX_INDICES_FORMAT_UNSIGNED_INT3; t.indexStrideInBytes = 12; t.flags = fl; t.numSbtRecords = 1;
      addI(ID_MESH + int(k), 0, build(in, b.gas, kBuild), VIS_OPAQUE, {}); auto& i = I.back(); i.transform[3] = m.offset.x; i.transform[7] = m.offset.y; i.transform[11] = m.offset.z;
    }
    // one scene per moment: the still parts plus whatever stands there at that moment
    std::vector<OptixInstance> all; std::vector<std::pair<size_t, size_t>> run; for (int s = 0; s < slots; s++) { size_t a = all.size(); for (size_t i = 0; i < I.size(); i++) if (when[i].k == s * when[i].n / slots) all.push_back(I[i]); run.push_back({a, all.size() - a}); }
    inst.put(all); for (int s = 0; s < slots; s++) { OptixBuildInput in{}; in.type = OPTIX_BUILD_INPUT_TYPE_INSTANCES; in.instanceArray.instances = inst.d() + run[s].first * sizeof(OptixInstance); in.instanceArray.numInstances = unsigned(run[s].second); L.world[s] = build(in, ias[s], OPTIX_BUILD_FLAG_PREFER_FAST_TRACE); }
  }
};

// ---- picture: glare, AgX, sRGB
struct Rgb { float r, g, b; };
void blur(std::vector<Rgb>& a, int w, int h, float s) {
  int R = std::max(1, int(3 * s)); std::vector<float> k(R + 1); float t = 0; for (int i = 0; i <= R; i++) { k[i] = std::exp(-.5f * i * i / (s * s)); t += i ? 2 * k[i] : k[i]; } for (auto& x : k) x /= t; std::vector<Rgb> b(a.size());
  for (int p = 0; p < 2; p++) {
#pragma omp parallel for num_threads(std::min(24, omp_get_max_threads()))
    for (int y = 0; y < h; y++) for (int x = 0; x < w; x++) { Rgb c{0, 0, 0}; for (int i = -R; i <= R; i++) { const Rgb& q = p ? b[size_t(std::clamp(y + i, 0, h - 1)) * w + x] : a[size_t(y) * w + std::clamp(x + i, 0, w - 1)]; float f = k[std::abs(i)]; c.r += q.r * f; c.g += q.g * f; c.b += q.b * f; } (p ? a : b)[size_t(y) * w + x] = c; }
  }
}
Rgb agx(Rgb c) {  // Sobotka's AgX, Wrensch's fit, with a light film contrast. Middle grey stays middle grey
  auto mul = [](const float* m, Rgb v) { return Rgb{m[0] * v.r + m[1] * v.g + m[2] * v.b, m[3] * v.r + m[4] * v.g + m[5] * v.b, m[6] * v.r + m[7] * v.g + m[8] * v.b}; };
  static const float A[9] = {.842479062253094f, .0784335999999992f, .0792237451477643f, .0423282422610123f, .878468636469772f, .0791661274605434f, .0423756549057051f, .0784336f, .879142973793104f};
  static const float B[9] = {1.19687900512017f, -.0980208811401368f, -.0990297440797205f, -.0528968517574562f, 1.15190312990417f, -.0989611768448433f, -.0529716355144438f, -.0980434501171241f, 1.15107367264116f};
  c = mul(A, c); auto f = [](float x) { x = std::clamp((std::log2(std::max(x, 1e-10f)) + 12.47393f) / (4.026069f + 12.47393f), 0.f, 1.f); float x2 = x * x, x4 = x2 * x2; return 15.5f * x4 * x2 - 40.14f * x4 * x + 31.96f * x4 - 6.868f * x2 * x + .4298f * x2 + .1191f * x - .00232f; };
  c = {f(c.r), f(c.g), f(c.b)}; static const float P = env("SNOW_CONTRAST", 1.28f), S = env("SNOW_SAT", 1.23f), G = env("SNOW_SLOPE", 1.03f); auto l = [](float x) { return std::pow(std::max(x * G, 0.f), P); }; c = {l(c.r), l(c.g), l(c.b)}; float y = .2126f * c.r + .7152f * c.g + .0722f * c.b; c = {y + (c.r - y) * S, y + (c.g - y) * S, y + (c.b - y) * S};
  return mul(B, c);  // display-encoded (sRGB)
}
void writePfm(const std::string& p, int w, int h, const float4* d) { FILE* f = std::fopen(p.c_str(), "wb"); if (!f) die("cannot write " + p); std::fprintf(f, "PF\n%d %d\n-1.0\n", w, h); for (int y = h - 1; y >= 0; y--) for (int x = 0; x < w; x++) std::fwrite(&d[size_t(y) * w + x], 4, 3, f); std::fclose(f); }
}  // namespace

// renderMoment: average n scenes, each built at its own time, into one exposure. Blurs everything that moves, the camera included, at the price of n builds.
// Call with i = 0..n-1 in order; the picture is written on the last call. spp is the total for the frame.
static void expose(const Scene& S, const Frame& fr, const Cam* open, const Cam* close, int i, int n, int w, int h, int spp, const std::string& output) {
  static Renderer* R = new Renderer(); if (w < 16 || h < 16) die("bad image size"); spp = std::max(1, int(env("SNOW_SPP", float(spp)))); if (n < 1 || i < 0 || i >= n) die("bad moment"); const int s0 = int((long long)spp * i / n), s1 = int((long long)spp * (i + 1) / n); double t0 = now(); size_t N = size_t(w) * h;
  Launch L{};
  const Cam& c = S.cam; const Lighting& q = S.light; V f = norm(c.aim - c.eye), r = norm(cross(f, c.up)), u = cross(r, f);
  L.eye = f3(c.eye); L.fwd = f3(f); L.right = f3(r); L.up = f3(u); L.tanY = std::tan(.5f * c.vfov * .01745329252f); L.lens = c.aperture; L.focus = c.focus > 0 ? c.focus : len(c.aim - c.eye); L.width = w; L.height = h;
  if (open && close) { auto ax = [](const Cam& k, V* a) { a[0] = norm(k.aim - k.eye); a[1] = norm(cross(a[0], k.up)); a[2] = cross(a[1], a[0]); }; V a[3], b[3]; ax(*open, a); ax(*close, b); L.eye = f3((open->eye + close->eye) * .5f); L.fwd = f3(norm(a[0] + b[0])); L.right = f3(norm(a[1] + b[1])); L.up = f3(norm(a[2] + b[2])); L.dEye = f3(close->eye - open->eye); L.dFwd = f3(b[0] - a[0]); L.dRight = f3(b[1] - a[1]); L.dUp = f3(b[2] - a[2]); L.moving = 1; L.near = std::max(env("BEE_LENS_NEAR", 0), 0.f); L.nEye = f3(c.eye); L.nFwd = f3(f); L.nRight = f3(r); L.nUp = f3(u); }
  L.seed = unsigned(fr.index) * 7919u + unsigned(env("SNOW_SEED", 1));
  L.furBounces = int(env("SNOW_FUR_BOUNCES", 16)); L.maxDepth = int(env("SNOW_DEPTH", 8)); L.waxSteps = int(env("SNOW_WAX", 48)); L.clampInd = env("SNOW_CLAMP", 8); L.clampDir = env("SNOW_CLAMP_DIRECT", 60); L.fogDist = q.fog > 0 ? q.fog : env("SNOW_FOG", 0); L.drift = std::max(q.drift, 0.f); L.driftY = q.driftY; L.driftH = std::max(q.driftH, .01f); L.fogColor = f3(q.fogColor); L.rays = L.fogDist > 0 ? std::max(env("SNOW_RAYS", q.rays), 0.f) : 0.f; L.raysEvery = spp >= 16 ? 2 : 1;
  V s = norm(q.sun), sa = norm(cross(std::fabs(s.y) < .9f ? V{0, 1, 0} : V{1, 0, 0}, s)), sb = cross(s, sa); float rad = std::clamp(q.sunRadius, .002f, .5f), cs = std::cos(rad), om = 6.2831853f * 2 * std::sin(rad / 2) * std::sin(rad / 2); bool on = q.sunRGB.x + q.sunRGB.y + q.sunRGB.z > 0;
  L.sun = f3(s); L.sunT = f3(sa); L.sunB = f3(sb); L.sunE = f3(q.sunRGB * 3.14159265f); L.sunL = f3(q.sunRGB * (3.14159265f / om)); L.cosSun = on ? cs : 2.f; L.sunPdf = on ? 1 / om : 0; L.horizon = f3(q.horizon); L.zenith = f3(q.zenith);
  { V up = (q.horizon + q.zenith) * .5f + q.sunRGB * (on ? std::max(s.y, 0.f) : 0.f); L.ground = {up.x * .11f, up.y * .125f, up.z * .06f}; L.cloud = on ? std::clamp(env("SNOW_CLOUD", .7f), 0.f, 1.f) : 0.f; }  // a green-brown meadow lit by this sky
  R->scene(S, L); CU(cudaDeviceSynchronize()); double t1 = now();
  for (Buf* b : {&R->hdr, &R->alb, &R->nrm, &R->img[0], &R->img[1], &R->img[2], &R->out}) b->need(N * 16); if (i == 0) for (Buf* b : {&R->hdr, &R->alb, &R->nrm}) CU(cudaMemset(b->p, 0, N * 16)); L.hdr = R->hdr.as<float4>(); L.albedo = R->alb.as<float4>(); L.normal = R->nrm.as<float4>();
  for (int k = s0; k < s1; k += 16) { L.start = k; L.spp = std::min(16, s1 - k); R->launch(L, 0, w, h); }
  if (i + 1 < n) return;
  double t2 = now(); static std::vector<float4> H, A, M, D; for (auto* v : {&H, &A, &M, &D}) v->resize(N); CU(cudaMemcpy(H.data(), R->hdr.p, N * 16, cudaMemcpyDeviceToHost)); CU(cudaMemcpy(A.data(), R->alb.p, N * 16, cudaMemcpyDeviceToHost)); CU(cudaMemcpy(M.data(), R->nrm.p, N * 16, cudaMemcpyDeviceToHost));
  float inv = 1.f / spp; static std::vector<float> fw; fw.resize(N); par(N, [&](size_t i) { for (auto* v : {&H, &A, &M}) { float4& p = (*v)[i]; p.x *= inv; p.y *= inv; p.z *= inv; } fw[i] = A[i].w * inv; H[i].w = A[i].w = M[i].w = 1; }); float mixD = std::clamp(env("SNOW_DENOISE", 1), 0.f, 1.f), mixF = std::min(mixD, env("SNOW_DENOISE_FUR", 1));
  if (mixD > 0) { R->img[0].put(H); R->img[1].put(A); R->img[2].put(M); R->denoise(w, h); CU(cudaDeviceSynchronize()); CU(cudaMemcpy(D.data(), R->out.p, N * 16, cudaMemcpyDeviceToHost)); par(N, [&](size_t i) { float4 &a = H[i], b = D[i]; float k = mixD + (mixF - mixD) * std::min(1.f, fw[i]); auto m = [&](float x, float y) { return std::isfinite(y) ? x + (std::max(y, 0.f) - x) * k : x; }; a.x = m(a.x, b.x); a.y = m(a.y, b.y); a.z = m(a.z, b.z);
    // fur keeps its strand detail as brightness only: colour comes from the denoised picture, so no red and blue grain
    float f = std::min(1.f, fw[i]) * mixD, ya = .2126f * a.x + .7152f * a.y + .0722f * a.z, yb = .2126f * b.x + .7152f * b.y + .0722f * b.z; if (f > 0 && yb > 1e-5f && std::isfinite(yb) && b.x >= 0 && b.y >= 0 && b.z >= 0) { float g = ya / yb; a.x += (b.x * g - a.x) * f; a.y += (b.y * g - a.y) * f; a.z += (b.z * g - a.z) * f; } }); }
  double t3 = now(); if (env("SNOW_LINEAR", 0) > 0) writePfm(output + ".pfm", w, h, H.data()); if (env("SNOW_AOV", 0) > 0) { writePfm(output + ".albedo.pfm", w, h, A.data()); writePfm(output + ".normal.pfm", w, h, M.data()); }
  float gain = q.exposure * std::exp2(env("SNOW_EV", 0)), bloom = env("SNOW_BLOOM", .035f); int qw = (w + 3) / 4, qh = (h + 3) / 4; std::vector<Rgb> g1(size_t(qw) * qh), g2;
  par(g1.size(), [&](size_t i) { int x0 = int(i % qw) * 4, y0 = int(i / qw) * 4, n = 0; Rgb a{0, 0, 0}; for (int y = y0; y < std::min(h, y0 + 4); y++) for (int x = x0; x < std::min(w, x0 + 4); x++, n++) { const float4& p = H[size_t(y) * w + x]; a.r += std::min(p.x, 40.f); a.g += std::min(p.y, 40.f); a.b += std::min(p.z, 40.f); } g1[i] = {a.r / n, a.g / n, a.b / n}; });
  if (bloom > 0) { g2 = g1; blur(g1, qw, qh, h * .0022f); blur(g2, qw, qh, h * .011f); }
  std::vector<unsigned char> px(N * 3);
  par(N, [&](size_t i) {
    int x = int(i % w), y = int(i / w); Rgb c{H[i].x, H[i].y, H[i].z};
    if (bloom > 0) { float fx = std::clamp((x + .5f) / 4 - .5f, 0.f, qw - 1.001f), fy = std::clamp((y + .5f) / 4 - .5f, 0.f, qh - 1.001f); int X = int(fx), Y = int(fy); fx -= X; fy -= Y; auto at = [&](const std::vector<Rgb>& v) { const Rgb *a = &v[size_t(Y) * qw + X], *b = a + qw; auto l = [&](float Rgb::*m) { return (a[0].*m * (1 - fx) + a[1].*m * fx) * (1 - fy) + (b[0].*m * (1 - fx) + b[1].*m * fx) * fy; }; return Rgb{l(&Rgb::r), l(&Rgb::g), l(&Rgb::b)}; };
      Rgb a = at(g1), b = at(g2); float k = bloom; c = {c.r * (1 - k) + (a.r * .6f + b.r * .4f) * k, c.g * (1 - k) + (a.g * .6f + b.g * .4f) * k, c.b * (1 - k) + (a.b * .6f + b.b * .4f) * k}; }
    c = agx({c.r * gain, c.g * gain, c.b * gain}); unsigned z = unsigned(i) * 2654435761u ^ L.seed * 0x9e3779b9u; auto rnd = [&] { z ^= z << 13; z ^= z >> 17; z ^= z << 5; return z * 2.3283064e-10f; }; float dith = rnd() + rnd() - 1; float v[3] = {c.r, c.g, c.b}; for (int k = 0; k < 3; k++) px[3 * i + k] = (unsigned char)std::clamp(v[k] * 255 + .5f + .5f * dith, 0.f, 255.f);
  });
  FILE* o = std::fopen(output.c_str(), "wb"); if (!o) die("cannot write " + output); std::fprintf(o, "P6\n%d %d\n255\n", w, h); bool ok = std::fwrite(px.data(), 1, px.size(), o) == px.size(); ok = std::fclose(o) == 0 && ok; if (!ok) die("short write " + output);
  if (env("SNOW_QUIET", 0) <= 0) { size_t fm = 0, tm = 0; cudaMemGetInfo(&fm, &tm); std::fprintf(stderr, "render %s: %zu tris %zu balls %zu strands %d lights %d poses | upload+build %.2fs trace %.2fs (%d spp) denoise %.2fs write %.2fs | %zu MB\n", output.c_str(), S.tris.size() + fixedTris(S), S.balls.size(), S.strands.size(), L.nLight, L.nPose, t1 - t0, t2 - t1, spp, t3 - t2, now() - t3, (tm - fm) >> 20); }
}
void renderMoment(const Scene& S, const Frame& fr, int i, int n, int w, int h, int spp, const std::string& output) { expose(S, fr, nullptr, nullptr, i, n, w, h, spp, output); }
// The lens glides from open to close while the shutter is up; the world stands still apart from its poses.
void renderShutter(const Scene& S, const Frame& fr, const Cam& open, const Cam& close, int w, int h, int spp, const std::string& output) { expose(S, fr, &open, &close, 0, 1, w, h, spp, output); }
void render(const Scene& S, const Frame& fr, int w, int h, int spp, const std::string& output) { expose(S, fr, nullptr, nullptr, 0, 1, w, h, spp, output); }
}  // namespace snow
