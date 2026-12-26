// Macro path tracer for the bee film. World units are millimetres. Material rules: see render_params.h.
// All shading runs in ray generation; traversal only finds hits, so one path is one loop and nothing recurses.
#include <optix.h>
#include "render_params.h"
extern "C" { __constant__ Launch P; }
#define DEV static __forceinline__ __device__
typedef float3 f3;
typedef OptixTraversableHandle World;  // the scene at one moment of the shutter
constexpr float PI = 3.14159265f, INV_PI = 0.318309886f, FAR = 1e8f;
enum { DIFFUSE, FUR, SKIN, NOSE, EYE, GLASS, WATER, SNOW, METAL, LIGHT, WOOD, ICE, WAX, CHITIN, COMPOUND, WING, PETAL, LEAF, NECTAR, POLLEN, BARK };

DEV f3 F(float x, float y, float z) { return make_float3(x, y, z); }
DEV f3 F(float x) { return make_float3(x, x, x); }
DEV f3 operator+(f3 a, f3 b) { return F(a.x + b.x, a.y + b.y, a.z + b.z); }
DEV f3 operator-(f3 a, f3 b) { return F(a.x - b.x, a.y - b.y, a.z - b.z); }
DEV f3 operator*(f3 a, f3 b) { return F(a.x * b.x, a.y * b.y, a.z * b.z); }
DEV f3 operator*(f3 a, float b) { return F(a.x * b, a.y * b, a.z * b); }
DEV f3 operator/(f3 a, float b) { return a * (1.f / b); }
DEV f3 operator-(f3 a) { return F(-a.x, -a.y, -a.z); }
DEV f3& operator+=(f3& a, f3 b) { a = a + b; return a; }
DEV f3& operator*=(f3& a, f3 b) { a = a * b; return a; }
DEV f3& operator*=(f3& a, float b) { a = a * b; return a; }
DEV float dot(f3 a, f3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
DEV f3 cross(f3 a, f3 b) { return F(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x); }
DEV float len(f3 a) { return sqrtf(dot(a, a)); }
DEV f3 norm(f3 a) { return a * (1.f / fmaxf(len(a), 1e-20f)); }
DEV f3 mix(f3 a, f3 b, float t) { return a + (b - a) * t; }
DEV float mix(float a, float b, float t) { return a + (b - a) * t; }
DEV float sq(float x) { return x * x; }
DEV float sat(float x) { return fminf(fmaxf(x, 0.f), 1.f); }
DEV float clampf(float x, float a, float b) { return fminf(fmaxf(x, a), b); }
DEV float maxc(f3 a) { return fmaxf(a.x, fmaxf(a.y, a.z)); }
DEV float luma(f3 a) { return .2126f * a.x + .7152f * a.y + .0722f * a.z; }
DEV float smooth(float a, float b, float x) { x = sat((x - a) / (b - a)); return x * x * (3 - 2 * x); }
DEV float pow5(float x) { float y = x * x; return y * y * x; }
DEV f3 expv(f3 a) { return F(expf(a.x), expf(a.y), expf(a.z)); }
DEV f3 powv(f3 a, float e) { return F(powf(a.x, e), powf(a.y, e), powf(a.z, e)); }
DEV void onb(f3 n, f3& t, f3& b) { float s = copysignf(1.f, n.z), a = -1.f / (s + n.z), c = n.x * n.y * a; t = F(1 + s * n.x * n.x * a, s * c, -s * n.x); b = F(c, s + n.y * n.y * a, -n.y); }
DEV bool good(f3 a) { float s = a.x + a.y + a.z; return s >= 0 && s < 1e20f; }

// ---- Owen-scrambled Sobol pairs
DEV unsigned hash(unsigned x) { x ^= x >> 16; x *= 0x7feb352du; x ^= x >> 15; x *= 0x846ca68bu; x ^= x >> 16; return x; }
DEV unsigned scramble(unsigned x, unsigned s) { x = __brev(x); x += s; x ^= x * 0x6c50b47cu; x ^= x * 0xb82f1e52u; x ^= x * 0xc7afe638u; x ^= x * 0x8d22f6e6u; return __brev(x); }
struct Rng {
  unsigned i, s, d;
  __forceinline__ __device__ float2 two() {
    unsigned h = hash(s + 0x9e3779b9u * ++d), k = scramble(i, h), x = __brev(k), y = 0;
    for (unsigned v = 1u << 31, n = k; n; n >>= 1, v ^= v >> 1) if (n & 1) y ^= v;
    return make_float2(fminf(scramble(x, hash(h ^ 0x51633e2du)) * 2.3283064e-10f, .99999994f), fminf(scramble(y, hash(h ^ 0x68bc21ebu)) * 2.3283064e-10f, .99999994f));
  }
  __forceinline__ __device__ float one() { return two().x; }
};
DEV float2 disk(float2 u) { float r = sqrtf(u.x), a = 2 * PI * u.y; return make_float2(r * cosf(a), r * sinf(a)); }
DEV f3 cosDir(f3 n, float2 u) { f3 t, b; onb(n, t, b); float2 d = disk(u); return norm(t * d.x + b * d.y + n * sqrtf(fmaxf(0.f, 1 - u.x))); }
DEV float mis(float a, float b) { return a * a / fmaxf(a * a + b * b, 1e-30f); }

DEV unsigned h3(int x, int y, int z, unsigned s) { return hash(unsigned(x) * 73856093u ^ unsigned(y) * 19349663u ^ unsigned(z) * 83492791u ^ s); }
DEV float noise(f3 p, unsigned s) {
  int X = int(floorf(p.x)), Y = int(floorf(p.y)), Z = int(floorf(p.z)); f3 q = F(p.x - X, p.y - Y, p.z - Z); float r = 0; q = q * q * (F(3.f) - q * 2.f);
  for (int i = 0; i < 8; i++) { int a = i & 1, b = i >> 1 & 1, c = i >> 2; r += (h3(X + a, Y + b, Z + c, s) >> 8) * 5.9604645e-8f * ((a ? q.x : 1 - q.x) * (b ? q.y : 1 - q.y) * (c ? q.z : 1 - q.z)); } return r;
}
DEV f3 rndDir(unsigned h) { float z = 2 * ((h & 65535) / 65535.f) - 1, a = 2 * PI * ((h >> 16) / 65536.f), r = sqrtf(fmaxf(0.f, 1 - z * z)); return F(r * cosf(a), r * sinf(a), z); }
DEV f3 noiseV(f3 p, unsigned s) {
  int X = int(floorf(p.x)), Y = int(floorf(p.y)), Z = int(floorf(p.z)); f3 q = F(p.x - X, p.y - Y, p.z - Z), r = F(0.f); q = q * q * (F(3.f) - q * 2.f);
  for (int i = 0; i < 8; i++) { int a = i & 1, b = i >> 1 & 1, c = i >> 2; r += rndDir(h3(X + a, Y + b, Z + c, s)) * ((a ? q.x : 1 - q.x) * (b ? q.y : 1 - q.y) * (c ? q.z : 1 - q.z)); } return r;
}

// ---- sky dome: air from horizon to zenith, glow around the sun, soft summer cloud, ground light from below.
// Cloud detail only for what the lens or a mirror sees; rough surfaces get the smooth dome, which is far less noisy.
DEV f3 dome(f3 d) {
  float y = fmaxf(d.y, 0.f), mu = fmaxf(dot(d, P.sun), 0.f); f3 S = P.sunE * INV_PI, c = mix(P.horizon, P.zenith, powf(1 - expf(-3.4f * y), .9f));
  c += S * F(1.f, .95f, .84f) * ((.030f * powf(mu, 6.f) + .08f * powf(mu, 40.f) + .30f * powf(mu, 400.f) + 1.0f * powf(mu, 2500.f)) * smooth(-.10f, .05f, d.y));
  return mix(c, P.ground, smooth(.02f, -.10f, d.y));
}
DEV float puff(f3 p, int oct) {  // cumulus heaps: big soft lumps, billowed edges
  f3 q = p + F(noise(p * .9f, 91u) - .5f, .5f * (noise(p * .9f, 92u) - .5f), noise(p * .9f, 93u) - .5f) * .8f; float n = 0, a = .60f, sum = 0;
  for (int i = 0; i < oct; i++) { float v = noise(q, 73u + i); if (i > 0) v = 1.12f - fabsf(2 * v - 1) * 1.5f; n += a * v; sum += a; a *= .43f; q = q * 2.17f + F(7, 3, 5); } return n / sum;
}
DEV f3 sky(f3 d, bool detail) {
  f3 c = dome(d); if (!detail || P.cloud <= 0 || d.y < .01f) return c;
  float k = 2.3f / (.55f + d.y); f3 q = F(d.x * k + 3.1f, d.y * k * 2.1f, d.z * k + 1.7f);  // heaps shrink toward the horizon but keep their shape: no streaks
  float n = puff(q, 6), lo = .66f - .13f * P.cloud, cover = smooth(lo, lo + .085f, n) * smooth(.015f, .10f, d.y); if (cover <= 0) return c;
  f3 to = P.sun - d * dot(P.sun, d); to = to / fmaxf(len(to), .3f); float thick = smooth(lo + .03f, lo + .24f, n), lit = sat(.66f + 3.4f * (n - puff(q + F(to.x, to.y * 1.6f + .5f, to.z) * .17f, 4)) - .22f * thick);  // sunny flank and crown, grey belly
  f3 S = P.sunE * INV_PI, air = (P.horizon + P.zenith) * .5f, white = F(luma(S)) * .6f + S * .4f, body = air * .50f + white * mix(.06f, .31f, lit);
  return mix(c, mix(body, P.horizon, .5f * smooth(.30f, .03f, d.y)), cover * fminf(1.f, .6f + .4f * P.cloud));
}

// ---- traversal
struct Hit { int id, prim, seg, lo; float t, u, v; };
DEV Hit trace(World W, f3 o, f3 d, float tmax, unsigned mask, bool reorder) {
  optixTraverse(W, o, d, 0.f, tmax, 0.f, OptixVisibilityMask(mask), OPTIX_RAY_FLAG_DISABLE_ANYHIT, 0, 1, 0);
  Hit h; h.id = -1; h.prim = h.seg = h.lo = 0; h.t = tmax; h.u = h.v = 0;
  if (optixHitObjectIsHit()) {
    unsigned id = optixHitObjectGetInstanceId(); h.id = int(id & ((1u << ID_BITS) - 1)); h.prim = int(optixHitObjectGetPrimitiveIndex()); h.t = optixHitObjectGetRayTmax();
    if (h.id >= ID_MESH || h.id < ID_BALL) { float2 b = optixHitObjectGetTriangleBarycentrics(); h.u = b.x; h.v = b.y; }
    else if (h.id >= ID_CURVE) { h.u = optixHitObjectGetCurveParameter(); if (P.curveMode == 0) { h.seg = h.prim % P.segs; h.prim /= P.segs; } }
    if (h.id < ID_MESH) { h.lo = P.first[id >> ID_BITS]; h.prim += h.lo; }
  }
  if (reorder) optixReorder(unsigned((h.id >= ID_FIXED ? int(ID_TRI) : h.id) + 1), 4);
  return h;
}
DEV bool blocked(World W, f3 o, f3 d, float tmax, unsigned mask) {
  optixTraverse(W, o, d, 0.f, tmax, 0.f, OptixVisibilityMask(mask), OPTIX_RAY_FLAG_DISABLE_ANYHIT | OPTIX_RAY_FLAG_TERMINATE_ON_FIRST_HIT, 0, 1, 0);
  return optixHitObjectIsHit();
}
extern "C" __global__ void __miss__none() {}

// ---- hit data
struct Surf { f3 p, ps, ng, ns, tan, ctr; float r; f3 tone; bool front, map; GMat m; float bend, hu, u, v; f3 gu, gv; };  // bend = how fast the normal turns, radians per mm. hu = 0 root .. 1 tip of a hair. map: u, v and their slopes across a leaf or petal
DEV void bez(const float4* q, float u, f3& p, f3& t) {
  float v = 1 - u; f3 a = F(q[0].x, q[0].y, q[0].z), b = F(q[1].x, q[1].y, q[1].z), c = F(q[2].x, q[2].y, q[2].z), e = F(q[3].x, q[3].y, q[3].z);
  p = a * (v * v * v) + b * (3 * u * v * v) + c * (3 * u * u * v) + e * (u * u * u); t = (b - a) * (v * v) + (c - b) * (2 * u * v) + (e - c) * (u * u); if (dot(t, t) < 1e-20f) t = e - a; t = norm(t);
}
// indexed mesh with image maps (glTF: v down, normal +Y up, roughness in G)
DEV void fetchMesh(Surf& s, const Hit& h, float foot) {
  const GMesh& m = P.mesh[h.id - ID_MESH]; uint3 i = m.index[h.prim]; f3 a = m.p[i.x] + m.offset, e1 = m.p[i.y] + m.offset - a, e2 = m.p[i.z] + m.offset - a, na = m.n[i.x], nb = m.n[i.y], nc = m.n[i.z], cr = cross(e1, e2); float w = 1 - h.u - h.v, area = len(cr);
  s.m = m.mats[m.part ? m.part[h.prim] : 0]; s.p = a + e1 * h.u + e2 * h.v; s.ng = norm(cr); s.ns = norm(na * w + nb * h.u + nc * h.v); if (dot(s.ng, s.ns) < 0) s.ng = -s.ng; f3 b = a + e1, c = a + e2; s.ctr = s.p;
  s.ps = (s.p - na * fminf(0.f, dot(s.p - a, na))) * w + (s.p - nb * fminf(0.f, dot(s.p - b, nb))) * h.u + (s.p - nc * fminf(0.f, dot(s.p - c, nc))) * h.v;
  if (m.uv) {
    float2 qa = m.uv[i.x], qb = m.uv[i.y], qc = m.uv[i.z]; float u = qa.x * w + qb.x * h.u + qc.x * h.v, v = qa.y * w + qb.y * h.u + qc.y * h.v, u1 = qb.x - qa.x, v1 = qb.y - qa.y, u2 = qc.x - qa.x, v2 = qc.y - qa.y, det = u1 * v2 - u2 * v1;
    float ratio = fabsf(det) / fmaxf(area, 1e-20f), f2 = foot * foot; auto lod = [&](float2 N) { return .5f * log2f(fmaxf(ratio * f2 * N.x * N.y, 1e-12f)) - .7f; };  // texels per pixel, biased sharp because pixels are supersampled
    if (m.color) { float4 t = tex2DLod<float4>(m.color, u, v, lod(m.colorN)); s.m.color *= F(t.x, t.y, t.z); } if (m.rough) s.m.rough *= tex2DLod<float4>(m.rough, u, v, lod(m.roughN)).y;
    if (m.normal && fabsf(det) > 1e-20f) {
      float4 t = tex2DLod<float4>(m.normal, u, v, lod(m.normalN)); f3 T = (e1 * v2 - e2 * v1) / det, B = (e1 * u2 - e2 * u1) / det; T = T - s.ns * dot(T, s.ns); B = B - s.ns * dot(B, s.ns);  // B = -dP/dv
      f3 n = norm(norm(T) * ((2 * t.x - 1) * m.bump) + norm(B) * ((2 * t.y - 1) * m.bump) + s.ns * fmaxf(2 * t.z - 1, .05f)); if (dot(n, s.ng) > .02f) s.ns = n;
    }
  }
  if (m.wet > 0 && (s.m.kind == DIFFUSE || s.m.kind == SKIN)) { float k = sat(m.wet); s.m.color = powv(s.m.color, 1 + .9f * k); s.m.rough = mix(s.m.rough, .3f, .8f * k); }
}
DEV Surf fetch(const Hit& h, f3 o, f3 d, float foot) {
  Surf s; s.tan = F(1, 0, 0); s.r = s.bend = s.hu = s.u = s.v = 0; s.tone = F(1.f); s.map = false; s.gu = s.gv = F(0.f);
  if (h.id >= ID_MESH && h.id < ID_FIXED) fetchMesh(s, h, foot);
  else if (h.id < ID_BALL || h.id >= ID_FIXED) {
    const int fx = h.id - ID_FIXED; const GTri& t = (fx >= 0 ? P.fixedTri[fx] : P.tri)[h.prim]; s.m = (fx >= 0 ? P.fixedMat[fx] : P.triMat)[h.prim]; float w = 1 - h.u - h.v; f3 e1 = t.b - t.a, e2 = t.c - t.a; s.p = t.a + e1 * h.u + e2 * h.v; s.ng = norm(cross(e1, e2));
    f3 na = t.na, nb = t.nb, nc = t.nc;
    if (s.m.kind == LEAF || s.m.kind == PETAL) {  // leaf space rides in the length of the normals: 2 + (iu + 512 iv) / 262144
      float la = len(na), lb = len(nb), lc = len(nc);
      if (fminf(la, fminf(lb, lc)) > 1.5f) {
        auto un = [](float l, float& u, float& v) { int k = int(rintf((l - 2) * 262144.f)); k = k < 0 ? 0 : k; u = (float(k & 511) - 1) * (2.f / 509) - 1; v = float(k >> 9) * (1.f / 511); };
        float ua, va, ub, vb, uc, vc; un(la, ua, va); un(lb, ub, vb); un(lc, uc, vc); na = na / la; nb = nb / lb; nc = nc / lc; s.u = ua * w + ub * h.u + uc * h.v; s.v = va * w + vb * h.u + vc * h.v;
        f3 x = cross(e2, s.ng), y = cross(s.ng, e1); float A = dot(e1, x); if (fabsf(A) > 1e-16f) { s.gu = (x * (ub - ua) + y * (uc - ua)) / A; s.gv = (x * (vb - va) + y * (vc - va)) / A; s.map = dot(s.gu, s.gu) > 0 && dot(s.gv, s.gv) > 0; }
      }
    }
    { f3 p = nb - na, q = nc - na; s.bend = sqrtf(fmaxf(dot(p, p) / fmaxf(dot(e1, e1), 1e-16f), dot(q, q) / fmaxf(dot(e2, e2), 1e-16f))); }
    s.ns = norm(na * w + nb * h.u + nc * h.v); if (dot(s.ng, s.ns) < 0) s.ng = -s.ng;
    // point on the curved surface the normals imply: hides the faceted shadow terminator
    f3 a = s.p - na * fminf(0.f, dot(s.p - t.a, na)), b = s.p - nb * fminf(0.f, dot(s.p - t.b, nb)), c = s.p - nc * fminf(0.f, dot(s.p - t.c, nc)); s.ps = a * w + b * h.u + c * h.v; s.ctr = s.p;
    if (s.m.kind == CHITIN && s.m.extra < 0) {  // fine relief: every triangle a slight dome. Tied to the mesh, so it cannot swim on a moving body
      f3 x = cross(e2, s.ng), y = cross(s.ng, e1); float A = dot(e1, x), size = sqrtf(fabsf(A)), k = sat(-s.m.extra), fade = smooth(.6f, .15f, foot / fmaxf(size, 1e-9f));
      if (size > 1e-7f) { f3 G = x * (27 * h.v * (w - h.u) / A) + y * (27 * h.u * (w - h.v) / A), m = norm(s.ns - G * (size * .055f * k * fade)); if (dot(m, s.ng) > .05f) s.ns = m; } s.m.rough = fminf(1.f, s.m.rough + .10f * k * (1 - fade)); s.m.extra = 0;
    }
  } else if (h.id < ID_CURVE) {
    float4 b = P.ball[h.prim]; s.m = P.ballMat[h.prim]; s.ctr = F(b.x, b.y, b.z); s.r = b.w; s.bend = 1 / fmaxf(b.w, 1e-6f); s.ng = s.ns = norm(o + d * h.t - s.ctr); s.p = s.ps = s.ctr + s.ng * b.w;
  } else {
    const float4* q = P.cp + 4 * size_t(h.prim); s.m = P.furMat[h.prim]; float u = P.curveMode == 0 ? (h.seg + h.u) / P.segs : h.u; f3 x = o + d * h.t; bez(q, u, s.ctr, s.tan);
    if (P.curveMode == 0) { const float4* w = P.segV + size_t(h.prim) * (P.segs + 1) + h.seg; f3 a = F(w[0].x, w[0].y, w[0].z), b = F(w[1].x, w[1].y, w[1].z), ax = norm(b - a); s.ctr = a + (b - a) * h.u; s.r = mix(w[0].w, w[1].w, h.u); x = x - ax * dot(x - s.ctr, ax); } else s.r = mix(q[0].w, q[3].w, u);
    f3 n = x - s.ctr; n = n - s.tan * dot(n, s.tan); if (dot(n, n) < 1e-22f) n = -d - s.tan * dot(-d, s.tan); s.ng = s.ns = norm(n); s.p = s.ps = s.ctr + s.ng * s.r;
    // a long hair may arrive as two joined cubics: one identity and one root-to-tip ramp for both
    auto joined = [](float4 a, float4 b) { return a.x == b.x && a.y == b.y && a.z == b.z; }; int first = h.prim; float hu = u;
    if (h.prim > h.lo && joined(q[-1], q[0])) { first--; hu = .45f + .55f * u; } else if (h.prim + 1 < P.nCurve && joined(q[3], q[4])) hu = .45f * u; s.hu = hu;
    unsigned k = hash(unsigned(first) * 2654435761u); s.tone = mix(F(1.f, .93f, .82f), F(1.f), smooth(0.f, .6f, hu)) * (1 + .22f * ((k & 1023) / 1023.f - .6f)); if (s.m.kind == FUR) s.m.rough *= .8f + .4f * ((k >> 10 & 1023) / 1023.f);
  }
  s.front = dot(d, s.ng) < 0; return s;
}
// how far a new ray starts off the surface: above float error at this distance from the origin, far below a hair's radius near it
DEV float eps(f3 p) { return 2e-5f + 9e-7f * fmaxf(fabsf(p.x), fmaxf(fabsf(p.y), fabsf(p.z))); }
DEV f3 off(f3 p, f3 n) { return p + n * eps(p); }

// ---- hair: near-field R / TT / TRT / residual lobes plus a broad medulla lobe, as in animal fur
DEV float I0(float x) { float v = 0, x2 = x * x, k = 1, f = 1; for (int i = 0; i < 10; i++) { v += k * f * f; k *= x2 * .25f; f /= float(i + 1); } return v; }
DEV float logI0(float x) { return x > 12 ? x + .5f * (-1.8378771f + logf(1 / x) + 1 / (8 * x)) : logf(I0(x)); }
DEV float Mp(float ci, float co, float si, float so, float v) { float a = ci * co / v, b = si * so / v; return v <= .1f ? expf(logI0(a) - b - 1 / v + .6931f + logf(1 / (2 * v))) : expf(-b) * I0(a) / (sinhf(1 / v) * 2 * v); }
DEV float logisticCdf(float x, float s) { return 1 / (1 + expf(-x / s)); }
DEV float Np(float phi, float mean, float s) {
  float x = phi - mean; x = fminf(fabsf(x - 2 * PI * rintf(x * (.5f * INV_PI))), PI); float e = expf(-x / s); return e / (s * sq(1 + e)) / (logisticCdf(PI, s) - logisticCdf(-PI, s));
}
DEV float dielectric(float c, float eta) { float s2 = (1 - c * c) / (eta * eta); if (s2 >= 1) return 1; float t = sqrtf(1 - s2), a = (eta * c - t) / (eta * c + t), b = (c - eta * t) / (c + eta * t); return .5f * (a * a + b * b); }
struct Hair {
  f3 T, W, V; float so, co, go, gt; f3 A[5]; float pA[5], v[5], s, sinA[3], cosA[3];
  __forceinline__ __device__ Hair(const Surf& sf, f3 wo) {
    T = sf.tan; so = clampf(dot(wo, T), -.9999f, .9999f); co = sqrtf(1 - so * so); W = norm(wo - T * so); V = cross(T, W);
    float ang = atan2f(dot(sf.ng, V), dot(sf.ng, W)); go = clampf(-ang, -1.565f, 1.565f); float h = sinf(go), wet = sat(sf.m.extra);
    float bm = clampf(sf.m.rough, .07f, 1.f) * mix(1.f, .5f, wet), bn = clampf(.18f + .55f * sf.m.rough, .15f, 1.f) * mix(1.f, .7f, wet), eta = mix(1.55f, 1.42f, wet);
    f3 c = F(clampf(sf.m.color.x, .004f, .985f), clampf(sf.m.color.y, .004f, .985f), clampf(sf.m.color.z, .004f, .985f)); c = powv(c, 1 + 1.3f * wet);
    float q = 5.969f - .215f * bn + 2.532f * bn * bn - 10.73f * bn * bn * bn + 5.574f * sq(bn * bn) + .245f * sq(bn * bn) * bn; f3 l = F(logf(c.x), logf(c.y), logf(c.z)) / q, sig = l * l;
    v[0] = sq(.726f * bm + .812f * bm * bm + 3.7f * powf(bm, 20.f)); v[1] = .25f * v[0]; v[2] = 4 * v[0]; v[3] = v[2]; v[4] = .55f; for (int i = 0; i < 4; i++) v[i] = fmaxf(v[i], .0012f);
    s = .626657f * (.265f * bn + 1.194f * bn * bn + 5.372f * powf(bn, 22.f));
    sinA[0] = sinf(.0513f); cosA[0] = cosf(.0513f); for (int i = 1; i < 3; i++) { sinA[i] = 2 * cosA[i - 1] * sinA[i - 1]; cosA[i] = sq(cosA[i - 1]) - sq(sinA[i - 1]); }
    float st = so / eta, ct = sqrtf(1 - st * st), ep = sqrtf(eta * eta - so * so) / co, sg = clampf(h / ep, -1.f, 1.f); gt = asinf(sg); f3 tr = expv(sig * (-2 * cosf(gt) / ct));
    float f = dielectric(co * cosf(go), eta); f = mix(f, fminf(1.f, f * 1.25f), wet); // scattering core (medulla): Mat.spec = its radius relative to the hair, by the chord this ray cuts through it. Below .1: old constant share
    const float kap = sf.m.spec, med = kap < .1f ? .38f * (1 - .6f * wet) : (1 - expf(-2.44f * sqrtf(fmaxf(0.f, kap * kap - sg * sg)) / ct)) * (1 - .35f * wet);
    A[0] = F(f); f3 in = F(sq(1 - f)) * tr; A[1] = in * (1 - med); A[2] = A[1] * tr * f; f3 tf = tr * f; A[3] = A[2] * tf; A[3] = F(A[3].x / (1 - tf.x), A[3].y / (1 - tf.y), A[3].z / (1 - tf.z)); A[4] = ((F(1 - f) * tr) * med) + (F(f * (1 - f)) * tr) * med;
    for (int i = 1; i < 5; i++) A[i] *= sf.tone;
    float sum = 0; for (int i = 0; i < 5; i++) { pA[i] = luma(A[i]); sum += pA[i]; } for (int i = 0; i < 5; i++) pA[i] /= sum;
  }
  __forceinline__ __device__ void tilt(int p, float& s1, float& c1) const {
    if (p == 0) { s1 = so * cosA[1] - co * sinA[1]; c1 = co * cosA[1] + so * sinA[1]; } else if (p == 1) { s1 = so * cosA[0] + co * sinA[0]; c1 = co * cosA[0] - so * sinA[0]; }
    else if (p == 2) { s1 = so * cosA[2] + co * sinA[2]; c1 = co * cosA[2] - so * sinA[2]; } else { s1 = so; c1 = co; } c1 = fabsf(c1);
  }
  __forceinline__ __device__ float mean(int p) const { return 2 * p * gt - 2 * go + p * PI; }
  __forceinline__ __device__ f3 eval(f3 wi, float& pdf) const {
    float si = clampf(dot(wi, T), -.9999f, .9999f), ci = sqrtf(1 - si * si), phi = atan2f(dot(wi, V), dot(wi, W)); f3 r = F(0.f); pdf = 0;
    for (int p = 0; p < 5; p++) { float s1, c1; tilt(p, s1, c1); float k = Mp(ci, c1, si, s1, v[p]) * (p < 3 ? Np(phi, mean(p), s) : .5f * INV_PI); r += A[p] * k; pdf += pA[p] * k; } return r;
  }
  __forceinline__ __device__ f3 sample(float u0, float2 u, float u3) const {
    int p = 0; for (; p < 4 && u0 >= pA[p]; p++) u0 -= pA[p]; float s1, c1; tilt(p, s1, c1); float ux = fmaxf(u.x, 1e-5f), ct = 1 + v[p] * logf(ux + (1 - ux) * expf(-2 / v[p])), st = sqrtf(fmaxf(0.f, 1 - ct * ct));
    float si = clampf(-ct * s1 + st * cosf(2 * PI * u.y) * c1, -1.f, 1.f), ci = sqrtf(fmaxf(0.f, 1 - si * si)), phi;
    if (p < 3) { float a = logisticCdf(-PI, s), k = logisticCdf(PI, s) - a; phi = mean(p) + clampf(-s * logf(1 / fmaxf(u3 * k + a, 1e-7f) - 1), -PI, PI); } else phi = 2 * PI * u3;
    return norm(T * si + (W * cosf(phi) + V * sinf(phi)) * ci);
  }
};

// ---- surfaces: diffuse + GGX base + optional clear layer
DEV float ggxD(float nh, float a) { float k = nh * nh * (a * a - 1) + 1; return a * a * INV_PI / (k * k); }
DEV float lam(float c, float a) { c = fmaxf(c, 1e-4f); return .5f * (sqrtf(1 + a * a * (1 - c * c) / (c * c)) - 1); }
DEV f3 vndf(f3 v, float a, float2 u) { f3 w = norm(F(v.x * a, v.y * a, v.z)); float p = 2 * PI * u.x, z = (1 - u.y) * (1 + w.z) - w.z, s = sqrtf(sat(1 - z * z)); f3 h = F(s * cosf(p), s * sinf(p), z) + w; return norm(F(h.x * a, h.y * a, h.z)); }
// A curved surface turns within one pixel, so a sharp glint there is smaller than the pixel and twinkles from frame to frame. Spread it over the pixel
// instead: same light, no sparkle. Returns what to add to the squared GGX width.
DEV float widen(float bend, float foot) { return fminf(.35f * sq(bend * foot), .18f); }
struct Opaque {
  f3 n, t, b, kd, f0, wo; float a, ca, cf, pd, ps, pc, wrap, sheen;
  __forceinline__ __device__ Opaque(const GMat& m, f3 w, f3 ns, float foot, float wide) {
    wo = w; n = ns; onb(n, t, b); float nv = clampf(dot(n, wo), .02f, 1.f); a = fmaxf(sq(clampf(m.rough, .03f, 1.f)), .0015f); kd = m.color; f0 = F(m.spec); cf = 0; ca = .01f; wrap = sheen = 0;
    if (m.kind == METAL) { f0 = m.color; kd = F(0.f); }
    if (m.kind == NOSE) { cf = .028f; ca = .012f + .05f * m.rough * m.rough; f0 = F(.045f); a = fmaxf(a, .10f); }
    if (m.kind == EYE) { cf = .032f; ca = .0012f; f0 = F(.02f); a = fmaxf(a, .09f); }
    if (m.kind == SKIN) { wrap = .35f; if (m.spec >= .055f) { cf = .021f; ca = .02f; f0 = F(.028f); a = fmaxf(a, .12f); } }
    if (m.kind == SNOW) wrap = .5f;
    if (m.kind == CHITIN) { cf = .75f * m.spec; ca = sq(.05f + .20f * m.rough); f0 = F(.7f * m.spec); }  // satin plate under a thin waxy film: a broad highlight with a tighter one inside it
    if (m.kind == COMPOUND) { float w1 = m.extra > 0 ? m.extra : .024f; cf = m.spec; ca = mix(.0025f, .075f, smooth(.25f, 1.3f, foot / w1)); f0 = F(.35f * m.spec); a = fmaxf(a, .03f); }  // below one pixel per facet the lenses act as one rougher surface
    if (m.kind == PETAL) sheen = .5f;
    if (m.kind == POLLEN) { wrap = .45f; sheen = .4f; }
    a = sqrtf(a * a + wide); ca = sqrtf(ca * ca + wide);
    float Fs = maxc(f0) > 0 ? maxc(f0) + (1 - maxc(f0)) * pow5(1 - nv) * (1 - .8f * sqrtf(a)) : 0, Fc = cf > 0 ? cf + (1 - cf) * pow5(1 - nv) : 0; kd *= 1 - Fc; if (m.kind != METAL) kd *= 1 - Fs;
    pc = cf > 0 ? fmaxf(Fc, .2f) : 0; ps = fmaxf(Fs, .08f); pd = luma(kd); if (maxc(f0) <= 0) ps = 0; float k = pc + ps + pd; if (k <= 0) { pd = 1; k = 1; } pc /= k; ps /= k; pd /= k;
  }
  __forceinline__ __device__ f3 eval(f3 wi, float& pdf) const {  // times cosine
    float nl = dot(n, wi), nv = fmaxf(dot(n, wo), 1e-3f); pdf = 0; if (nl <= 0) return F(0.f); f3 h = norm(wi + wo); float nh = sat(dot(n, h)), hv = sat(dot(h, wo)), fr = pow5(1 - hv); f3 r = kd * (nl * (INV_PI + sheen * fr)); pdf = pd * nl * INV_PI;
    if (ps > 0) { float D = ggxD(nh, a), lv = lam(nv, a), ll = lam(nl, a); r += (f0 + (F(1.f) - f0) * fr) * (D / (4 * nv * (1 + lv + ll))); pdf += ps * D / (4 * nv * (1 + lv)); }
    if (pc > 0) { float D = ggxD(nh, ca), lv = lam(nv, ca), ll = lam(nl, ca); r += F((cf + (1 - cf) * fr) * D / (4 * nv * (1 + lv + ll))); pdf += pc * D / (4 * nv * (1 + lv)); }
    return r;
  }
  __forceinline__ __device__ f3 sample(float u0, float2 u) const {
    if (u0 < pd) return cosDir(n, u); float al = u0 < pd + ps ? a : ca; f3 v = F(dot(wo, t), dot(wo, b), fmaxf(dot(wo, n), 1e-3f)), h = vndf(v, al, u), l = h * (2 * dot(v, h)) - v; return norm(t * l.x + b * l.y + n * l.z);
  }
};

// ---- see-through things
DEV bool passKind(int k) { return k == GLASS || k == WATER || k == ICE || k == NECTAR; }
DEV f3 beer(const GMat& m) {  // absorption per mm: Mat.color is what is left of white light after Mat.extra mm
  if (m.kind != NECTAR && !(m.kind == WATER && m.extra > 0)) return F(0.f); float k = 1 / (m.extra > 0 ? m.extra : 2.f);
  return F(-logf(clampf(m.color.x, .001f, 1.f)), -logf(clampf(m.color.y, .001f, 1.f)), -logf(clampf(m.color.z, .001f, 1.f))) * k;
}
DEV f3 crossTint(const GMat& m) { return m.kind == NECTAR || m.kind == WATER ? F(1.f) : powv(m.color, m.kind == GLASS && m.extra <= 1 ? 1.f : .5f); }
DEV float iorOf(const GMat& m) { if (m.kind == NECTAR) { float r = sqrtf(clampf(m.spec, .01f, .15f)); return (1 + r) / (1 - r); } return m.kind == GLASS ? (m.extra > 1 ? m.extra : 1.5f) : m.kind == WATER ? 1.333f : 1.31f; }
// Insect wing: light reflected by both faces of a chitin film interferes. Each colour band is averaged over its width, and over the few percent the thickness varies between hairs and folds, so thick film fades to grey as it should.
DEV f3 film(float c, float um) {
  const float n = 1.56f; if (um <= 0) um = .55f; float ct = sqrtf(1 - (1 - c * c) / (n * n)), r = fminf(dielectric(c, n), .97f);
  auto band = [&](float wave, float width) { float ph = 4 * PI * n * um * ct / wave, k = cosf(ph) * expf(-.5f * sq(ph) * (width * width + .0018f)); return 2 * r * (1 - k) / (1 + r * r - 2 * r * k); };
  return F(band(.610f, .050f), band(.545f, .045f), band(.455f, .045f));
}
constexpr float WING_VEIL = .035f;  // share of light scattered by the tiny hairs on a wing: the faint milkiness of a backlit membrane

// light reaching a point through wings, drops and glass: straight, tinted, Fresnel-dimmed
DEV float leaveBall(int i, f3 o, f3 d) {  // distance to the far side of ball i from inside it; below 0 = o is not inside
  float4 b = P.ball[i]; f3 q = o - F(b.x, b.y, b.z); float k = dot(q, d), c = dot(q, q) - b.w * b.w; if (c > 8 * b.w * eps(o)) return -1; return fmaxf(sqrtf(fmaxf(k * k - c, 0.f)) - k, 0.f);
}
DEV f3 passT(World W, f3 o, f3 d, float tmax, int in = -1) {  // in = the drop o lies in
  f3 T = F(1.f); if (!P.hasPass) return T;
  if (in >= 0) { float t = leaveBall(in, o, d); if (t > 0) T = expv(beer(P.ballMat[in]) * -fminf(t, tmax)) * .97f; }
  for (int i = 0; i < 24; i++) {
    Hit h = trace(W, o, d, tmax, VIS_PASS, false); if (h.id < 0) return T; Surf s = fetch(h, o, d, 0.f); float c = fabsf(dot(d, s.ns));
    if (s.m.kind == WING) T *= s.m.color * (F(1.f) - film(c, s.m.extra)) * (1 - WING_VEIL);
    else { float Fr = dielectric(sat(c), iorOf(s.m)); if (s.m.kind == GLASS && s.m.extra <= 1) Fr = 2 * Fr / (1 + Fr); T *= crossTint(s.m) * (1 - Fr); if (!s.front) T *= expv(beer(s.m) * -h.t); }
    if (maxc(T) < .002f) return F(0.f);
    if (h.id == ID_BALL_PASS) { float k = fmaxf(-2 * s.r * dot(d, s.ng), 0.f); T *= crossTint(s.m) * expv(beer(s.m) * -fminf(k, fmaxf(tmax - h.t, 0.f))) * (1 - dielectric(sat(c), iorOf(s.m))); o = s.p + d * k; o = off(o, norm(o - s.ctr)); h.t += k; }
    else if (h.id == ID_CURVE_PASS) { T *= crossTint(s.m); o = s.ctr - s.ng * (s.r + eps(s.p)); } else o = off(s.p, s.front ? -s.ng : s.ng); tmax -= h.t; if (tmax <= 0) return T;
  }
  return F(0.f);
}
DEV f3 visible(World W, f3 o, f3 d, float tmax, int in = -1) { return blocked(W, o, d, tmax, VIS_OPAQUE | VIS_FUR) ? F(0.f) : passT(W, o, d, tmax, in); }

struct LightSample { f3 d, L; float dist, pdf, proxy; };
DEV float lightProxy(const GLight& l, f3 p, f3 d, float dist) {  // solid-angle density of picking this light by power alone
  if (l.r > 0) { float D2 = dot(l.p - p, l.p - p), s2 = sat(l.r * l.r / D2); float om = 2 * PI * (s2 < 1e-3f ? .5f * s2 : 1 - sqrtf(1 - s2)); return l.pmf / fmaxf(om, 1e-12f); }
  f3 n = cross(l.e1, l.e2); float A2 = len(n); return l.pmf * dist * dist / fmaxf(.5f * fabsf(dot(n, d)), 1e-12f) * (A2 > 0 ? 1.f : 0.f);
}
DEV bool sampleLight(f3 p, Rng& g, LightSample& s) {  // resampled among 6 candidates by power / distance^2
  float sum = 0, best = 0; int pick = -1; const int M = 6;
  for (int k = 0; k < M; k++) { float2 u = g.two(); int a = 0, b = P.nLight - 1; while (a < b) { int m = (a + b) / 2; if (P.light[m].cdf < u.x) a = m + 1; else b = m; } const GLight& l = P.light[a]; float w = 1 / fmaxf(dot(l.p - p, l.p - p), 1e-9f + l.r * l.r); sum += w; if (u.y * sum <= w) { pick = a; best = w; } }
  if (pick < 0) return false; const GLight& l = P.light[pick]; float2 u = g.two(); float pick1 = l.pmf * best * M / sum;
  if (l.r > 0) { f3 c = l.p - p; float D2 = dot(c, c), s2 = l.r * l.r / D2; if (s2 >= 1) return false; float cm = s2 < 1e-3f ? .5f * s2 : 1 - sqrtf(1 - s2), ct = 1 - u.x * cm, st = sqrtf(fmaxf(0.f, 1 - ct * ct)); f3 w = c / sqrtf(D2), t, b; onb(w, t, b); s.d = norm(t * (st * cosf(2 * PI * u.y)) + b * (st * sinf(2 * PI * u.y)) + w * ct);
    float B = dot(c, s.d); s.dist = B - sqrtf(fmaxf(0.f, l.r * l.r - (D2 - B * B))); s.pdf = pick1 / (2 * PI * cm); }
  else { float q = sqrtf(u.x); f3 x = l.p + l.e1 * (q * (1 - u.y) - 1.f / 3) + l.e2 * (q * u.y - 1.f / 3), c = x - p; s.dist = len(c); s.d = c / s.dist; float cs = fabsf(dot(cross(l.e1, l.e2), s.d)) * .5f; if (cs < 1e-14f) return false; if (dot(cross(l.e1, l.e2), s.d) > 0) return false; s.pdf = pick1 * s.dist * s.dist / cs; }
  s.L = l.L; s.proxy = lightProxy(l, p, s.d, s.dist); return s.dist > 0;
}

DEV f3 sunDir(Rng& g) { float2 u = disk(g.two()); return norm(P.sun + (P.sunT * u.x + P.sunB * u.y) * sqrtf(fmaxf(0.f, 1 - sq(P.cosSun)))); }

// ---- grain fixed to the world, for sets that stand still. Everything fades before it gets finer than a pixel.
DEV void axes(const GMat& m, f3 p, float& l, float& x, float& y) { f3 g = m.extra >= 10 ? F(0, 1, 0) : F(cosf(m.extra), 0, sinf(m.extra)), u = norm(cross(g, fabsf(g.y) > .9f ? F(1, 0, 0) : F(0, 1, 0))), v = cross(g, u); l = dot(p, g); x = dot(p, u); y = dot(p, v); }
DEV void wood(Surf& s, f3& n, float foot) {  // sawn board: growth rings 5 mm apart, fibre streaks, pores
  float l, x, y; axes(s.m, s.p, l, x, y);
  float wx = x + 12 * (noise(F(l * .0022f, x * .009f, y * .009f), 21u) - .5f), wy = y + 160 + 12 * (noise(F(l * .0022f, x * .009f, y * .009f), 22u) - .5f), rr = sqrtf(wx * wx + wy * wy) / 5; rr += .6f * noise(F(l * .005f, x * .04f, y * .04f), 23u);
  float fr = rr - floorf(rr), ring = smooth(.35f, .93f, fr) * smooth(1.f, .955f, fr); ring = mix(.32f, ring, smooth(3.f, .6f, foot));
  float fib = noise(F(l * .045f, x * 1.8f, y * 1.8f), 24u) - .5f, fine = noise(F(l * .35f, x * 11, y * 11), 28u) - .5f, big = noise(F(l * .003f, x * .03f, y * .03f), 25u) - .5f, pore = smooth(.80f, .92f, noise(F(l * .30f, x * 8.f, y * 8.f), 26u)) * smooth(.14f, .03f, foot);
  float k = 1.14f - .42f * ring + .28f * fib * smooth(1.2f, .2f, foot) + .22f * fine * smooth(.15f, .03f, foot) + .26f * big; k = fmaxf(k * (1 - .30f * pore), .05f); f3 c = s.m.color; s.m.color = F(c.x * k, c.y * powf(k, 1.12f), c.z * powf(k, 1.3f));
  n = norm(n + noiseV(F(x * 1.8f, l * .045f, y * 1.8f), 27u) * (.07f * smooth(.8f, .1f, foot)) + noiseV(F(x * 11, l * .35f, y * 11), 29u) * (.10f * smooth(.12f, .02f, foot))); s.m.rough = clampf(s.m.rough + .12f * ring + .2f * pore, .03f, 1.f);
}
// Standing trunks. BARK extra: below 10 the heading of a branch, 10 * scale = an upright trunk with plates of that scale (oak 50-140), 1000 = smooth beech, 2000 = birch.
// Relief is a height in mm, lit through its slope, so furrows turn dark on the side away from the sun and not only in colour. All of it fades before it is finer than a pixel.
template <class Fn> DEV void emboss(Surf& s, f3& n, float h0, float e, float amp, Fn height) {
  f3 a = norm(F(0, 1, 0) - n * n.y + F(1e-5f, 0, 0)), b = cross(n, a), G = a * (height(s.p + a * e) - h0) + b * (height(s.p + b * e) - h0); G *= amp / e; float g = len(G); if (g > .85f) G *= .85f / g; n = norm(n - G);
}
DEV void trunk(Surf& s, f3& n, float foot) {
  const float S = fminf(s.m.extra * .1f, 20.f), k = 1 / S, big = smooth(1.5f * S, .35f * S, foot), mid = smooth(.45f * S, .12f * S, foot), fine = smooth(.9f, .2f, foot), tiny = smooth(.3f, .06f, foot);
  const f3 p = s.p; const float wob = 1.9f * (noise(F(p.y * k * .08f, p.x * k * .12f, p.z * k * .12f), 31u) - .5f); f3 c = s.m.color; float ridge = .72f;
  if (big > 0) {
    auto height = [&](f3 q) { float l = q.y * k, x = q.x * k + wob, z = q.z * k - wob, a = fabsf(2 * noise(F(l * .075f, x * .36f, z * .36f), 32u) - 1), b = fabsf(2 * noise(F(l * .24f + .5f * x, x * .22f, z * .22f), 33u) - 1);  // long furrows that part and meet, broken across
      return smooth(0.f, .46f, a) * (1 - .55f * mid * (1 - smooth(0.f, .26f, b))) + .34f * mid * (noise(F(l * .40f, x * 1.5f, z * 1.5f), 34u) - .5f); };
    float h = height(p); emboss(s, n, h, fmaxf(.22f * S, .7f * foot), .62f * S * big, height); ridge = mix(.72f, sat(h), big);
  }
  const float patch = noise(p * (.10f * k), 35u) - .5f, run = noise(F(p.y * .0035f, p.x * .022f, p.z * .022f), 36u) - .5f, v = noise(F(p.y * .10f, p.x * .30f, p.z * .30f), 39u) - .5f, w = (noise(F(p.y * .6f, p.x * 5, p.z * 5), 40u) - .5f) * tiny;
  c *= mix(.36f, 1.17f, ridge) * (1 + .38f * run + .40f * fine * v + .34f * w); c = c * F(1 + .22f * patch, 1.f, 1 - .20f * patch);  // rain streaks, warm and grey plates
  float li = smooth(.56f, .70f, noise(p * .016f, 37u)) * smooth(.40f, .62f, noise(p * .13f, 38u)) * ridge; s.m.color = mix(c, F(.25f, .29f, .19f), .50f * li); s.m.rough = clampf(s.m.rough + .1f * (1 - ridge), .03f, 1.f);
  n = norm(n + noiseV(F(p.x * .30f, p.y * .10f, p.z * .30f), 44u) * (.30f * fine) + noiseV(F(p.x * 5, p.y * .6f, p.z * 5), 45u) * (.26f * tiny));
}
DEV void rind(Surf& s, f3& n, float foot, bool birch) {  // thin bark that stretches with the tree: everything runs round the trunk
  const f3 p = s.p; const float near = smooth(9.f, 2.f, foot), fine = smooth(1.6f, .35f, foot), tiny = smooth(.4f, .08f, foot), wave = 7 * (noise(p * .021f, 51u) - .5f), y = p.y + wave;
  auto dash = [&](f3 q) { float Y = q.y + wave; return smooth(birch ? .74f : .78f, birch ? .84f : .90f, noise(F(q.x * .034f, Y * .20f, q.z * .034f), 52u)); };  // pores: short level lips
  auto height = [&](f3 q) { float Y = q.y + wave; return .8f * (noise(F(q.x * .012f, Y * .085f, q.z * .012f), 53u) - .5f) + (birch ? -.35f : .45f) * dash(q) * near; };  // creases
  const float h = height(p), d = dash(p) * near; if (near > 0) emboss(s, n, h, fmaxf(1.2f, .7f * foot), (birch ? 1.9f : 3.2f) * near, height);
  const float patch = noise(p * .0085f, 54u) - .5f, spot = birch ? noise(p * .038f, 55u) : .50f * noise(p * .019f, 55u) + .30f * noise(p * .061f, 60u) + .20f * mix(.5f, noise(p * .21f, 61u), near), run = noise(F(p.x * .030f, p.y * .0030f, p.z * .030f), 56u) - .5f, hair = (noise(F(p.x * .10f, y * 1.1f, p.z * .10f), 57u) - .5f) * fine; f3 c = s.m.color * (1 + .34f * patch + .30f * run + .30f * near * h + .26f * hair);
  if (birch) { c = c * mix(F(1.f), F(1.10f, .90f, .76f), smooth(.55f, .78f, spot)); c = mix(c, F(.075f, .058f, .046f), .82f * d); s.m.rough = clampf(s.m.rough - .18f, .3f, 1.f); }
  else { c = mix(c, F(.22f, .24f, .19f), .42f * smooth(.46f, .72f, spot) * smooth(-.22f, .16f, patch)); c *= 1 - .22f * smooth(.50f, .30f, spot); c = mix(c, c * F(.62f, .72f, .50f), smooth(.06f, .24f, run)); c = mix(c, c * F(.62f, .55f, .47f), .75f * d); }  // pale crusts, green where the rain runs down
  s.m.color = c; n = norm(n + noiseV(F(p.x * .5f, y * .9f, p.z * .5f), 58u) * (.16f * fine) + noiseV(p * 3.5f, 59u) * (.16f * tiny));
}
DEV void bark(Surf& s, f3& n, float foot) {  // plates between dark furrows, fibres, a little lichen
  if (s.m.extra > 15) { if (s.m.extra >= 1000) rind(s, n, foot, s.m.extra >= 2000); else trunk(s, n, foot); return; }
  float l, x, y; axes(s.m, s.p, l, x, y); float wob = 1.6f * (noise(F(l * .08f, x * .12f, y * .12f), 31u) - .5f); x += wob; y -= wob;
  float a = fabsf(2 * noise(F(l * .07f, x * .36f, y * .36f), 32u) - 1), b = fabsf(2 * noise(F(l * .22f, x * 1.1f, y * 1.1f), 33u) - 1), fur = smooth(.0f, .30f, a) * mix(1.f, smooth(.0f, .35f, b), .55f * smooth(1.2f, .25f, foot));
  float fib = (noise(F(l * .4f, x * 5, y * 5), 34u) - .5f) * smooth(.3f, .06f, foot), li = smooth(.58f, .74f, noise(s.p * .045f, 35u)) * smooth(.35f, .6f, noise(s.p * .6f, 36u)) * fur;
  f3 c = s.m.color * (mix(.30f, 1.12f, fur) * (1 + .5f * fib)); s.m.color = mix(c, F(.27f, .30f, .20f), .45f * li); s.m.rough = clampf(s.m.rough + .1f * (1 - fur), .03f, 1.f);
  n = norm(n + noiseV(F(l * .15f, x * .75f, y * .75f), 37u) * (.42f * smooth(2.f, .4f, foot)) + noiseV(F(l * .6f, x * 5, y * 5), 38u) * (.28f * smooth(.3f, .06f, foot)));
}
struct Cell { float a, b; float2 da, db; unsigned id; };  // two nearest seeds: distances, directions, name of the nearest
DEV Cell cells(float x, float y, unsigned s) {
  int X = int(floorf(x)), Y = int(floorf(y)); Cell c; c.a = c.b = 9; c.da = c.db = make_float2(1, 0); c.id = 0;
  for (int j = -1; j <= 1; j++) for (int i = -1; i <= 1; i++) { unsigned h = h3(X + i, Y + j, 0, s); float dx = x - (X + i + .15f + .7f * ((h & 1023) / 1023.f)), dy = y - (Y + j + .15f + .7f * ((h >> 10 & 1023) / 1023.f)), r = sqrtf(dx * dx + dy * dy); float2 q = make_float2(dx / fmaxf(r, 1e-6f), dy / fmaxf(r, 1e-6f));
    if (r < c.a) { c.b = c.a; c.db = c.da; c.a = r; c.da = q; c.id = h; } else if (r < c.b) { c.b = r; c.db = q; } } return c;
}
DEV void waxGrain(Surf& s, f3& n, float foot) {  // pressed flakes: soft tone patches, a fine grain, slightly uneven polish
  float k = 1 + .30f * (noise(s.p * .75f, 51u) - .5f) + .16f * (noise(s.p * 3.6f, 52u) - .5f) * smooth(.3f, .08f, foot); s.m.color = powv(s.m.color, clampf(1 / k, .7f, 1.4f)); s.m.rough = clampf(s.m.rough + .16f * (noise(s.p * 2.4f, 53u) - .5f), .08f, 1.f);
  n = norm(n + noiseV(s.p * 1.7f, 54u) * .05f + noiseV(s.p * 18.f, 55u) * (.13f * smooth(.06f, .015f, foot)));
}

// ---- leaves and petals that carry leaf space: u across (0 = midrib), v root to tip. The pattern lives on the blade, so it bends and sways with it.
// Veins are grooves above and ridges below. Every line is drawn as wide as the pixel needs and fades before it gets finer, so nothing shimmers.
DEV float leaf(Surf& s, f3& n, float foot, int style, unsigned seed) {  // returns how much of the light that passes through is left
  const float U = s.u, V = s.v, au = fabsf(U), sd = float(seed), gu = len(s.gu), gv = len(s.gv); const unsigned h = hash(seed * 2654435761u + 77u); const bool petal = style >= 3, top = s.front;
  float pale = 0, thick = 0, lost = 0; f3 T = F(0.f);  // T = slope of the vein relief
  auto vein = [&](float x, f3 g, float w, float k, float a, float white) {  // x = distance to the line in the units g is the slope of, w = half width
    float G = fmaxf(len(g), 1e-9f), e = .5f * foot * G, W2 = w * w + e * e, q = w / sqrtf(W2), y = expf(-x * x / W2) * a; pale = fmaxf(pale, y * q * white); thick = fmaxf(thick, y * q * fminf(1.f, white + .25f)); T += g * (-2.33f * k * x * y * q * q / (sqrtf(W2) * G)); lost += k * k * a * (1 - q) * .3f; };
  auto fade = [&](float per) { return smooth(.60f, .22f, foot * per); };  // per = lines per mm
  if (style == 1) {
    float wob = .10f * (noise(F(V * 7, U * 1.5f, sd), 201u) - .5f), a = fade(gu * 7), b = fade(gu * 21); vein(U, s.gu, .055f, .45f, fade(gu * 3) * smooth(1.f, .8f, V), 1.f);
    if (a > 0) { float x = (U + wob) * 7, i = rintf(x); if (i != 0) vein(x - i, s.gu * 7, .20f, .24f, a * (.65f + .35f * ((h3(int(i), 3, 0, h) & 255) / 255.f)), .42f); }
    if (b > 0) { float x = (U + wob) * 21, i = rintf(x); vein(x - i, s.gu * 21, .22f, .13f, b, .20f); }
    s.m.color *= 1 + .20f * (noise(F(U * 9, V * 2.6f, sd), 202u) - .5f) * fade(gu * 5);
  } else if (style == 2) {
    vein(U, s.gu, .045f * (1.35f - V), .55f, fade(gu * 3), 1.f);
    const float N = 8 + (h & 3), rise = .20f * au + .11f * au * au, x = (V - rise) * N + (U > 0 ? .5f : 0.f) + ((h >> 4 & 255) / 255.f), i = rintf(x); const f3 g = (s.gv - s.gu * ((U > 0 ? 1.f : -1.f) * (.20f + .22f * au))) * N; unsigned k = h3(int(i), U > 0, 1, h);
    vein(x - i + .16f * au * ((k & 255) / 255.f - .5f), g, .075f * (1.2f - au), .42f, fade(len(g)) * smooth(1.f, .93f, au), .72f);
    float net = fade(fmaxf(gu * 9, gv * 26)); if (net > 0) { Cell c = cells(U * 9 + .6f * noise(F(U * 5, V * 14, sd), 203u), V * 26 + sd, h); vein(c.b - c.a, s.gu * (9 * (c.db.x - c.da.x)) + s.gv * (26 * (c.db.y - c.da.y)), .13f, .24f, net, .34f); }
  } else {
    float fan = U + .05f * (noise(F(U * 4, V * 5, sd), 204u) - .5f), a = fade(gu * 7), b = fade(gu * 17) * smooth(.12f, .40f, V);
    if (a > 0) { float x = fan * 7 + .5f; vein(x - rintf(x), s.gu * 7, .13f, .15f, a, .30f); } if (b > 0) { float x = fan * 17; vein(x - rintf(x), s.gu * 17, .16f, .09f, b, .16f); }
    if (style == 4) for (int o = 0; o < 2; o++) {  // crumpled paper: small flat facets, each leaning its own way
      float m = o ? 2.3f : 1.f, w = fade(fmaxf(gu * 3.2f, gv * 5) * m); if (w <= 0) break; Cell c = cells((U + .10f * noise(F(U * 6, V * 6, sd), 205u)) * 3.2f * m, V * 5 * m + sd, h + o); float e = smooth(0.f, .30f, c.b - c.a);
      T += (s.gu * ((((c.id >> 4 & 255) / 255.f) - .5f) / fmaxf(gu, 1e-9f)) * 1.3f + s.gv * ((((c.id >> 12 & 255) / 255.f) - .5f) / fmaxf(gv, 1e-9f)) * .7f) * (.15f * w * e / m); thick = fmaxf(thick, (1 - e) * .16f * w); }
  }
  // age: every blade its own. Uneven colour, a few spots, sometimes a dry tip or rim
  if (style == 2) {  // tissue swells between the side veins, the blade is never quite flat, each panel and each leaf has its own green
    const float N = 8 + (h & 3), x = (V - .20f * au - .11f * au * au) * N + (U > 0 ? .5f : 0.f) + ((h >> 4 & 255) / 255.f), sg = U > 0 ? 1.f : -1.f, a = fade(gv * N) * smooth(0.f, .2f, au) * smooth(1.f, .8f, au); const f3 g = s.gv - s.gu * (sg * (.20f + .22f * au));
    T += g * (-.17f * a * sinf(2 * PI * x) / fmaxf(len(g), 1e-9f)); f3 w = noiseV(F(U * 1.7f, V * 3.4f, sd), 210u); T += (s.gu * (w.x / fmaxf(gu, 1e-9f)) + s.gv * (w.y / fmaxf(gv, 1e-9f))) * .20f;
    const unsigned k = h3(int(floorf(x)), U > 0, 2, h), e = hash(h + 9u); const float own = (e & 1023) / 1023.f - .5f, warm = (e >> 10 & 1023) / 1023.f, panel = ((k & 255) / 255.f - .5f) * a, rim = smooth(.55f, 1.f, au);
    s.m.color *= (1 + .34f * own) * (1 + .14f * panel) * mix(.90f, 1.08f, smooth(0.f, .8f, au)); s.m.color = s.m.color * mix(F(.86f, .97f, 1.10f), F(1.30f, 1.06f, .72f), sat(warm * warm + .22f * rim * smooth(.3f, 1.f, V)));
  }
  float mott = noise(F(U * 2.2f, V * 6, sd), 206u) - .5f, left = 1; const float age = ((h >> 12) & 255) / 255.f, luck = ((h >> 20) & 255) / 255.f;
  if (!petal) {
    s.m.color *= F(1 + .30f * mott + .10f * (age - .5f), 1 + .15f * mott, 1 - .10f * mott); float ragged = .10f * (noise(F(U * 5, V * 22, sd), 207u) - .5f);
    float dry = luck < .34f ? smooth(1 - .20f * age, 1.02f - .12f * age, V + ragged) : style == 2 && luck > .84f ? smooth(.80f, 1.f, au + ragged) * smooth(.3f, .7f, V) : 0;
    float sp = noise(F(U * 7, V * (style == 1 ? 44 : 20), sd), 208u) * smooth(.9f, .3f, foot * fmaxf(gu * 7, gv * 20)), cut = .955f - .075f * age, spot = smooth(cut, cut + .05f, sp), halo = smooth(cut - .09f, cut, sp) * (1 - spot);
    s.m.color = mix(s.m.color, F(.27f, .25f, .06f), .30f * halo); s.m.color = mix(s.m.color, F(.13f, .075f, .03f), .60f * spot); s.m.color = mix(s.m.color, F(.36f, .27f, .13f), .88f * dry); left = 1 - .55f * fmaxf(spot, dry); s.m.rough = fminf(1.f, s.m.rough + .2f * fmaxf(spot, dry)); pale *= 1 - dry;
  } else { s.m.color *= 1 + .09f * mott; if (luck < .16f) { float dry = smooth(.93f, 1.01f, V + .07f * (noise(F(U * 6, V * 9, sd), 209u) - .5f)); s.m.color = mix(s.m.color, s.m.color * F(.72f, .52f, .30f), .7f * dry); } }
  if (petal) s.m.color *= 1 + .04f * pale; else s.m.color = mix(s.m.color, F(.30f, .36f, .15f), .55f * pale);
  if (!top) { if (!petal) { float y = luma(s.m.color); s.m.color = mix(s.m.color, F(1.25f * y, 1.22f * y, .95f * y), .38f); s.m.spec *= .6f; } s.m.rough = fminf(1.f, s.m.rough + .12f); }  // underside: paler, no wax
  s.m.rough = sqrtf(sqrtf(sq(sq(s.m.rough)) + fminf(lost, .06f))); T = T - s.ns * dot(T, s.ns); float tl = len(T); if (tl > .7f) T *= .7f / tl; f3 m = norm(n + (top ? T : -T)); if (dot(m, top ? s.ng : -s.ng) > .05f) n = m;
  return left * (1 - .42f * thick);
}

// ---- solid wax: light walks through the real thickness and leaves where it finds air. Path length does the colouring: thin walls stay pale, rims go amber.
struct Walk { f3 p, n, ng, w; };
DEV bool waxWalk(World W, Rng& g, const Surf& s, f3 color, float dist, int steps, Walk& r, int ball) {
  auto alb = [](float A) { A = clampf(A, .01f, .985f); return 1 - expf(A * (-5.09406f + A * (2.61188f - 4.31805f * A))); };  // surface colour to scattering albedo
  f3 al = F(alb(color.x), alb(color.y), alb(color.z)); float A = clampf(luma(color), .01f, .985f), mean = fmaxf(dist, .005f) * (1.9f - A + 3.5f * sq(A - .8f));
  unsigned z = hash(g.s ^ hash(g.i * 0x9e3779b9u + ++g.d)) | 1u; auto rnd = [&] { z ^= z << 13; z ^= z >> 17; z ^= z << 5; return fminf(z * 2.3283064e-10f, .9999999f); };
  f3 o = off(s.p, -s.ng), d = cosDir(-s.ng, g.two()); r.w = F(1.f); int in = 1;
  for (int i = 0; i < steps; i++) {
    float t = -logf(1 - rnd()) * mean, e = ball >= 0 ? leaveBall(ball, o, d) : FAR; Hit h = trace(W, o, d, fminf(t, fmaxf(e, 0.f)), VIS_OPAQUE, false);
    if (h.id < 0 && e <= t) { r.p = o + d * fmaxf(e, 0.f); r.n = r.ng = norm(r.p - s.ctr); return true; }
    if (h.id >= 0) {
      Surf q = fetch(h, o, d, 0.f); bool wax = q.m.kind == WAX;
      if (!q.front) { if (wax && --in <= 0) { r.p = q.ps; r.n = q.ns; r.ng = q.ng; return true; } o = off(q.p, q.ng); continue; }
      if (wax) { in++; o = off(q.p, -q.ng); continue; }                                    // overlapping pieces count as one body
      r.w *= q.m.color; float2 u = make_float2(rnd(), rnd()); d = cosDir(q.ng, u); o = off(q.p, q.ng);  // something is embedded in the wax
    } else { o += d * t; r.w *= al; float c = 2 * rnd() - 1, k = sqrtf(fmaxf(0.f, 1 - c * c)), a = 2 * PI * rnd(); d = F(k * cosf(a), k * sinf(a), c); }
    if (i > 3) { float q = fminf(maxc(r.w), .98f); if (rnd() > q) return false; r.w *= 1 / q; }
  }
  return false;
}

// ---- haze. Even air, plus an optional low layer that thins with height, integrated exactly along the ray.
DEV float hazeT(f3 o, f3 d, float t) {
  float n = t; if (P.drift > 0) { float a = fminf(expf(-(o.y - P.driftY) / P.driftH), 4.f), k = d.y / P.driftH, x = k * t; n += P.drift * a * (fabsf(x) < 1e-3f ? t : (1 - expf(-clampf(x, -8.f, 60.f))) / k); }
  return expf(-fmaxf(n, 0.f) / P.fogDist);
}
DEV f3 hazeL(f3 d) { return P.fogColor.x >= 0 ? P.fogColor : dome(norm(F(d.x, clampf(.45f * d.y, .03f, .5f), d.z))) * .95f; }
DEV float hazeTop(f3 d) { return fminf(1e6f, fminf(15e3f, .15f * P.fogDist) / fmaxf(d.y, .002f)); }  // the way out of the haze layer: at most 15 m deep, less in thick mist, with clear sky above
DEV float skyT(f3 o, f3 d) { return hazeT(o, d, hazeTop(d)); }
// Light seen in the haze itself: one point on the view ray, chosen in proportion to the haze there, asks the real scene what light reaches it.
DEV f3 shafts(World W, Rng& g, f3 o, f3 d, float t) {
  t = fminf(t >= FAR ? hazeTop(d) : t, 4 * P.fogDist); float T = hazeT(o, d, t); if (T > .99995f) return F(0.f); float goal = 1 - g.one() * (1 - T), a = 0, b = t;
  if (P.drift > 0) for (int i = 0; i < 14; i++) { float m = .5f * (a + b); if (hazeT(o, d, m) > goal) a = m; else b = m; } else a = b = -logf(goal) * P.fogDist;
  f3 x = o + d * (.5f * (a + b)), r = F(0.f); auto phase = [](float mu) { auto hg = [](float m, float k) { return (1 - k * k) / (4 * PI * powf(1 + k * k - 2 * k * m, 1.5f)); }; return .7f * hg(mu, .6f) + .3f * hg(mu, 0.f); };
  float k = P.rays * (1 - T) * mix(.55f, 1.2f, noise(x * (4 / P.fogDist), 61u));
  if (P.sunPdf > 0) { f3 l = sunDir(g); r += P.sunE * phase(dot(d, l)) * visible(W, x, l, FAR); }
  if (P.nLight) { LightSample ls; if (sampleLight(x, g, ls)) r += ls.L * visible(W, x, ls.d, ls.dist * .9995f) * (phase(dot(d, ls.d)) / ls.pdf); }
  return r * k;
}

extern "C" __global__ void __raygen__tess() {  // Bezier strands to swept segments
  unsigned i = optixGetLaunchIndex().x; const float4* q = P.cp + 4 * size_t(i); const int S = P.segs; float4* v = P.segV + size_t(i) * (S + 1);
  for (int k = 0; k <= S; k++) { float u = float(k) / S; f3 p, t; bez(q, u, p, t); v[k] = make_float4(p.x, p.y, p.z, mix(q[0].w, q[3].w, u)); if (k < S) P.segI[size_t(i) * S + k] = i * (S + 1) + k; }
}

struct Aov { f3 albedo, normal; float keep; };  // keep: how much of the undenoised detail survives (hair, eye facets)
DEV f3 deep(f3 c, float e) { float m = fmaxf(maxc(c), 1e-4f); return powv(c / m, e) * m; }  // light that went through is more saturated than light that bounced off
DEV float eighths(float x) { return floorf(x * 8 + .5f) * .125f; }  // odds in eighths: with samples in multiples of 8 every pixel splits exactly alike, which leaves no grain in the split
DEV f3 run(Rng& g, float px, float py, Aov& aov) {
  const float when = P.nPose > 1 || P.moving ? g.one() : .5f; const World W = P.world[min(int(when * P.nPose), P.nPose - 1)];
  float2 uf = g.two(), ul = disk(g.two()); auto tent = [](float x) { return x < .5f ? sqrtf(2 * x) - 1 : 1 - sqrtf(2 - 2 * x); };
  float sx = (2 * (px + .5f + .75f * tent(uf.x)) / P.width - 1) * P.tanY * P.width / P.height, sy = (1 - 2 * (py + .5f + .75f * tent(uf.y)) / P.height) * P.tanY; f3 o, d;
  auto lensRay = [&](f3 eye, f3 fwd, f3 cR, f3 cU, float iris) { d = fwd + cR * sx + cU * sy; o = eye; if (iris > 0) { f3 q = (cR * ul.x + cU * ul.y) * iris; o += q; d = d * P.focus - q; } d = norm(d); };
  const float sh = when - .5f; lensRay(P.eye + P.dEye * sh, P.fwd + P.dFwd * sh, P.right + P.dRight * sh, P.up + P.dUp * sh, P.lens);
  // near > 0: whatever sits this close rides with the gliding lens (antennae, forefeet). The same lens sample first looks through the lens at mid shutter;
  // finding nothing there, it goes on along the moving ray from that distance, so the world behind blurs and the foreground does not.
  float left = P.moving ? P.near : 0.f; f3 oFar = o + d * left, dFar = d; const float irisNear = fminf(P.lens, .022f); if (left > 0) lensRay(P.nEye, P.nFwd, P.nRight, P.nUp, irisNear);  // her own feelers stay readable however wide the lens opens for the distance
  // spec: the last bounce was mirror-like, so lights are found by hitting them. straight: still what the lens sees directly.
  // lamps: just mirrored by the outer face of a drop or honey, which shows every lamp, also those hidden from the lens and from looking through.
  // glint: a drop's mirror spread over one pixel; the sun in it was already sampled, and this is the density of finding it again. Below 0: do not count it.
  // fake: direct light was already counted along the straight line through a drop, so do not count it again.
  f3 L = F(0.f), beta = F(1.f), from = o, sig = F(0.f); float pdfB = 0, path = 0, glint = 0; const float pix = 2 * P.tanY / P.height; bool spec = true, straight = true, fake = false, lamps = false, haveAov = false; int fur = 0, depth = 0, nspec = 0; aov.albedo = aov.normal = F(0.f); aov.keep = 0;
  auto add = [&](f3 c, bool indirect) { if (!good(c)) return; float m = maxc(c), k = indirect ? P.clampInd : P.clampDir; L += m > k ? c * (k / m) : c; };
  auto guide = [&](f3 a, f3 n, float keep) { if (haveAov) return; haveAov = true; aov.albedo = F(sat(a.x), sat(a.y), sat(a.z)); aov.normal = n; aov.keep = keep; };
  int in = -1; f3 pin = F(0.f), nin = pin;  // the drop the ray is inside of; where it went under a honey or water surface made of triangles
  auto dry = [&](f3 x) { if (in >= 0 || maxc(sig) <= 0) return; f3 q = pin - x; float D = len(q); if (dot(q, nin) < 0 || (D > 1e-4f && blocked(W, x, q / D, D * .999f, VIS_OPAQUE))) sig = F(0.f); };  // came out of a wall somewhere else: no longer under that surface
  // lit haze is gathered once per clear stretch of the view, from airO over airT. A lamp the lens cannot see does not end the stretch: ending it there cut
  // the haze off in the outline of the lamp. Behind a wing a new stretch begins.
  f3 airO = o, airB = F(1.f); float airT = 0; int airN = 0; bool air = P.rays > 0 && P.fogDist > 0 && g.i % unsigned(P.raysEvery) == 0;
  auto litAir = [&](f3 dir, float t) { if (!air) return; air = false; Rng q{g.i / unsigned(P.raysEvery), hash(g.s ^ (0x5bd1e995u + airN++)), 0}; add(airB * shafts(W, q, airO, dir, t >= FAR ? t : airT + t) * float(P.raysEvery), true); };  // own random numbers: skipping some samples must not shift the others out of balance
  for (int it = 0; it < 96; it++) {
    float far = FAR; if (in >= 0) { far = leaveBall(in, o, d); if (far < 0) { in = -1; sig = F(0.f); far = FAR; } }
    if (!straight) left = 0; Hit h; h.id = -1;
    if (left > 0) { h = trace(W, o, d, left, VIS_ALL, false); if (h.id >= 0) left -= h.t; else { o = oFar; d = dFar; path = P.near; left = 0; airO = o; airT = 0; } }
    if (h.id < 0) h = trace(W, o, d, far, VIS_ALL, true); if (h.id < 0 && in >= 0) { h.id = ID_BALL_PASS; h.prim = in; h.t = far; }  // OptiX does not report the inside of a ball
    else if (in >= 0 && h.id == ID_BALL_PASS && P.ballMat[h.prim].kind == P.ballMat[in].kind) { path += h.t; beta *= expv(sig * -h.t); o += d * h.t; f3 c = F(P.ball[h.prim].x, P.ball[h.prim].y, P.ball[h.prim].z); o = off(o, norm(c - o)); if (leaveBall(h.prim, o, d) > leaveBall(in, o, d)) in = h.prim; continue; }  // drops that touch are one body
    const bool hazy = P.fogDist > 0 && spec;
    if (h.id < 0) {
      litAir(d, h.t); f3 s = sky(d, spec); float T = 1; if (hazy) { T = skyT(o, d); s = mix(hazeL(d), s, T); } guide(s, F(0.f), 0); add(beta * s, !spec);
      if (P.sunPdf > 0 && dot(d, P.sun) > P.cosSun && !fake && !straight) add(beta * P.sunL * (T * (glint > 0 ? mis(glint, P.sunPdf) : glint < 0 ? 0.f : spec ? 1.f : mis(pdfB, P.sunPdf))), !spec);  // the lens itself sees the glow, not an oversized disc
      break;
    }
    path += h.t; float foot = pix * path; if (straight && P.lens > 0) foot = fmaxf(foot, .5f * (P.moving && path <= P.near ? irisNear : P.lens) * fabsf(path - P.focus) / P.focus); if (!spec) foot = fmaxf(4 * foot, .15f * h.t);
    Surf s = fetch(h, o, d, foot); f3 wo = -d; const int kind = s.m.kind; if (maxc(sig) > 0) beta *= expv(sig * -h.t);
    if (hazy) { float T = hazeT(o, d, h.t); L += beta * hazeL(d) * (1 - T); beta *= T; }
    const bool hidden = kind == LIGHT && ((spec && s.m.extra >= 2 && !lamps) || (straight && s.m.extra >= 1.5f)); if (hidden) airT += h.t; else litAir(d, h.t);
    if (kind == LIGHT) {
      if (hidden) { o = off(s.p, dot(s.ng, d) > 0 ? s.ng : -s.ng); continue; }
      f3 e = s.front || h.id >= ID_BALL ? s.m.color : F(0.f); guide(F(1.f), s.ns, 0); int li = h.id == ID_BALL_EMIT ? P.ballLight[h.prim] : h.id == ID_TRI_EMIT ? P.triLight[h.prim] : -1;
      float w = glint > 0 && li >= 0 ? mis(glint, lightProxy(P.light[li], from, d, len(s.p - from))) : spec ? 1.f : li < 0 || fake ? 0.f : mis(pdfB, lightProxy(P.light[li], from, d, len(s.p - from))); add(beta * e * w, !spec); break;
    }
    if (kind == WING) {  // one membrane: a soft coloured mirror, otherwise straight through. Lights are sampled for the mirror, so glints stay clean
      f3 ng = s.front ? s.ng : -s.ng, n = dot(s.ns, ng) < 0 ? -s.ns : s.ns; if (dot(n, wo) < .02f) n = ng; float c = clampf(dot(n, wo), .02f, 1.f), a = fmaxf(sq(s.m.rough), .0016f), lv = lam(c, a); f3 R = film(c, s.m.extra);
      const float pr = depth || nspec > 3 ? clampf(maxc(R), .03f, .9f) : clampf(eighths(maxc(R)), .125f, .875f); f3 up = off(s.p, ng), dn = off(s.p, -ng);
      auto lit = [&](f3 l, f3 E, float pdf, float proxy, float dist) {
        float nl = dot(n, l); bool same = dot(l, ng) > 0; f3 f = s.m.color * (WING_VEIL * INV_PI * .5f * fabsf(nl)); float pb = 0;
        if (same && nl > 0) { f3 m = norm(l + wo); float D = ggxD(sat(dot(n, m)), a); f += film(sat(dot(m, wo)), s.m.extra) * (D / (4 * c * (1 + lv + lam(nl, a)))); pb = pr * D / (4 * c * (1 + lv)); }
        if (maxc(f) * maxc(beta) > 1e-6f) add(beta * f * visible(W, same ? up : dn, l, dist) * E * (mis(proxy, pb) / pdf), !spec); };
      if (depth < 3) { if (P.sunPdf > 0) lit(sunDir(g), P.sunL, P.sunPdf, P.sunPdf, FAR); LightSample ls; if (P.nLight && sampleLight(s.p, g, ls)) lit(ls.d, ls.L, ls.pdf, ls.proxy, ls.dist * .9995f); }
      if (g.one() < pr) {
        f3 t, b; onb(n, t, b); f3 m = vndf(F(dot(wo, t), dot(wo, b), c), a, g.two()); m = norm(t * m.x + b * m.y + n * m.z); d = norm(m * (2 * dot(m, wo)) - wo); float nl = dot(n, d); if (nl <= 0 || dot(d, ng) <= 0 || ++depth > P.maxDepth) break;
        guide(F(1.f), n, 0); beta *= film(sat(dot(m, wo)), s.m.extra) * ((1 + lv) / (1 + lv + lam(nl, a)) / pr); pdfB = pr * ggxD(sat(dot(n, m)), a) / (4 * c * (1 + lv)); o = up; from = s.p; glint = 0; spec = straight = fake = false;
      } else { beta *= s.m.color * (F(1.f) - R) * ((1 - WING_VEIL) / (1 - pr)); o = dn; if (straight && in < 0) { air = P.rays > 0 && P.fogDist > 0 && g.i % unsigned(P.raysEvery) == 0; airO = o; airT = 0; airB = beta; } }
      if (maxc(beta) < 1e-4f) break; continue;
    }
    if (passKind(kind)) {  // smooth or frosted drop, water, glass
      if (++nspec > 16) break; f3 n = s.front ? s.ns : -s.ns, ng = s.front ? s.ng : -s.ng; if (dot(n, wo) < .01f) n = ng; bool thin = kind == GLASS && s.m.extra <= 1; float eta = iorOf(s.m), e = s.front || thin ? eta : 1 / eta;
      if (s.m.rough > .04f) { f3 t, b; onb(n, t, b); f3 v = F(dot(wo, t), dot(wo, b), fmaxf(dot(wo, n), 1e-3f)), m = vndf(v, sq(s.m.rough), g.two()); n = norm(t * m.x + b * m.y + n * m.z); }
      float c = sat(dot(n, wo)), Fr = dielectric(c, e); if (thin) Fr = 2 * Fr / (1 + Fr); float pr = Fr >= 1 ? 1.f : nspec == 1 && !depth ? clampf(eighths(Fr), .25f, .75f) : nspec <= 2 && !depth ? clampf(Fr, .2f, .8f) : clampf(Fr, .02f, .98f);
      bool gone = false; lamps = false; if (nspec == 1 && !depth && straight && s.front && !thin && (P.sunPdf > 0 || P.nLight) && s.m.rough <= .04f) {
        const float wide = widen(s.bend, pix * path); if (wide > 2e-5f) {  // curved faces: drops, the meniscus where honey climbs the wall
          const float a = sqrtf(wide + sq(sq(s.m.rough))), lv = lam(c, a), q = 1 / (4 * fmaxf(c, 1e-3f)); f3 up = off(s.p, ng);
          auto lit = [&](f3 l, f3 E, float pdf, float proxy, float dist) {
            float nl = dot(n, l); if (nl <= 0 || dot(l, ng) <= 0) return; f3 m = norm(l + wo); float D = ggxD(sat(dot(n, m)), a), f = dielectric(sat(dot(m, wo)), e) * D * q / (1 + lv + lam(nl, a));
            if (f * maxc(beta) > 1e-6f) add(beta * visible(W, up, l, dist) * E * (f * mis(proxy, pr * D * q / (1 + lv)) / pdf), false); };
          if (P.sunPdf > 0) lit(sunDir(g), P.sunL, P.sunPdf, P.sunPdf, FAR); LightSample ls; if (P.nLight && sampleLight(s.p, g, ls)) lit(ls.d, ls.L, ls.pdf, ls.proxy, ls.dist * .9995f);
          if (g.one() < pr) {
            f3 t, b; onb(n, t, b); f3 m = vndf(F(dot(wo, t), dot(wo, b), fmaxf(c, 1e-3f)), a, g.two()); m = norm(t * m.x + b * m.y + n * m.z); d = norm(m * (2 * dot(m, wo)) - wo); float nd = dot(n, d); if (nd <= 0 || dot(d, ng) <= 0) break;
            beta *= dielectric(sat(dot(m, wo)), e) * ((1 + lv) / (1 + lv + lam(nd, a)) / pr); glint = pr * ggxD(sat(dot(n, m)), a) * q / (1 + lv); o = up; from = s.p; straight = false; lamps = true; continue;
          }
          gone = true; }  // on into the drop: the choice is made
      }
      glint = glint == 0 ? 0.f : -1.f; if (!gone && g.one() < pr) { glint = 0; lamps = s.front && !thin; beta *= Fr / pr; d = n * (2 * dot(n, wo)) - wo; if (dot(d, ng) <= 0) d = norm(d + ng * (1e-3f - 2 * dot(d, ng))); o = off(s.p, ng); straight = false; }
      else {
        beta *= crossTint(s.m) * ((1 - Fr) / (1 - pr)); auto refr = [](f3 i, f3 n, float r) { float c = -dot(i, n), k = 1 - r * r * (1 - c * c); return k < 0 ? F(0.f) : norm(i * r + n * (r * c - sqrtf(k))); };
        if (thin) o = off(s.p, -ng);
        else {
          straight = false; d = refr(d, n, 1 / e); if (dot(d, ng) >= 0) d = norm(d - ng * (dot(d, ng) + 1e-3f));
          if (h.id == ID_CURVE_PASS) {  // curves have no inside hits: cross the round section analytically
            f3 q = d - s.tan * dot(d, s.tan); float ql = fmaxf(len(q), 1e-4f), k = -2 * s.r * dot(q / ql, s.ng) / ql; f3 x = s.p + d * k, m = x - s.ctr; m = norm(m - s.tan * dot(m, s.tan)); f3 w = refr(d, -m, eta); if (dot(w, w) == 0) w = d; d = w; o = off(x, m); beta *= crossTint(s.m) * expv(beer(s.m) * -k);
          } else { o = off(s.p, -ng); sig = s.front ? beer(s.m) : F(0.f); in = s.front && h.id == ID_BALL_PASS ? h.prim : -1; pin = o; nin = ng; }
          if (!spec) fake = true;
        }
      }
      if (!good(beta) || maxc(beta) < 1e-4f) break; continue;
    }
    if (kind == FUR) {
      Hair hr(s, wo); fur++; guide(s.m.color * s.tone, norm(s.ns * .6f + s.tan), smooth(3.f, 1.2f, foot / (pix * path))); straight = false; float ep = eps(s.p); f3 oa = s.ctr + s.ng * (s.r + ep), ob = s.ctr - s.ng * (s.r + ep);
      auto lit = [&](f3 l, f3 E, float pdf, float proxy, float dist) { float pb; f3 f = hr.eval(l, pb); if (maxc(f) * maxc(beta) > 1e-5f) add(beta * f * visible(W, dot(l, s.ng) > 0 ? oa : ob, l, dist, in) * E * (mis(proxy, pb) / pdf), fur > 1 || depth > 0); };
      if (P.sunPdf > 0) lit(sunDir(g), P.sunL, P.sunPdf, P.sunPdf, FAR); if (P.nLight) { LightSample ls; if (sampleLight(s.p, g, ls)) lit(ls.d, ls.L, ls.pdf, ls.proxy, ls.dist * .9995f); }
      float2 u = g.two(), u2 = g.two(); f3 wi = hr.sample(u2.x, u, u2.y); float pb; f3 f = hr.eval(wi, pb); if (!(pb > 1e-9f)) break; beta *= f / pb; o = dot(wi, s.ng) > 0 ? oa : ob; d = wi; from = s.p; pdfB = pb; glint = 0; spec = fake = false;
      if (fur >= P.furBounces) break; if (fur > 3) { float q = fminf(maxc(beta), .97f); if (g.one() > q) break; beta *= 1 / q; } if (!good(beta)) break; continue;
    }
    // opaque surface
    f3 ng = s.front ? s.ng : -s.ng, n = s.front ? s.ns : -s.ns; const bool ball = h.id >= ID_BALL && h.id < ID_CURVE, strand = h.id >= ID_CURVE && h.id < ID_COUNT; const float ex = s.m.extra;
    if (kind == WOOD) wood(s, n, foot); else if (kind == BARK) bark(s, n, foot); else if (kind == WAX && ex >= 0) { waxGrain(s, n, foot); }
    else if (kind == POLLEN && ball) n = norm(n + (noiseV(s.ng * 5.5f, 41u) * .55f + noiseV(s.ng * 12.f, 42u) * .30f) * smooth(.7f, .12f, foot / s.r));  // spiky coat, fixed to the grain
    float share = ex, pass = 1; if ((kind == LEAF || kind == PETAL) && ex > 1) {  // extra = share + style + 8 * seed
      int code = int(ex); share = ex - code; if (s.map && spec && (code & 7) >= 1 && (code & 7) <= 4) pass = leaf(s, n, foot, code & 7, unsigned(code >> 3)); }
    if (dot(n, wo) < .03f) n = norm(n + wo * (.03f - dot(n, wo)) + ng * .02f);
    straight = false; f3 from1 = s.p, os = off(s.front ? s.ps : s.p, ng);
    // share of light that goes through a thin sheet, and its colour
    float tl = 0; f3 kt = s.m.color; if (kind == PETAL) { tl = .6f * (ex == 0 ? .45f : sat(share)); kt = deep(s.m.color, 1.35f) * pass; } else if (kind == LEAF) { tl = ex == 0 ? .40f : sat(share); kt = deep(s.m.color, 1.35f) * F(1.18f, 1.05f, .60f) * pass; }
    else if (kind == CHITIN) { tl = .6f * sat(ex); kt = deep(kt, 1.25f) * F(1.f, .75f, .5f); } else if (kind == SKIN) { tl = .5f * sat(ex); kt *= F(1.f, .5f, .36f); } else if (kind == DIFFUSE || kind == POLLEN) tl = .5f * sat(ex); else if (kind == WAX && ex == 0) { tl = .45f; kt = deep(kt, 1.3f); }
    tl = fminf(tl, .95f); guide(s.m.color + F(s.m.spec), n, kind == COMPOUND ? .5f : 0.f);
    if (++depth > P.maxDepth) break;
    if (kind == WAX && ex != 0) {
      if (s.front && depth <= 4) {  // mirror the surface or walk inside, never both on one path
        float f0 = s.m.spec, Fs = f0 + (1 - f0) * pow5(1 - sat(dot(n, wo))) * (1 - .8f * s.m.rough), p = depth > 1 ? clampf(3 * Fs, .05f, .7f) : clampf(eighths(3 * Fs), .25f, .75f);
        if (g.one() < p) { beta *= 1 / p; s.m.color = F(0.f); }
        else { Walk w; if (!waxWalk(W, g, s, s.m.color, fabsf(ex), depth > 1 ? P.waxSteps / 2 : P.waxSteps, w, ball ? h.prim : -1)) break; beta *= w.w * ((1 - Fs) / (1 - p)); ng = w.ng; n = dot(w.n, ng) > .05f ? w.n : ng; wo = n; from1 = w.p; os = off(w.p, ng); dry(os); s.m.kind = DIFFUSE; s.m.color = F(1.f); s.m.spec = 0; }
      } else { tl = .3f; kt = deep(kt, 1.3f); }
    }
    if (tl > 0) s.m.color *= 1 - tl; Opaque b(s.m, wo, n, foot, widen(s.bend, spec ? pix * path : foot)); const float keep = 1 - tl; kt *= tl; f3 ob = strand ? s.ctr - s.ng * (s.r + eps(s.p)) : off(s.p, -ng);
    const float fwd = kind == LEAF ? .35f : kind == PETAL ? .45f : 0.f; auto onward = [&](f3 l) { return 1 - fwd + 3 * fwd * sq(sq(fmaxf(0.f, -dot(wo, l)))); };  // light through a thin blade keeps some of its direction: the glow when you look toward the sun
    auto lit = [&](f3 l, f3 E, float pdf, float proxy, float dist) {
      float side = dot(l, ng), nl = dot(n, l);
      if (side > (b.wrap > 0 ? -.12f : 0.f)) {
        float pb; f3 f = b.eval(l, pb); if (b.wrap > 0) { float k = .25f * b.wrap, wr = fmaxf(0.f, (nl + k) / (1 + k)) - fmaxf(nl, 0.f); f += b.kd * (kind == SKIN ? F(1.f, .35f, .22f) : kind == POLLEN ? F(1.f, .8f, .45f) : F(.75f, .88f, 1.f)) * (wr * INV_PI * .6f); }
        if (maxc(f) * maxc(beta) > 1e-6f) add(beta * f * visible(W, os, l, dist, in) * E * (mis(proxy, pb * keep) / pdf), depth > 1);
      } else if (tl > 0 && nl < 0) add(beta * kt * visible(W, ob, l, dist, in) * E * (-nl * INV_PI * onward(l) / pdf), depth > 1); };
    if (P.sunPdf > 0) lit(sunDir(g), P.sunL, P.sunPdf, P.sunPdf, FAR); if (P.nLight) { LightSample ls; if (sampleLight(from1, g, ls)) lit(ls.d, ls.L, ls.pdf, ls.proxy, ls.dist * .9995f); }
    from = from1; glint = 0;
    if (tl > 0 && g.one() < tl) { beta *= kt / tl; o = ob; d = cosDir(-n, g.two()); if (dot(d, ng) >= 0) break; beta *= onward(d); pdfB = 0; spec = false; fake = true; dry(o); }  // through the sheet; its direct light is already counted
    else {
      f3 wi = b.sample(g.one(), g.two()); if (dot(wi, ng) <= 0) break; float pb; f3 f = b.eval(wi, pb); if (!(pb > 1e-9f)) break; beta *= f / (pb * keep); o = os; d = wi; pdfB = pb * keep; spec = fake = false;
    }
    if (depth > 2) { float q = fminf(maxc(beta), .95f); if (g.one() > q) break; beta *= 1 / q; } if (!good(beta)) break;
  }
  return L;
}

extern "C" __global__ void __raygen__path() {
  uint3 ix = optixGetLaunchIndex(); size_t px = size_t(ix.y) * P.width + ix.x; f3 c = F(0.f), a = F(0.f), n = F(0.f); float kw = 0;
  for (int k = 0; k < P.spp; k++) { Rng g{unsigned(P.start + k), hash(unsigned(px) ^ hash(P.seed)), 0}; Aov v; c += run(g, float(ix.x), float(ix.y), v); a += v.albedo; kw += v.keep; n += F(dot(v.normal, P.right), dot(v.normal, P.up), -dot(v.normal, P.fwd)); }
  float4 &C = P.hdr[px], &A = P.albedo[px], &N = P.normal[px]; C.x += c.x; C.y += c.y; C.z += c.z; C.w += P.spp; A.x += a.x; A.y += a.y; A.z += a.z; A.w += kw; N.x += n.x; N.y += n.y; N.z += n.z;
}
