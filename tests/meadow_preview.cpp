// CPU look test for the meadow only: a small path tracer over skyGarden's triangles and balls. Not part of the film.
//   meadow_preview <out.ppm> <film seconds> <shot> <width> <spp> [ex ey ez ax ay az vfov aperture focus]   (scene coordinates)
//   meadow_preview plant <out.ppm> <kind> <lod> <how many> <width> <spp> <view height> <view width mm> [seed]   a row of one plant: 0-9 flowers, 10-14 seed grasses, 15-17 turf, 18 plantain and dock, 19 clover, 20 fern, 21 foxglove, 22 bluebell, 23 anemone, 24 toadstool
//   meadow_preview tree <out.ppm> <kind 0-3> <distance the detail is made for> <width> <spp> <eye height> <eye distance> <aim height> <vfov> [seed]   one old tree on bare ground
//   meadow_preview check   collision, wind continuity, finite numbers and timing
#include "meadow.hpp"
#include "meadow_wood.hpp"
#include "field_world.hpp"
#include <chrono>
#include <cstdio>
#include <cstring>
#include <numeric>
#include <omp.h>
using namespace bee;
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
struct Node { float lo[3], hi[3]; int a, n; };  // n > 0 leaf, else children a, a + 1
static std::vector<Node> N; static std::vector<uint32_t> ix; static std::vector<const Tri*> T; static std::vector<V> ce;
static void bound(Node& q, int a, int b) { for (int k = 0; k < 3; k++) q.lo[k] = 1e30f, q.hi[k] = -1e30f; for (int i = a; i < b; i++) for (const V* v : {&T[ix[i]]->a, &T[ix[i]]->b, &T[ix[i]]->c}) for (int k = 0; k < 3; k++) { float f = (&v->x)[k]; q.lo[k] = std::min(q.lo[k], f); q.hi[k] = std::max(q.hi[k], f); } }
static void split(int at, int a, int b) {
  Node q; bound(q, a, b); q.a = a; q.n = b - a; if (q.n > 4) {
    float lo[3] = {1e30f, 1e30f, 1e30f}, hi[3] = {-1e30f, -1e30f, -1e30f}; for (int i = a; i < b; i++) for (int k = 0; k < 3; k++) { float f = (&ce[ix[i]].x)[k]; lo[k] = std::min(lo[k], f); hi[k] = std::max(hi[k], f); }
    int ax = 0; for (int k = 1; k < 3; k++) if (hi[k] - lo[k] > hi[ax] - lo[ax]) ax = k; int m = (a + b) / 2;
    if (hi[ax] > lo[ax]) { constexpr int B = 16; struct Bin { V l{1e30f, 1e30f, 1e30f}, h{-1e30f, -1e30f, -1e30f}; int n = 0; } bin[B]; float s = B * .9999f / (hi[ax] - lo[ax]); auto grow = [](Bin& c, V l, V h) { c.l = {std::min(c.l.x, l.x), std::min(c.l.y, l.y), std::min(c.l.z, l.z)}; c.h = {std::max(c.h.x, h.x), std::max(c.h.y, h.y), std::max(c.h.z, h.z)}; }; for (int i = a; i < b; i++) { auto& c = bin[int(((&ce[ix[i]].x)[ax] - lo[ax]) * s)]; c.n++; for (const V* v : {&T[ix[i]]->a, &T[ix[i]]->b, &T[ix[i]]->c}) grow(c, *v, *v); }
      auto area = [](const Bin& c) { V d = c.h - c.l; return c.n ? d.x * d.y + d.y * d.z + d.z * d.x : 0; }; float R[B]; Bin c; for (int i = B - 1; i > 0; i--) { if (bin[i].n) grow(c, bin[i].l, bin[i].h); c.n += bin[i].n; R[i] = area(c) * c.n; } c = Bin(); float best = 1e38f; int cut = 0; for (int i = 0; i < B - 1; i++) { if (bin[i].n) grow(c, bin[i].l, bin[i].h); c.n += bin[i].n; float v = area(c) * c.n + R[i + 1]; if (v < best) best = v, cut = i; } m = int(std::partition(ix.begin() + a, ix.begin() + b, [&](uint32_t i) { return int(((&ce[i].x)[ax] - lo[ax]) * s) <= cut; }) - ix.begin()); if (m == a || m == b) m = (a + b) / 2; }
    int c; 
#pragma omp critical(nodes)
    { c = int(N.size()); N.resize(c + 2); }
    q.a = c; q.n = 0;
#pragma omp critical(nodes)
    N[at] = q;
    if (b - a > 200000) {
#pragma omp task
      split(c, a, m); split(c + 1, m, b);
#pragma omp taskwait
    } else { split(c, a, m); split(c + 1, m, b); } return; }
#pragma omp critical(nodes)
  N[at] = q;
}
struct Hit { float t = 1e9f, u = 0, v = 0; const Tri* q = nullptr; const Ball* b = nullptr; };
static bool trace(V o, V d, Hit& h, bool any) {
  float id[3] = {1 / d.x, 1 / d.y, 1 / d.z}; int st[96], sp = 0; st[sp++] = 0; auto box = [&](const Node& n) { float a = 1e-3f, b = h.t; for (int k = 0; k < 3; k++) { float p = (n.lo[k] - (&o.x)[k]) * id[k], q = (n.hi[k] - (&o.x)[k]) * id[k]; if (p > q) std::swap(p, q); a = std::max(a, p); b = std::min(b, q); } return a <= b ? a : 1e30f; };
  while (sp) { const Node& n = N[st[--sp]]; if (box(n) > h.t) continue; if (n.n) { for (int i = n.a; i < n.a + n.n; i++) { const Tri& t = *T[ix[i]]; V e = t.b - t.a, f = t.c - t.a, p = cross(d, f); float D = dot(e, p); if (std::fabs(D) < 1e-14f) continue; D = 1 / D; V s = o - t.a; float u = dot(s, p) * D; if (u < 0 || u > 1) continue; V q = cross(s, e); float v = dot(d, q) * D; if (v < 0 || u + v > 1) continue; float z = dot(f, q) * D; if (z > 1e-3f && z < h.t) { h.t = z; h.u = u; h.v = v; h.q = &t; if (any) return true; } } } else { float a = box(N[n.a]), b = box(N[n.a + 1]); int l = n.a, r = n.a + 1; if (a > b) std::swap(a, b), std::swap(l, r); if (b < 1e29f) st[sp++] = r; if (a < 1e29f) st[sp++] = l; } } return h.q;
}
struct Dice { uint32_t s; float f() { s ^= s << 13; s ^= s >> 17; s ^= s << 5; return (s >> 8) * 5.9604645e-8f; } };
static Lighting L; static V sky(V d) { float y = std::max(0.f, d.y), mu = std::max(0.f, dot(d, L.sun)); V c = mix(L.horizon, L.zenith, std::pow(1 - std::exp(-3.2f * y), .85f)) + L.sunRGB * (.04f * std::pow(mu, 6.f) + .12f * std::pow(mu, 48.f) + .4f * std::pow(mu, 600.f)); return d.y < 0 ? V{.10f, .12f, .05f} : c; }
static V cosDir(V n, Dice& r) { float a = 6.2831853f * r.f(), z = 2 * r.f() - 1, q = std::sqrt(std::max(0.f, 1 - z * z)); return norm(n + V{q * std::cos(a), q * std::sin(a), z} * .999f); }
static V mul(V a, V b) { return {a.x * b.x, a.y * b.y, a.z * b.z}; }
static V path(V o, V d, Dice& r) {
  V c, b{1, 1, 1}; for (int k = 0; k < 5; k++) { Hit h; trace(o, d, h, false); if (!h.q) { V s = sky(d); if (k && len(s) > 6) s = s * (6 / len(s)); return c + mul(b, s); } if (!k && L.fog > 0) { float f = std::exp(-h.t / L.fog); c += (sky(norm({d.x, .03f, d.z})) * .9f) * (1 - f); b *= f; }
    const Tri& t = *h.q; V p = o + d * h.t, n = norm(t.na * (1 - h.u - h.v) + t.nb * h.u + t.nc * h.v), g = norm(cross(t.b - t.a, t.c - t.a)); if (dot(g, d) > 0) g = -g; if (dot(n, g) < 0) n = -n; Mat m = t.mat; V col = m.color; if ((m.kind == LEAF || m.kind == PETAL) && m.extra >= 8) m.extra = std::fmod(m.extra, 1.f); else if ((m.kind == LEAF || m.kind == PETAL) && m.extra >= 1) m.extra = std::fmod(m.extra, 1.f);
    if (len(t.na) > 1.5f && len(t.nb) > 1.5f && len(t.nc) > 1.5f) { const int style = int(t.mat.extra) & 7; auto dec = [](V q) { int e = int((len(q) - 2) * 262144 + .5f); return V{((e & 511) - 1) / 254.5f - 1, float(e >> 9) / 511, 0}; }; V a = dec(t.na), e = dec(t.nb), f = dec(t.nc), uv = a * (1 - h.u - h.v) + e * h.u + f * h.v; float x = uv.x, y = uv.y, ax = std::fabs(x), fade = 1 / (1 + h.t * h.t * 4e-6f), k = 0; if (style == 1) k = .5f + .5f * std::cos(x * 28); else if (style == 2) k = std::max(std::exp(-ax * ax * 900), std::pow(.5f + .5f * std::cos((y - ax * .22f) * 62), 14.f)); else k = .35f * std::pow(.5f + .5f * std::cos(x * 24 + 2 * y), 4.f); bool back = dot(t.na, d) > 0; col = col * (1 + fade * (style > 2 ? -.35f * k : .28f * k - .08f)); if (back) col = mix(col, V{.20f, .24f, .15f}, m.kind == LEAF ? .28f : 0); m.extra *= 1 - .35f * fade * k; }
    if (m.kind == WATER) { float cs = std::fabs(dot(n, d)), F = .02f + .98f * std::pow(1 - cs, 5.f); if (r.f() < F) { d = d - n * (2 * dot(n, d)); if (d.y < .01f) d.y = .01f; d = norm(d); o = p + g * .02f; continue; } float e = 1 / 1.333f, cc = -dot(d, n); d = norm(d * e + n * (e * cc - std::sqrt(1 - e * e * (1 - cc * cc)))); b = mul(b, {.62f, .74f, .58f}); o = p - g * .02f; continue; }
    float tr = (m.kind == LEAF || m.kind == PETAL) ? (m.extra == 0 ? .4f : std::max(0.f, m.extra)) : m.kind == POLLEN ? m.extra : 0; V T1 = mul(col, col) * (1 / std::max(.05f, .33f * (col.x + col.y + col.z))); V tc = mix(col, T1, .45f); if (m.kind == LEAF) tc = mul(tc, {1.25f, 1.05f, .7f});
    float nl = dot(n, L.sun); V l = norm(L.sun + V{r.f() - .5f, r.f() - .5f, r.f() - .5f} * .02f); Hit s; bool lit = !trace(p + (nl > 0 ? g : -g) * (.01f + h.t * 2e-6f), l, s, true); if (lit) { if (nl > 0) { V hv = norm(l - d); float a = m.rough * m.rough, nh = dot(n, hv), D = a * a / (3.14159f * std::pow(nh * nh * (a * a - 1) + 1, 2.f)), Fr = m.spec + (1 - m.spec) * std::pow(1 - std::max(0.f, dot(hv, l)), 5.f); c += mul(b, mul(col * (1 - tr) + V{1, 1, 1} * std::min(4.f, D * Fr * .7f), L.sunRGB)) * nl; } else c += mul(b, mul(tc * tr, L.sunRGB)) * -nl; }
    if (r.f() < tr) { b = mul(b, tc); d = cosDir(-n, r); o = p - g * (.01f + h.t * 2e-6f); } else { b = mul(b, col); d = cosDir(n, r); o = p + g * (.01f + h.t * 2e-6f); } if (k > 1) { float q = std::min(.95f, std::max({b.x, b.y, b.z})); if (r.f() > q) break; b = b / q; } } return c;
}
static float agx(float x) { x = std::max(0.f, x); x = x * (2.51f * x + .03f) / (x * (2.43f * x + .59f) + .14f); return std::pow(std::min(1.f, std::max(0.f, x)), 1 / 2.2f); }
static void shoot(const char* out, Scene& s, const Cam& c, int w, int h, int spp, double built) {
  double t1 = now();
  std::vector<Tri> dots; for (auto& b : s.balls) if (len(b.p - c.eye) < 900) { V o[6] = {{1, 0, 0}, {0, 1, 0}, {-1, 0, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}}; for (int k = 0; k < 8; k++) { V p = o[k & 3], q = o[(k + 1) & 3], r = o[4 + (k >> 2)]; Mat m = b.mat; if (m.kind == WATER) { m.kind = PETAL; m.color = {.8f, .85f, .9f}; m.extra = .6f; m.rough = .1f; } dots.push_back({b.p + p * b.r, b.p + q * b.r, b.p + r * b.r, p, q, r, m}); } }
  for (auto* q : {&s.tris, &dots}) for (auto& x : *q) T.push_back(&x); for (auto& f : s.fixed) for (auto& x : f->tris) T.push_back(&x); ix.resize(T.size()); std::iota(ix.begin(), ix.end(), 0); ce.resize(T.size()); for (size_t i = 0; i < T.size(); i++) ce[i] = (T[i]->a + T[i]->b + T[i]->c) / 3; N.reserve(T.size() + 1000); N.resize(1);
#pragma omp parallel
#pragma omp single
  split(0, 0, int(T.size())); double t2 = now();
  V f = norm(c.aim - c.eye), r = norm(cross(f, c.up)), u = cross(r, f); float ty = std::tan(c.vfov * .00872665f); std::vector<unsigned char> px(w * h * 3);
#pragma omp parallel for schedule(dynamic, 2)
  for (int y = 0; y < h; y++) for (int x = 0; x < w; x++) { Dice g{uint32_t((y * 7919 + x) * 2654435761u) | 1u}; for (int i = 0; i < 4; i++) g.f(); V a; for (int k = 0; k < spp; k++) { float sx = (2 * (x + g.f()) / w - 1) * ty * w / h, sy = (1 - 2 * (y + g.f()) / h) * ty, q = c.aperture * std::sqrt(g.f()), b = 6.2831853f * g.f(); V e = r * (q * std::cos(b)) + u * (q * std::sin(b)), d = norm((f + r * sx + u * sy) * c.focus - e), p = path(c.eye + e, d, g); float m = std::max({p.x, p.y, p.z}); if (m > 12) p = p * (12 / m); a += p; } a = a / spp; px[3 * (y * w + x)] = agx(a.x * .8f) * 255; px[3 * (y * w + x) + 1] = agx(a.y * .8f) * 255; px[3 * (y * w + x) + 2] = agx(a.z * .8f) * 255; }
  FILE* o = std::fopen(out, "wb"); std::fprintf(o, "P6 %d %d 255\n", w, h); std::fwrite(px.data(), 1, px.size(), o); std::fclose(o); std::fprintf(stderr, "%zu tris, set %.1fs bvh %.1fs trace %.1fs\n", T.size(), built, t2 - t1, now() - t2);
}
static int plants(int n, char** v) {
  using namespace meadow::kit; namespace flora = meadow::flora; namespace wood = meadow::wood; if (n < 10) return 1; const int kind = std::atoi(v[3]), lod = std::atoi(v[4]), many = std::atoi(v[5]), w = std::atoi(v[6]), h = w * 9 / 16, spp = std::atoi(v[7]); const float y = std::atof(v[8]), wide = std::atof(v[9]); const int seed = n > 10 ? std::atoi(v[10]) : 1; Scene s; meadow::kit::Rng r(77 + seed); L.sun = norm(V{-.55f, .42f, -.62f}); L.sunRGB = {4.2f, 3.3f, 2.2f}; L.horizon = {.70f, .74f, .80f}; L.zenith = {.17f, .33f, .68f}; L.fog = 0; s.light = L;
  for (int i = 0; i < many; i++) { flora::Out o; meadow::kit::Rng q(1000 * seed + i); if (kind < 10) flora::flower(o, q, kind, flora::usual(kind) * q.f(.9f, 1.05f), lod); else if (kind < 15) flora::seedGrass(o, q, kind - 10, 300, lod, q.f(0, .8f)); else if (kind < 18) flora::tuft(o, q, 200, lod, .1f, 8, 1, 1, kind - 15); else if (kind == 18) flora::broad(o, q, 120, lod, 7); else if (kind == 20) wood::fern(o, q, 380, lod); else if (kind == 21) wood::foxglove(o, q, 850, lod); else if (kind == 22) wood::bluebell(o, q, 280, lod); else if (kind == 23) wood::anemone(o, q, 130, lod); else if (kind == 24) wood::toadstool(o.t, q, {0, 0, 0}, q.f(18, 34)); else if (kind == 25) wood::hart(o, q, 230, lod); else if (kind == 26) wood::polypody(o, q, 110, lod); else if (kind == 27) wood::ramsons(o, q, 190, lod); else if (kind == 29) wood::fern(o, q, 300, lod, true); else if (kind == 28) { struct Flat : wood::Site { float D; float soil(float, float) const override { return 0; } float far(V) const override { return D; } bool open(V, float) const override { return false; } bool bright(V, float) const override { return false; } bool taken(V, float) const override { return false; } } at; at.D = lod == 0 ? 400 : lod == 1 ? 1200 : 4000; wood::stone(o.t, at, 0, 0, 100, 900 + seed * 31 + i, 0); } else for (int e = 0; e < 3; e++) flora::cloverLeaf(o, q, {q.f(-9, 9), -2, q.f(-9, 9)}, 50, lod); V at{(i - .5f * (many - 1)) * wide / many, 0, r.f(-10, 10)}; std::fprintf(stderr, "%zu ", o.t.size()); for (auto x : o.t) { x.a += at; x.b += at; x.c += at; s.tris.push_back(x); } }
  Mat m = dull({.05f, .07f, .02f}, .9f); s.tris.push_back({{-3000, 0, -3000}, {3000, 0, 3000}, {3000, 0, -3000}, {0, 1, 0}, {0, 1, 0}, {0, 1, 0}, m}); s.tris.push_back({{-3000, 0, -3000}, {-3000, 0, 3000}, {3000, 0, 3000}, {0, 1, 0}, {0, 1, 0}, {0, 1, 0}, m}); Cam c; c.vfov = 24; c.eye = {0, y + wide * .22f, wide * 1.32f}; c.aim = {0, y, 0}; c.aperture = .5f; c.focus = len(c.eye - c.aim); shoot(v[2], s, c, w, h, spp, 0); return 0;
}
static int oneTree(int n, char** v) {
  using namespace meadow; using kit::dull; if (n < 11) return 1; struct Bare : wood::Site { float D; float soil(float, float) const override { return 0; } float far(V) const override { return D; } bool open(V, float) const override { return bare; } bool bare = std::getenv("MEADOW_BARE") != nullptr; bool bright(V, float) const override { return false; } bool taken(V, float) const override { return false; } } at; const int kind = std::atoi(v[3]), w = std::atoi(v[5]), h = w * 9 / 16; at.D = std::atof(v[4]); const float ey = std::atof(v[7]), ez = std::atof(v[8]), ay = std::atof(v[9]); Scene s; wood::Tree t; t.kind = kind; t.d = at.D; t.seed = n > 11 ? std::atoi(v[11]) : 5; if (kind == wood::BEECH) t.H = 17000, t.R = 400, t.low = 3600, t.wide = 4300; if (kind == wood::BIRCH) t.H = 13000, t.R = 130, t.low = 3200, t.wide = 2300; if (kind == wood::HAZEL) { t.H = 2600; t.R = 26; t.low = 200; t.wide = 1700; wood::bush(s.tris, t, at); } else wood::tree(s.tris, t, at); std::fprintf(stderr, "%zu triangles\n", s.tris.size());
  L.sun = norm(V{.70f, .45f, .35f}); L.sunRGB = {4.6f, 3.6f, 2.4f}; L.horizon = {.62f, .70f, .74f}; L.zenith = {.20f, .36f, .66f}; L.fog = 0; s.light = L; Mat m = dull({.09f, .085f, .05f}, .9f); s.tris.push_back({{-9e4f, 0, -9e4f}, {9e4f, 0, 9e4f}, {9e4f, 0, -9e4f}, {0, 1, 0}, {0, 1, 0}, {0, 1, 0}, m}); s.tris.push_back({{-9e4f, 0, -9e4f}, {-9e4f, 0, 9e4f}, {9e4f, 0, 9e4f}, {0, 1, 0}, {0, 1, 0}, {0, 1, 0}, m}); Cam c; c.vfov = std::atof(v[10]); c.eye = {0, ey, ez}; c.aim = {0, ay, 0}; c.aperture = .02f; c.focus = ez; shoot(v[2], s, c, w, h, std::atoi(v[6]), 0); return 0;
}
namespace bee { namespace meadow { extern bool (*only)(V p, float r); } }
static V seeE, seeF; static float seeC; static bool seen(V p, float r) { V d = p - seeE; float l = len(d); if (l < r + 450) return true; float a = std::acos(std::max(-1.f, std::min(1.f, dot(d, seeF) / l))); return a < seeC + std::asin(std::min(1.f, r / l)); }  // world coordinates
int main(int n, char** v) {
  static const int start[] = {0, 6, 12, 18, 24, 29, 39, 45, 50, 56};
  if (n > 1 && !std::strcmp(v[1], "plant")) return plants(n, v);
  if (n > 1 && !std::strcmp(v[1], "tree")) return oneTree(n, v);
  if (n > 1 && !std::strcmp(v[1], "check")) {
    int bad = 0; for (int shot : {3, 4, 5, 6, 7, 8, 9}) { V sh = yard::shift(shot), c = yard::FLOWER - sh; Scene s, p; double tm = 0; for (int k = 0; k < 5; k++) { float t = start[shot] + 1 + k * .9f; Scene& q = k & 1 ? p : s; q.tris.clear(); q.balls.clear(); q.fixed.clear(); double a = now(); skyGarden(q, {int(t * 60), shot, t, .2f * k, t - start[shot], 5}, c, yard::GROUND - sh.y); if (k) tm += now() - a; }
      size_t nan = 0, off = 0; float jump = 0, near = 1e9f; for (auto& t : s.tris) { nan += !std::isfinite(t.a.x + t.b.y + t.c.z + t.na.x + t.nb.y + t.nc.z); for (V m : {t.na, t.nb, t.nc}) { float l = len(m); off += !(std::fabs(l - 1) < .02f || (l > 1.999f && l < 3.001f)); } }
      if (shot == 4 || shot == 5 || shot == 9) { std::vector<V> cam; for (float u = 0; u < (shot == 4 ? 5 : shot == 5 ? 10 : 8); u += .02f) cam.push_back(yard::eye(shot, u) - sh); auto all = [&](const std::vector<Tri>& T) { for (auto& t : T) if (t.mat.kind != WATER && std::fabs(t.a.x + sh.x) < 700 && t.a.z + sh.z > -100 && t.a.z + sh.z < 5200) { V m = (t.a + t.b + t.c) / 3; for (V q : cam) { if (std::fabs(q.z - m.z) > 60) continue; near = std::min(near, len(q - m)); } } }; all(s.tris); for (auto& f : s.fixed) all(f->tris); }
      Scene q; skyGarden(q, {0, shot, start[shot] + 1 + 4 * .9f + 1 / 60.f, 0, 0, 5}, c, 0); for (size_t i = 0; i < s.tris.size(); i++) if (s.tris[i].mat.kind != WATER) jump = std::max(jump, len(s.tris[i].a - q.tris[i].a)); std::printf("shot %d: %zu moving %zu fixed %zu balls, %.0f ms per frame, nan %zu bad normals %zu, largest step in 1/60 s %.3f mm, nearest to lens %.1f mm\n", shot, s.tris.size(), fixedTris(s), s.balls.size(), tm * 250, nan, off, jump, near); bad += nan > 0; } return bad; }
  if (n > 1 && !std::strcmp(v[1], "count")) { Scene s; skyGarden(s, {1740, 5, 29, 0, 0, 10}, {}, yard::GROUND - yard::FLOWER.y); return 0; }
  if (n < 6) return 1; float t = std::atof(v[2]); int shot = std::atoi(v[3]), w = std::atoi(v[4]), h = w * 9 / 16, spp = std::atoi(v[5]); V sh = yard::shift(shot); float sec = t - start[shot];  Cam c; c.vfov = 62; c.aperture = .02f; c.eye = yard::eye(shot, sec) - sh; c.aim = yard::eye(shot, sec + .45f) - sh; c.focus = 200; if (n > 14) { float f[9]; for (int i = 0; i < 9; i++) f[i] = std::atof(v[6 + i]); c.eye = {f[0], f[1], f[2]}; c.aim = {f[3], f[4], f[5]}; c.vfov = f[6]; c.aperture = f[7]; c.focus = f[8]; } seeE = c.eye + sh; seeF = norm(c.aim - c.eye); seeC = std::atan(std::tan(c.vfov * .00872665f) * 2.04f) + .12f; if (!std::getenv("MEADOW_ALL")) meadow::only = seen;
  Scene s; double t0 = now(); skyGarden(s, {int(t * 60), shot, t, 0, sec, 8}, yard::FLOWER - sh, yard::GROUND - sh.y); double t1 = now(); L = s.light; L.sun = norm(L.sun);
  shoot(v[1], s, c, w, h, spp, t1 - t0);
}
