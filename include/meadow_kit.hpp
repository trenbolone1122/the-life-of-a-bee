#pragma once
// Building blocks for the meadow: random numbers, noise, leaf sheets, tubes, blobs. Private to meadow.cpp.
#include "bee.hpp"
#include <cstring>
namespace bee { namespace meadow { namespace kit {
using Tris = std::vector<Tri>;
constexpr float PI = 3.14159265f, TAU = 6.2831853f, GOLD = 2.39996323f;
struct Rng {
  uint32_t s; explicit Rng(uint32_t q) : s((q * 2654435761u ^ 0x9e3779b9u) | 1u) { next(); next(); next(); }
  uint32_t next() { s ^= s << 13; s ^= s >> 17; s ^= s << 5; return s; }
  float f() { return (next() >> 8) * 5.9604645e-8f; }
  float f(float a, float b) { return a + (b - a) * f(); }
  float n() { return (f() + f() + f() + f() - 2.f) * 1.7320508f; }  // bell, unit deviation
  bool p(float c) { return f() < c; }
};
inline float sat(float x) { return x < 0 ? 0 : x > 1 ? 1 : x; }
inline float smooth(float a, float b, float x) { x = sat((x - a) / (b - a)); return x * x * (3 - 2 * x); }
inline float lerp(float a, float b, float t) { return a + (b - a) * t; }
inline uint32_t hash2(int x, int y, uint32_t s) { uint32_t h = uint32_t(x) * 73856093u ^ uint32_t(y) * 19349663u ^ s * 83492791u; h ^= h >> 16; h *= 0x7feb352du; h ^= h >> 15; h *= 0x846ca68bu; return h ^ h >> 16; }
inline float noise(float x, float y, uint32_t s) {  // 0..1
  int X = int(std::floor(x)), Y = int(std::floor(y)); float a = x - X, b = y - Y; a = a * a * (3 - 2 * a); b = b * b * (3 - 2 * b);
  auto h = [&](int i, int j) { return (hash2(X + i, Y + j, s) >> 8) * 5.9604645e-8f; };
  return lerp(lerp(h(0, 0), h(1, 0), a), lerp(h(0, 1), h(1, 1), a), b);
}
inline float fbm(float x, float y, uint32_t s, int o = 4) { float a = .5f, r = 0, t = 0; for (int i = 0; i < o; i++) { r += a * noise(x, y, s + i); t += a; a *= .5f; x = x * 2.03f + 17.1f; y = y * 2.03f + 5.3f; } return r / t; }
inline V mulv(V a, V b) { return {a.x * b.x, a.y * b.y, a.z * b.z}; }
inline V vary(V c, Rng& r, float k) { float b = 1 + k * r.n() * .6f, h = k * r.n() * .35f; return {std::max(0.f, c.x * b * (1 + h)), std::max(0.f, c.y * b), std::max(0.f, c.z * b * (1 - h))}; }
inline Basis along(V p, V z, float roll = 0) {
  z = norm(z); V u = std::fabs(z.y) < .97f ? V{0, 1, 0} : V{0, 0, 1}, x = norm(cross(u, z)), y = cross(z, x); float c = std::cos(roll), s = std::sin(roll); return {p, x * c + y * s, y * c - x * s, z};
}
// Leaf that grows up and out in direction az from p, upper face towards the middle of the plant.
inline Basis sprout(V p, float az, float lean) { V o{std::cos(az), 0, std::sin(az)}, z = norm(V{0, 1, 0} + o * lean), y = norm(o * -1.f + V{0, lean, 0}); return {p, cross(y, z), y, z}; }
// Petal frame around a flower axis h.z: grows outward at azimuth az, raised by el, upper face along the axis.
inline Basis ray(const Basis& h, float az, float el, float r0, float up = 0) { V o = h.x * std::cos(az) + h.y * std::sin(az), z = o * std::cos(el) + h.z * std::sin(el), y = h.z * std::cos(el) - o * std::sin(el); return {h.p + o * r0 + h.z * up, cross(y, z), y, z}; }

// Vertex normals of a leaf or petal carry its own coordinates in their length, so the shader can draw veins, net and spots where they belong.
// u: -1..1 across, 0 = midrib. v: 0 root, 1 tip. Apply last: whoever turns a normal must keep its length (see keep()).
inline V mapped(V n, float u, float v) { int a = 1 + int((sat(u * .5f + .5f)) * 509 + .5f), b = int(sat(v) * 511 + .5f); return norm(n) * (2 + (a + 512 * b) / 262144.f); }
inline V keep(V turned, V before) { return norm(turned) * len(before); }
inline bool plainLeaves() { static const bool p = [] { const char* e = std::getenv("MEADOW_PLAIN"); return e && std::atoi(e) > 0; }(); return p; }  // 1 = for a shader without leaf coordinates

enum Shape { BLADE, OVATE, PETAL_, STRAP, HEART };
enum Style { PLAIN, GRASS_, BROAD, SILK_, CREPE };  // what the shader draws on the sheet: parallel ribs, a net of veins, fine lengthwise veins, crumpled paper
struct Leaf {
  float len = 40, width = 4;                    // width is the full width at the widest place
  float bend = 0, power = 1.4f, twist = 0;      // radians over the length; bend > 0 droops away from the upper face
  float kink = 0, kinkAt = .6f;                 // a sharp fold across the blade, radians
  float fold = .2f, cup = 0;                    // V fold and round hollow, share of the half width
  float base = .4f, wave = 0, waves = 2, phase = 0, crease = 0;  // rim ripple in mm, folds of thin tissue in mm
  float notch = 0; int teeth = 0; float serr = 0;                // toothed end, share of the length; toothed sides
  float lop = 0, ragged = 0, torn = 0, bite = 0; // one half wider than the other, uneven rim, missing tip, a piece eaten from the rim: shares
  int lobes = 0; float cleft = 0;               // deeply cut sides: lobes along the length, depth as a share of the half width
  float band = 0, creaseF = 6;                  // pale chevron; number of tissue folds across the width
  int nu = 2, nv = 8; Shape shape = BLADE; Style style = PLAIN;
  V c0{.1f, .2f, .04f}, c1{.1f, .2f, .04f}, rim{-1, 0, 0}; float dry = 0;  // root, tip and rim colours; share of the tip gone to straw
  float rough = .45f, extra = .55f, spec = .04f; int kind = LEAF; float blotch = 0; V dark{};  // blotch: share of the length in `dark`
};
struct Drop { V p, n; };
inline float outline(const Leaf& L, float v) {
  switch (L.shape) {
    case BLADE: return lerp(L.base, 1, smooth(0, .28f, v)) * std::pow(std::max(0.f, 1 - std::pow(v, 1.9f)), .95f);
    case OVATE: return std::max(L.base * (1 - v), std::pow(std::sin(PI * std::pow(sat(v), .72f)), .85f));
    case PETAL_: return lerp(L.base, 1, smooth(0, .68f, v)) * std::pow(std::max(0.f, 1 - std::pow(sat((v - .62f) / .38f), 2.6f)), .5f);
    case STRAP: return lerp(L.base, 1, smooth(0, .45f, v)) * (1 - .35f * std::pow(sat((v - .8f) / .2f), 3.f));
    case HEART: return lerp(L.base, 1, std::pow(smooth(0, .8f, v), .9f)) * std::pow(std::max(0.f, 1 - std::pow(sat((v - .7f) / .3f), 2.2f)), .5f);
  }
  return 1;
}
inline void leaf(Tris& T, const Basis& F, const Leaf& L, Rng& r, std::vector<Drop>* wet = nullptr, float wetP = 0) {
  constexpr int KM = 28; V c[KM + 1], n[KM + 1], x[KM + 1], d[KM + 1]; const int U = L.nu, W = L.nv, K = W <= 4 ? 14 : KM; V p = F.p; const uint32_t id = r.next(); const float own = float(id >> 12 & 1023) + .37f, luck = float(id >> 22) / 1023.f;
  auto dice = [&](int k) { return (hash2(int(id), k, 71u) >> 8) * 5.9604645e-8f; };  // more chance for this leaf without touching the caller's numbers
  const bool petal = L.kind == PETAL, broad = L.style == BROAD, capped = L.shape == PETAL_ || L.shape == HEART;
  // The axis is no plain arc: it strays a little to both sides and comes back, so the tip stays where it was aimed.
  const float sway = (petal ? .045f : L.shape == BLADE ? .115f : .085f) * (.55f + .9f * dice(1)), f1 = TAU * dice(2), f2 = TAU * dice(3), f3 = TAU * dice(4);
  for (int i = 0; i <= K; i++) {
    float s = float(i) / K, a = L.bend * std::pow(s, L.power) + (L.kink != 0 ? L.kink * smooth(L.kinkAt - .04f, L.kinkAt + .04f, s) : 0) + .8f * sway * s * std::sin(7.2f * s + f3), b = sway * (std::sin(TAU * s + f1) * smooth(0, .22f, s) + .45f * s * std::sin(14.f * s + f2));
    const float ca = std::cos(a), sa = std::sin(a), cb = std::cos(b), sb = std::sin(b); V z = F.z * ca - F.y * sa; d[i] = z * cb + F.x * sb; x[i] = F.x * cb - z * sb; n[i] = F.y * ca + F.z * sa; if (i) p += (d[i] + d[i - 1]) * (.5f * L.len / K); c[i] = p;
  }
  static thread_local std::vector<V> g, gn, gx; static thread_local std::vector<float> row, tip, map_v; const size_t cells = size_t(U + 1) * (W + 1); g.resize(cells); gn.resize(cells); map_v.resize(cells); gx.resize(W + 1); row.resize(W + 1); tip.resize(U + 1);
  const float hw = L.width * .5f, eaten = .22f + .56f * luck, mouth = (id & 1) ? 1.f : -1.f, crown = U == 1 ? .50f : .64f;
  // Rows: closer together where the outline turns.
  for (int j = 0; j <= W; j++) { float s = float(j) / W; row[j] = capped ? 1 - std::pow(1 - s, 1.22f) : L.shape == OVATE && !L.lobes ? s - .035f * std::sin(TAU * s) : s; }
  if (!capped && !L.lobes && W > 3 && (L.shape == BLADE || L.shape == STRAP || L.kink != 0)) {  // long blades: rows gather where the axis turns, so a bend is a curve and a fold stays crisp
    float sum[KM + 1]; sum[0] = 0; for (int i = 1; i <= K; i++) sum[i] = sum[i - 1] + .55f + std::sqrt(len(d[i] - d[i - 1]) * K); for (int j = 1, i = 1; j < W; j++) { const float s = sum[K] * j / W; while (sum[i] < s) i++; row[j] = (i - 1 + (s - sum[i - 1]) / (sum[i] - sum[i - 1])) / K; }
  }
  // A round end is closed by the last row itself, which runs along the edge from side to side instead of falling into one point.
  const float dent = L.shape == HEART && U >= 4 ? (petal ? .045f + .07f * dice(5) : .05f) : 0, notch = L.notch * (.65f + .7f * dice(6)); float side_end = 1;
  if (capped) { auto top = [&](float a) { float q = 1 - a * a * crown * crown; return L.shape == PETAL_ ? .62f + .38f * std::pow(q, 1 / 2.6f) : .70f + .30f * std::pow(q, 1 / 2.2f); }; side_end = top(1); for (int i = 0; i <= U; i++) { float a = std::fabs(2.f * i / U - 1); tip[i] = top(U == 1 ? 1.f : a) * (1 - dent * (1 - smooth(0, .5f, a))); } }
  // no two outlines alike: where it is widest, how the end is drawn out, a slow unevenness on either side
  const float fa = dice(7), fb = dice(8), uneven = W < 5 ? 0 : petal ? .035f : broad ? .075f : .055f;
  auto shape = [&](float v) {
    if (L.shape == BLADE) return lerp(L.base, 1, smooth(0, .20f + .16f * fb, v)) * std::pow(std::max(0.f, 1 - std::pow(v, lerp(1.6f, 2.5f, fa))), lerp(.88f, 1.10f, fb));
    if (L.shape == OVATE && broad) return std::max(L.base * (1 - v), std::pow(std::max(0.f, std::sin(PI * std::pow(sat(v), lerp(.64f, .80f, fa)))), lerp(.80f, .80f + .45f * fb, smooth(.55f, 1.f, v)))); return outline(L, v); };
  auto lobeAt = [&](float side, float v) { return .5f + .5f * std::cos(TAU * (L.lobes * v + .12f * side)); };  // 1 = in a cut, 0 = middle of a lobe
  auto half = [&](float side, float v) {
    float w = hw * shape(v) * (1 + side * L.lop); if (uneven > 0) w *= 1 + uneven * (2 * noise(v * 3.4f + side * 40 + 80, own, 15) - 1); if (L.ragged > 0) w *= 1 + L.ragged * (1.3f * noise(v * 7 + side * 40 + 80, own, 5) + .7f * noise(v * 19 + side * 40 + 80, own, 6) - 1);
    if (L.lobes) { int k = int(std::floor(L.lobes * v + .12f * side + .5f)); float cut = std::min(.90f, L.cleft * (.74f + .52f * dice(20 + 2 * k + (side > 0)))); w *= 1 - cut * std::pow(lobeAt(side, v), 1.4f) * smooth(.02f, .12f, v) * smooth(1.f, .86f, v); }
    if (L.bite > 0 && side == mouth) { float k = (v - eaten) / .055f; w *= 1 - L.bite * std::exp(-k * k * k * k); } return w;
  };
  // the side veins the shader will draw on this blade: how many, and where the first one starts. The tissue swells between them.
  uint32_t hv = (id >> 4 & 255) * 2654435761u + 77u; hv ^= hv >> 16; hv *= 0x7feb352du; hv ^= hv >> 15; hv *= 0x846ca68bu; hv ^= hv >> 16; const float veins = 8 + (hv & 3), first = (hv >> 4 & 255) / 255.f, swell = broad && U >= 4 ? .060f * hw * smooth(1.2f * veins, 2.5f * veins, float(W)) : 0;
  const float roll = !petal && U >= 6 ? .10f * dice(9) : 0, uneasy = U < 2 || W < 4 ? 0 : (petal ? .045f : L.shape == BLADE ? .13f : .085f) * hw, longW = std::min(9.f, std::max(2.2f, .55f * L.len / std::max(.01f, L.width))), wring = petal ? .05f : .13f;
  for (int j = 0; j <= W; j++) {
    const float v = row[j]; float wide[2]; if (!(L.torn > 0)) wide[0] = half(-1, v * side_end), wide[1] = half(1, v * side_end); 
    for (int i = 0; i <= U; i++) {
      float u = 2.f * i / U - 1, a = std::fabs(u), side = u < 0 ? -1.f : 1.f, e = capped ? v * tip[i] : v; if (L.torn > 0) e *= 1 - L.torn * (.55f + .9f * noise(u * 2.6f + 9, own, 9));
      float w = L.torn > 0 ? half(side, e) : wide[u >= 0];
      if (L.teeth) e *= 1 - notch * (1 - std::fabs(std::sin(.5f * PI * L.teeth * (u + 1)))) * smooth(.45f, 1.f, v); if (L.shape == STRAP) e *= 1 - .07f * a * a * smooth(.5f, 1.f, v);
      if (L.serr > 0 && a > .9f && j && j < W) { float k = .60f + .8f * dice(60 + 2 * j + (u > 0)); w *= 1 + L.serr * ((j & 1) ? k : -k); if (j & 1) e += .34f * (row[j + 1] - v); }  // teeth lean towards the tip
      if (L.lobes) e += .34f * L.cleft / L.lobes * a * std::sqrt(a) * (1 - lobeAt(side, v)) * smooth(0, .1f, v) * smooth(1.f, .9f, v);  // and so do lobes
      float k = sat(e) * K; int q = std::min(K - 1, int(k)); k -= q; V o = mix(c[q], c[q + 1], k), N = norm(mix(n[q], n[q + 1], k)), S = norm(mix(x[q], x[q + 1], k)); float tw = L.twist * lerp(e, e * e * (3 - 2 * e), luck) + wring * e * std::sin(8.f * e + f2), ct = std::cos(tw), st = std::sin(tw); V X = S * ct + N * st; N = N * ct - S * st;
      const float round = (std::sqrt(a * a + .012f) - .10954f) / .89644f; float up = w * (L.fold * (1.18f - .36f * e) * round + L.cup * a * a);  // the fold is a channel, not a crease, and opens towards the tip
      if (L.wave != 0) {  // the rim is longer than the middle, so it ruffles: uneven, and never the same on both sides
        float s = side * 50 + 60, ruffle = .60f * std::sin(PI * L.waves * e + L.phase + side) + 1.5f * (noise(e * L.waves * 1.7f + s, own, 7) - .5f) + .8f * (noise(e * L.waves * 4.3f + s, own, 8) - .5f); float end = petal ? smooth(.55f, 1.f, e) * 1.7f * (noise(u * L.waves * 1.2f + 30, own, 10) - .5f) : 0; up += L.wave * (a * a * ruffle * smooth(.04f, .3f, e) + end);
      }
      if (L.crease != 0) {  // tissue that was folded in the bud: ridges run from the root, wander and split
        float y = u * L.creaseF * .5f + 1.1f * noise(e * 2.4f, own, 11) + 40, f = 1 - 2 * std::fabs(2 * noise(y, e * 1.9f + own, 12) - 1), f2 = 1 - 2 * std::fabs(2 * noise(y * 2.3f, e * 4.6f + own, 13) - 1); up += L.crease * (.75f * f + .38f * f2) * smooth(.02f, .35f, e);
      }
      if (uneasy > 0) up += uneasy * (2 * noise(u * 1.5f + 20, e * longW + own, 16) - 1) * smooth(0, .16f, e) * smooth(1.05f, .8f, e);  // no sheet of tissue is flat
      if (swell > 0) { float y = std::fabs(std::sin(PI * ((e - .20f * a - .11f * a * a) * veins + (u > 0 ? .5f : 0.f) + first))); up += swell * (std::sqrt(y) - .6f) * smooth(0, .22f, a) * (1 - .55f * a) * smooth(0, .1f, e) * smooth(1.f, .85f, e) - (a < .02f ? .035f * hw * (1 - .6f * e) : 0); }
      if (roll > 0) { float y = smooth(.70f, 1.f, a); up -= roll * w * y * y; }
      const int at = j * (U + 1) + i; g[at] = o + X * (u * w) + N * up; map_v[at] = sat(e); if (i == U / 2) gx[j] = X;
    }
  }
  auto G = [&](int i, int j) -> V& { return g[j * (U + 1) + i]; };
  const float lean = std::min(.60f, std::max(.20f, std::fabs(L.fold + 2 * L.cup))) * (L.fold + 2 * L.cup < 0 ? -1.f : 1.f), nerve = U <= 2 && W >= 4 ? (petal ? .10f : .20f) : 0;
  for (int j = 0; j <= W; j++) for (int i = 0; i <= U; i++) {
    V a = G(std::min(U, i + 1), j) - G(std::max(0, i - 1), j) + gx[j] * (.02f * L.width), b = G(i, std::min(W, j + 1)) - G(i, std::max(0, j - 1)), q = cross(b, a); float l = len(q); q = l > 1e-9f ? q / l : F.y;
    if (U == 1) q = q - gx[j] * ((i ? 1.f : -1.f) * lean * (1 - .5f * row[j]));  // two corners across cannot fold, but their normals can: the ribbon still shades as a channel
    if (nerve > 0) q += gx[j] * (nerve * (noise(i * 1.7f + 5, row[j] * longW * 1.6f + own, 17) - .5f)) + norm(b) * (nerve * (noise(i * 1.7f + 5, row[j] * longW * 1.6f + own, 18) - .5f)); gn[j * (U + 1) + i] = norm(q);
  }
  const bool map = L.style != PLAIN && !plainLeaves(); Mat m; m.kind = L.kind; m.rough = L.rough; m.spec = L.spec; m.extra = map ? std::min(L.extra, .95f) + float(L.style) + 8.f * float(id >> 4 & 255) : L.extra; const float warm = (petal ? .05f : .16f) * (dice(10) - .5f), b0 = .95f + .10f * luck; const V tint{b0 * (1 + warm), b0, b0 * (1 - warm)};
  for (int j = 0; j < W; j++) for (int i = 0; i < U; i++) for (int h = 0; h < 2; h++) {
    const bool left = 2 * i + 1 < U; int A[3][2] = {{i, j}, {i + 1, h ? j + 1 : j}, {h ? i : i + 1, j + 1}}; if (left) { if (h) A[0][0] = i + 1; else A[2][0] = i; }  // both halves are cut alike, along the side veins
    int I[3]; for (int q = 0; q < 3; q++) I[q] = A[q][1] * (U + 1) + A[q][0]; const V x0 = g[I[0]], y0 = g[I[1]], z0 = g[I[2]], area = cross(y0 - x0, z0 - x0); if (dot(area, area) < 1e-12f) continue;
    float u = 0, v = 0; for (auto& q : A) { u += 2.f * q[0] / U - 1; v += row[q[1]]; } u /= 3; v /= 3;
    V k = mix(L.c0, L.c1, smooth(0, 1, v)); float a = std::fabs(u); if (L.rim.x >= 0) k = mix(k, L.rim, smooth(.55f, 1.f, std::max(a, smooth(.75f, 1.f, v))));
    if (L.band > 0) k = mix(k, V{.38f, .48f, .27f}, L.band * std::exp(-std::pow((v - .52f + .22f * a) / .075f, 2.f))); if (L.blotch > 0) k = mix(L.dark, k, smooth(L.blotch * .6f, L.blotch, v + .04f * std::sin(9 * u)));
    if (L.dry > 0) k = mix(k, V{.50f, .39f, .18f}, smooth(1 - L.dry, 1 - .45f * L.dry, v + .10f * (noise(u * 2 + 20, own, 14) - .5f)));
    if (!petal) { float q = .55f * smooth(.55f, 1.f, v) + (U >= 6 ? .45f * smooth(.72f, .95f, a) : 0); k = {k.x * (1 + .17f * q), k.y * (1 + .07f * q), k.z * (1 - .10f * q)}; }  // older towards the tip and the rim
    m.color = mulv(k, tint); V N[3]; for (int q = 0; q < 3; q++) N[q] = map ? mapped(gn[I[q]], 2.f * A[q][0] / U - 1, map_v[I[q]]) : gn[I[q]]; T.push_back({x0, y0, z0, N[0], N[1], N[2], m});
  }
  if (wet) for (int j = 1; j < W; j++) if (r.p(wetP)) { int i = r.next() % (U + 1); V N = gn[j * (U + 1) + i]; if (N.y < 0) N = -N; wet->push_back({G(i, j), N}); }
}
// Smooth tube through n points. rad(u), col(u, angle) with u 0..1 along it. Returns the frame at its end.
// Green stalks swell and taper in their normals too, and carry leaf space, so the shader runs fine ribs along them.
template <class R, class C> Basis tube(Tris& T, const V* p, int n, int sides, R rad, C col, Mat m) {
  Basis f = along(p[0], p[1] - p[0]); static thread_local std::vector<V> q, w; q.resize(n * sides); w.resize(n * sides); const bool stalk = m.kind == LEAF, ribs = stalk && sides >= 5 && m.extra > 0 && m.extra < 1 && !plainLeaves();
  if (ribs) m.extra = std::min(m.extra, .95f) + float(GRASS_) + 8.f * float(hash2(int(m.color.x * 65536), int(m.color.y * 65536), 33) & 255);
  for (int i = 0; i < n; i++) { const int i0 = std::max(0, i - 1), i1 = std::min(n - 1, i + 1); V e = p[i1] - p[i0], z = norm(e), x = norm(f.x - z * dot(f.x, z)); f = {p[i], x, cross(z, x), z}; float r = rad(float(i) / (n - 1)), slope = stalk ? std::clamp((rad(float(i1) / (n - 1)) - rad(float(i0) / (n - 1))) / std::max(1e-6f, len(e)), -1.f, 1.f) : 0; for (int k = 0; k < sides; k++) { float a = TAU * k / sides; V o = f.x * std::cos(a) + f.y * std::sin(a); w[i * sides + k] = stalk ? norm(o - z * slope) : o; q[i * sides + k] = p[i] + o * r; } }
  const int turn = (sides + 1) / 2; auto across = [&](int k) { return k <= turn ? .15f + .8f * k / turn : .15f + .8f * (sides - k) / (sides - turn); };  // there and back again, so the ribs meet all the way round
  auto put = [&](int a, int b, int c, float ua, float ub, float uc, float va, float vb, float vc) { if (ribs) T.push_back({q[a], q[b], q[c], mapped(w[a], ua, va), mapped(w[b], ub, vb), mapped(w[c], uc, vc), m}); else T.push_back({q[a], q[b], q[c], w[a], w[b], w[c], m}); };
  for (int i = 0; i + 1 < n; i++) for (int k = 0; k < sides; k++) { int a = i * sides + k, b = i * sides + (k + 1) % sides, c = a + sides, d = b + sides; m.color = col((i + .5f) / (n - 1), TAU * k / sides); const float u0 = across(k), u1 = across(k + 1), v0 = .72f * i / (n - 1), v1 = .72f * (i + 1) / (n - 1); put(a, b, d, u0, u1, u1, v0, v0, v1); put(a, d, c, u0, u1, u0, v0, v1, v1); }
  return f;
}
// Ellipsoid, half length l along z, half widths a and b. q = 0: eight faces, otherwise q rings.
inline void blob(Tris& T, const Basis& f, float l, float a, float b, Mat m, int q = 0) {
  auto P = [&](V u) { return f.p + f.x * (u.x * a) + f.y * (u.y * b) + f.z * (u.z * l); }; auto N = [&](V u) { return norm(f.x * (u.x / a) + f.y * (u.y / b) + f.z * (u.z / l)); };
  auto put = [&](V x, V y, V z) { T.push_back({P(x), P(y), P(z), N(x), N(y), N(z), m}); };
  if (!q) { V e[4] = {{1, 0, 0}, {0, 1, 0}, {-1, 0, 0}, {0, -1, 0}}; for (int k = 0; k < 4; k++) { put(e[k], e[(k + 1) & 3], {0, 0, 1}); put(e[(k + 1) & 3], e[k], {0, 0, -1}); } return; }
  int S = 2 * q; auto D = [&](int i, int j) { float t = PI * i / q, s = TAU * j / S; return V{std::sin(t) * std::cos(s), std::sin(t) * std::sin(s), std::cos(t)}; };
  for (int i = 0; i < q; i++) for (int j = 0; j < S; j++) { if (i) put(D(i, j), D(i + 1, j), D(i, j + 1)); if (i < q - 1) put(D(i + 1, j), D(i + 1, j + 1), D(i, j + 1)); }
}
// Tapered stalk that keeps its thickness to the end, so what it carries never looks detached. sag lets the far end droop.
inline V twine(Tris& T, V a, V b, float w0, float w1, Mat m, int sides = 3, int seg = 1, float sag = 0) {
  V p[9]; seg = std::min(seg, 8); if (seg == 1) p[0] = a, p[1] = b - V{0, sag, 0}; else for (int i = 0; i <= seg; i++) { float u = float(i) / seg; p[i] = mix(a, b, u) - V{0, sag * u * u, 0}; } V c = m.color;
  tube(T, p, seg + 1, sides, [&](float u) { return lerp(w0, w1, u); }, [&](float, float) { return c; }, m); return p[seg];
}
// Seed, bud or scale: pointed spindle of half length l, half widths a and b, with a crease down the back when it has sides to spare.
inline void grain(Tris& T, const Basis& f, float l, float a, float b, Mat m, int rings = 3, int sides = 5, float belly = .40f) {
  auto R = [&](float v) { return v < belly ? std::pow(std::sin(.5f * PI * v / belly), .75f) : std::pow(std::max(0.f, std::cos(.5f * PI * (v - belly) / (1 - belly))), .95f); }; const V base = m.color; V P[10][12], N[10][12]; rings = std::min(rings, 8); sides = std::min(sides, 12);
  for (int i = 0; i <= rings + 1; i++) { float v = float(i) / (rings + 1), r = R(v), s = (R(std::min(1.f, v + .04f)) - R(std::max(0.f, v - .04f))) / (std::min(1.f, v + .04f) - std::max(0.f, v - .04f)); for (int j = 0; j < sides; j++) { float t = TAU * (j + .5f * (i & 1)) / sides, c = std::cos(t), q = std::sin(t), g = sides > 6 ? 1 - .20f * std::pow(std::max(0.f, q), 14.f) : 1; P[i][j] = f.p + f.x * (c * a * r) + f.y * (q * b * r * g) + f.z * ((2 * v - 1) * l); N[i][j] = norm(f.x * (c / a) + f.y * (q / b) - f.z * (std::clamp(s, -4.f, 4.f) * .5f / l)); } }
  auto put = [&](int i, int j, int i2, int j2, int i3, int j3) { V x = P[i][j], y = P[i2][j2], z = P[i3][j3], n = cross(y - x, z - x); if (dot(n, n) < 1e-14f) return; T.push_back({x, y, z, N[i][j], N[i2][j2], N[i3][j3], m}); };
  for (int i = 0; i <= rings; i++) { for (int j = 0; j < sides; j++) { int e = (j + 1) % sides; if (sides > 6) m.color = base * ((j & 1) ? .90f : 1.08f); if (i & 1) { put(i, j, i, e, i + 1, e); put(i, j, i + 1, e, i + 1, j); } else { put(i, j, i, e, i + 1, j); put(i, e, i + 1, e, i + 1, j); } } }
}
// Small folded leaf of four faces, for twigs seen from a metre or more. Its size decides its habit: one side fuller than the other, the tip drawn aside and down.
inline void sprig(Tris& T, V p, V d, V n, float l, float w, const Mat& m, bool fine = true) {
  uint32_t bl, bw; std::memcpy(&bl, &l, 4); std::memcpy(&bw, &w, 4); const uint32_t h = hash2(int(bl), int(bw), 91u); const float q1 = (h & 255) / 255.f - .5f, q2 = (h >> 8 & 255) / 255.f - .5f, q3 = (h >> 16 & 255) / 255.f - .5f;
  d = norm(d); V x = norm(cross(n, d)); n = cross(d, x); const V c = p + d * l - n * (l * (.12f + .12f * q1)) + x * (w * .55f * q2), u = norm(n - x * .45f - d * .08f), v = norm(n + x * .45f - d * .08f), e = norm(n + d * (.26f + .24f * q1) + x * (.3f * q2)), n0 = norm(n - d * .16f);
  if (!fine) { V a = p + d * (l * (.42f + .13f * q3)) + n * (w * .22f) + x * (w * (1 + .22f * q1)), b = p + d * (l * (.42f - .13f * q3)) + n * (w * (.22f + .12f * q2)) - x * (w * (1 - .22f * q1)); T.push_back({p, a, c, n0, u, e, m}); T.push_back({p, c, b, n0, e, v, m}); return; }
  auto at = [&](float s, float up, float across) { return p + d * (l * s) + n * (w * up) + x * (w * across); }; const V u2 = norm(u + d * .26f), v2 = norm(v + d * .26f), a1 = at(.27f + .08f * q3, .28f, .94f + .16f * q1), a2 = at(.65f + .08f * q3, .14f + .10f * q2, .78f + .16f * q1 + .10f * q2), b1 = at(.27f - .08f * q3, .28f, -.94f + .16f * q1), b2 = at(.65f - .08f * q3, .14f - .10f * q2, -.78f + .16f * q1 + .10f * q2);
  T.push_back({p, a1, a2, n0, u, u2, m}); T.push_back({p, a2, c, n0, u2, e, m}); T.push_back({p, b2, b1, n0, v2, v, m}); T.push_back({p, c, b2, n0, e, v2, m});
}
// Hair-thin filament as one or two slim triangles, crossed so it never vanishes edge-on. Its normals turn from edge to edge, so it shades round.
inline void hair(Tris& T, V a, V b, float w, Mat m, bool cross2 = true) { V d = b - a, x = cross(d, std::fabs(d.y) < .9f * len(d) ? V{0, 1, 0} : V{1, 0, 0}); x = norm(x); V y = norm(cross(d, x)); T.push_back({a - x * w, a + x * w, b, norm(y - x * .65f), norm(y + x * .65f), y, m}); if (cross2) T.push_back({a - y * w, a + y * w, b, norm(x - y * .65f), norm(x + y * .65f), x, m}); }
inline Mat dull(V c, float rough = .6f, float extra = 0) { Mat m; m.color = c; m.rough = rough; m.kind = DIFFUSE; m.spec = .035f; m.extra = extra; return m; }
inline Mat green(V c, float rough = .45f, float extra = .35f) { Mat m; m.color = c; m.rough = rough; m.kind = LEAF; m.spec = .04f; m.extra = extra; return m; }
inline Mat silk(V c, float rough = .5f, float extra = .7f) { Mat m; m.color = c; m.rough = rough; m.kind = PETAL; m.spec = .035f; m.extra = extra; return m; }
}}}
