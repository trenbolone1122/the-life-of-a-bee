#pragma once
// Modelled tree leaves: rounded or pointed lobes with a side vein in each, puckered tissue, rolled and worn rims.
// Each half of the blade is its own sheet. Its rows follow the side veins, and V is chosen so that the fine veins the shader draws (BROAD) lie on the modelled ones.
#include "meadow_kit.hpp"
namespace bee { namespace foliage {
using namespace meadow::kit;
struct Blade {
  float len = 90, width = .62f, petiole = 6;   // mm; full width as a share of the length
  int lobes = 5; float cleft = .46f, point = 0, spread = .66f, foot = .035f, belly = .46f; // side lobes per half, depth, 0 round .. 1 pointed, forward lean of the veins, width at the root, where it is widest
  bool heart = false;                          // lowest lobes reach backwards past the stalk (ivy)
  float bend = .4f, sway = 0, twist = 0, fold = .14f, droop = .15f;  // along: down, sideways, turn. across: V fold, halves hanging
  float pucker = .010f, ruffle = .20f, roll = .5f;                   // relief between veins (share of the length), waving lobes, rolled rim
  V color{.10f, .18f, .035f}; float age = .5f, share = .34f, rough = .40f; int bites = 0;
  float gold = .15f, uneven = .5f, chewed = 0; // yellowing between veins, how unlike the lobes are, ragged rim
  int fine = 0;                                // 0 about 3300 triangles, 1 about 1000, 2 about 340, 3 about 146, 4 about 88 (no stalk)
};
// What device.cu leaf() will do with a seed: veins per blade, their offset, dryness
struct Pattern { float N, off, age, luck; };
inline const Pattern* patterns() { static const std::vector<Pattern> t = [] { std::vector<Pattern> v(256); for (unsigned s = 0; s < 256; s++) { uint32_t x = s * 2654435761u + 77u; x ^= x >> 16; x *= 0x7feb352du; x ^= x >> 15; x *= 0x846ca68bu; x ^= x >> 16; v[s] = {8.f + (x & 3), (x >> 4 & 255) / 255.f, (x >> 12 & 255) / 255.f, (x >> 20 & 255) / 255.f}; } return v; }(); return t.data(); }

inline void blade(Tris& T, Basis F, const Blade& L, Rng& r) {
  const uint32_t id = r.next(); const float own = float(id >> 12 & 1023) + .37f; const bool dry = r.p(.05f + .15f * L.age);
  unsigned seed = r.next() & 255; for (int k = 0; k < 64; k++, seed = (seed + 37) & 255) { const Pattern& q = patterns()[seed]; if (q.N >= L.lobes + 3 && (q.luck < .34f) == dry && q.luck <= .84f) break; }
  const Pattern pat = patterns()[seed];
  if (L.petiole > 0 && L.fine < 4) {  // stalk, a little swollen where it joins the twig
    V p[4]; V d = F.z; for (int i = 0; i < 4; i++) p[i] = F.p + d * (L.petiole * i / 3.f) - F.y * (L.petiole * .10f * (i / 3.f) * (1 - i / 3.f)); Mat m = green(mix(L.color, V{.24f, .22f, .08f}, .6f), .5f, .15f); const float w = .0085f * L.len; const V c = m.color;
    tube(T, p, 4, L.fine < 2 ? 6 : 3, [&](float u) { return w * (1.25f - .55f * std::sin(PI * std::min(1.f, u * .8f + .1f)) + .1f * u); }, [&](float u, float) { return c * (.75f + .3f * u); }, m); F.p = p[3];
  }
  // midrib: a curve with its own frame
  constexpr int K = 32; struct Fr { V p, x, y, z; } c[K + 1]; V p = F.p; const float w1 = r.f(-.10f, .10f), w2 = r.f(0, 6.28f);
  for (int i = 0; i <= K; i++) {
    float s = float(i) / K, a = L.bend * std::pow(s, 1.35f) + .10f * std::sin(s * 5 + w2) * s, b = L.sway * s + w1 * std::sin(s * 4.2f), t = L.twist * s;
    V z = F.z * std::cos(a) - F.y * std::sin(a), y = F.y * std::cos(a) + F.z * std::sin(a), x = F.x; V z2 = z * std::cos(b) + x * std::sin(b), x2 = x * std::cos(b) - z * std::sin(b); c[i] = {p, x2 * std::cos(t) + y * std::sin(t), y * std::cos(t) - x2 * std::sin(t), z2}; p += z2 * (L.len / K);
  }
  auto rib = [&](float s) { float k = std::min(1.f, std::max(-.35f, s)) * K; int i = std::max(0, std::min(K - 1, int(k))); k -= i; Fr o; o.x = norm(mix(c[i].x, c[i + 1].x, sat(k))); o.y = norm(mix(c[i].y, c[i + 1].y, sat(k))); o.z = norm(mix(c[i].z, c[i + 1].z, sat(k))); o.p = c[i].p + (c[i + 1].p - c[i].p) * k; if (s > 1) o.p += o.z * ((s - 1) * L.len); return o; };
  static const float COL[5][13] = {{0, .045f, .12f, .23f, .36f, .50f, .64f, .77f, .87f, .94f, .98f, 1, 1}, {0, .06f, .20f, .42f, .66f, .86f, 1}, {0, .30f, .74f, 1}, {0, .5f, 1}, {0, .55f, 1}};
  static const float PH[5][10] = {{-.5f, -.485f, -.44f, -.35f, -.19f, 0, .19f, .35f, .44f, .485f}, {-.5f, -.45f, -.27f, 0, .27f, .45f}, {-.5f, -.39f, 0, .39f}, {-.5f, -.28f, .28f}, {-.5f, .05f}}; static const int PN[5] = {10, 6, 4, 3, 2}, AN[5] = {5, 3, 2, 1, 1}, ZN[5] = {13, 8, 5, 3, 2}, CN[5] = {11, 6, 3, 2, 2};
  const int set = std::min(4, std::max(0, L.fine)), C = CN[set], n = L.lobes, R = n * PN[set] + AN[set] + ZN[set]; const float grit = set == 0 ? 1.f : set == 1 ? .6f : .2f; const float hw = .5f * L.width * L.len, own2 = own * .37f + 11;
  Mat m; m.kind = LEAF; m.spec = .042f; m.rough = L.rough; m.extra = plainLeaves() ? std::min(L.share, .95f) : std::min(L.share, .95f) + float(BROAD) + 8.f * float(seed); const bool map = !plainLeaves();
  static thread_local std::vector<V> P, Q, H; static thread_local std::vector<float> VV; P.resize((R + 1) * (C + 1)); Q.resize(P.size()); H.resize(P.size()); VV.resize(P.size());
  for (int half = 0; half < 2; half++) {
    const float s = half ? 1.f : -1.f, offs = pat.off + (half ? .5f : 0.f); const uint32_t hs = id * 2u + half;
    // lobes: uneven places, lengths, depths and tilts
    float at[10], big[10], cut[10], tilt[10]; const float lo = L.heart ? .07f : .19f, hi = L.heart ? .27f : .72f, step = (hi - lo) / std::max(1, n - 1), shift = (half == int(id & 1) ? .26f : -.20f) * step;
    for (int i = 0; i < n; i++) at[i] = lo + step * i + shift + step * r.f(-.32f, .32f) * L.uneven, big[i] = 1 + L.uneven * r.f(-.36f, .22f), cut[i] = L.cleft * (1 + L.uneven * r.f(-.85f, .60f)), tilt[i] = r.f(-1.f, 1.f); at[0] = std::max(.03f, at[0]);
    const int k0 = int(std::ceil(offs + pat.N * .035f)); auto vf = [&](int i) { return (k0 + i - offs) / pat.N; };
    auto lam = [&](float v) { if (v <= at[0]) return (v - at[0]) / std::max(.05f, step); for (int i = 0; i + 1 < n; i++) if (v < at[i + 1]) return i + (v - at[i]) / (at[i + 1] - at[i]); return n - 1 + (v - at[n - 1]) / std::max(.05f, step); };
    auto rowV = [&](float v) { if (v <= at[0]) return vf(0) * v / at[0]; for (int i = 0; i + 1 < n; i++) if (v < at[i + 1]) return lerp(vf(i), vf(i + 1), (v - at[i]) / (at[i + 1] - at[i])); return lerp(vf(n - 1), std::max(.69f, vf(n - 1) + .02f), (v - at[n - 1]) / (1 - at[n - 1])); };
    auto pick = [&](const float* a, float x) { x = std::min(n - 1.f, std::max(0.f, x)); int i = std::min(n - 2, int(x)); if (n < 2) return a[0]; float f = x - i; f = f * f * (3 - 2 * f); return lerp(a[i], a[i + 1], f); };
    struct Bite { float v, r, d; } bite[3]; const int nb = std::min(3, L.bites); for (int i = 0; i < nb; i++) bite[i] = {i && r.p(.6f) ? bite[i - 1].v + bite[i - 1].r * 1.5f : r.f(.16f, .72f), r.f(.030f, .095f), r.f(.45f, 1.15f)}; // caterpillars eat on from the last bite
    const bool hit = nb > 0 && half == int(id >> 1 & 1);
    // the outline, flat: x across, y along from the root. Every lobe is a rounded finger along its own vein, the end lobe a round cap
    struct P2 { float x, y; };
    auto env = [&](float v) { return hw * lerp(L.foot * 2, 1, std::pow(smooth(-.05f, L.belly, v), .85f)) * std::pow(std::max(0.f, 1 - std::pow(v, 2.6f)), .55f); };
    auto leanAt = [&](float v) { return L.heart ? lerp(-.75f, L.spread, smooth(.02f, .42f, v)) : L.spread * lerp(.70f, 1.f, smooth(0, .4f, v)); };
    auto unlam = [&](float x) { if (x <= 0) return at[0] + x * std::max(.05f, step); if (x >= n - 1) return at[n - 1] + (x - n + 1) * std::max(.05f, step); int i = int(x); return lerp(at[i], at[i + 1], x - i); };
    const float v0 = std::max(.012f, unlam(-.5f)), v1 = std::min(.90f, unlam(n - .5f));
    auto spot = [&](float v, float w) { return P2{w, v * L.len + leanAt(v) * w}; }; P2 tip[10], nook[11];
    for (int i = 0; i < n; i++) tip[i] = spot(at[i], env(at[i]) * big[i]); for (int i = 0; i <= n; i++) { float v = i == 0 ? v0 : i == n ? v1 : unlam(i - .5f); nook[i] = spot(v, env(v) * (1 - (i == 0 ? .25f : i == n ? .85f : 1.f) * cut[std::min(n - 1, i)])); }
    if (L.heart && n == 2) {  // ivy: two points a side and a long end, all fanning out from the stalk
      const float W = 2 * hw, l = L.len, j = r.f(-.05f, .05f); tip[0] = {W * .40f * big[0], l * (.02f + j)}; tip[1] = {W * .53f * big[1], l * (.45f + j)}; nook[0] = {W * .13f, -.10f * l}; nook[1] = {W * lerp(.47f, .30f, cut[0] * 1.6f), l * .20f}; nook[2] = {W * lerp(.36f, .19f, cut[1] * 1.6f), l * .57f}; }
    auto rim = [&](int zone, float v, float x) {  // zone -1 below the first lobe, 0.. the lobes with x = -1..1 from notch to notch, n = end lobe with x = 0..1
      P2 q; if (zone < 0) { float g = v / v0, w = lerp(L.foot * hw, nook[0].x, std::pow(g, 1.35f)); q = {w, lerp(0, nook[0].y, g)}; }
      else if (zone < n) { const P2 a = nook[zone], b = nook[zone + 1], t = tip[zone]; const float sn = std::sqrt(std::max(0.f, 1 - x * x)), full = std::pow(sn, .82f), y = lerp(lerp(sn * sn, full, smooth(0, .55f, sn)), 1 - std::pow(std::fabs(x), .92f), L.point), cx = (a.x + b.x) * .5f, cy = (a.y + b.y) * .5f; q = {cx + (b.x - a.x) * .5f * x + (t.x - cx) * y, cy + (b.y - a.y) * .5f * x + (t.y - cy) * y}; }
      else { const P2 a = nook[n]; const float top = L.len * (L.point > .5f ? 1.f : .985f), rx = std::max(a.x * 1.10f, hw * .46f * big[n - 1]), c0 = std::min(.98f, a.x / rx), s0 = std::sqrt(1 - c0 * c0), yc = lerp(a.y, top, .22f), f0 = -std::acos(c0), ph = lerp(f0, .5f * PI, x), up = std::sin(ph); q = {rx * std::pow(std::max(0.f, std::cos(ph)), lerp(.92f, 1.5f, L.point)), up < 0 ? yc + (yc - a.y) * up / s0 : yc + (top - yc) * std::pow(up, 1.05f)}; if (x >= 1) q = {0, top}; return q; }
      return q; };
    // rows sit on the tip, the flanks and the notch of every lobe, so the outline stays round when it is cheap
    struct Row { float v; P2 q; bool eaten = false; };
    auto row = [&](int j) {
      Row o; if (j < AN[set]) { o.v = v0 * j / AN[set]; o.q = rim(-1, o.v, 0); } else if ((j -= AN[set]) < n * PN[set]) { const int i = j / PN[set]; const float f = PH[set][j % PN[set]]; o.v = i == 0 && f < 0 ? lerp(at[0], v0, -2 * f) : i == n - 1 && f > 0 ? lerp(at[i], v1, 2 * f) : unlam(i + f); o.q = rim(i, o.v, 2 * f); } else { const float g = float(j - n * PN[set]) / ZN[set]; o.v = 1 - (1 - v1) * std::pow(1 - g, 1.5f); o.q = rim(n, o.v, g); }
      const float v = o.v; bool eaten = false; float k = 1 - L.chewed * .34f * smooth(.50f, .72f, noise(v * 26 + half * 40, own, 15)) * (.5f + noise(v * 75 + half * 40, own, 16)) + .050f * (noise(v * 17 + half * 40, own, 5) - .5f) + .040f * grit * (noise(v * 52 + half * 40, own, 6) - .5f) * (.4f + L.age);
      if (hit) for (int i = 0; i < nb; i++) { float d = (v - bite[i].v) / bite[i].r; if (std::fabs(d) < 1) k = std::min(k, 1 - .60f * bite[i].d * std::pow(1 - d * d, .38f) * (1 + .5f * (noise(v * 70, own, 8) - .5f))), eaten = true; }
      o.q.x *= k; o.q.y = lerp(v * L.len, o.q.y, k); o.eaten = eaten; return o; };
    for (int j = 0; j <= R; j++) {
      const Row me = row(j); const float v = me.v, w = me.q.x, far = me.q.y - v * L.len, x = lam(v), f = rowV(v), ph = pat.N * f + offs, open = std::pow(std::fabs(std::sin(PI * ph)), .9f);
      const float til = pick(tilt, x), rl = L.roll * (.25f + 1.5f * noise(v * 4.5f + 30 * half, own, 9));
      for (int i = 0; i <= C; i++) {
        const float t = COL[set][i], q = smooth(.78f, 1.f, t); float across = w * t * (1 - .035f * rl * q * q), ahead = far * std::pow(t, 1.18f); const Fr b = rib(v + ahead / L.len); const float a = across / hw;
        float h = L.fold * across - L.droop * across * a + L.ruffle * w * til * t * t * .55f + L.ruffle * .35f * w * t * t * std::cos(TAU * x) * -1.f; const float E = smooth(0, .16f, t) * (1 - .45f * t);
        const float mm = L.len / 90; h += L.pucker * L.len * open * E * (.75f + .6f * noise(t * 4 + 9, ph * 1.3f, hs)); h += L.pucker * .42f * L.len * (noise(across / (4.2f * mm) + 20, (v * L.len + ahead) / (3.4f * mm) + 20, hs + 1) - .5f) * E; h -= .010f * L.len * std::exp(-std::pow(across / (.022f * L.len), 2.f)) * (1 - .6f * v); h -= .13f * rl * w * q * q;
        P[j * (C + 1) + i] = b.p + b.x * (s * across) + b.y * h; Q[j * (C + 1) + i] = b.y; VV[j * (C + 1) + i] = f + .20f * t + .11f * t * t;
        const float px = across + 200 * half, py = v * L.len + ahead, lowf = noise(px / 15 + 7, py / 15 + 7, hs + 2) - .5f, fine = noise(px / 1.7f + 7, py / 1.7f + 7, hs + 3), dots = noise(px / 2.6f + 40, py / 2.6f + 40, hs + 4);
        V k = L.color * (1 + .34f * lowf); k = mix(k, V{k.x * 1.32f, k.y * 1.10f, k.z * .72f}, sat(L.gold * (.8f * open * E + .5f * lowf + .1f))); k = k * (.90f + .20f * smooth(.0f, .9f, t)) * (1 + .16f * smooth(.6f, 1.f, v));
        k = mix(k, V{.25f, .27f, .085f}, .16f * grit * smooth(.72f, .84f, fine)); k = mix(k, V{.052f, .050f, .018f}, (.25f + .45f * L.age) * grit * smooth(.80f, .88f, dots)); k = mix(k, V{.21f, .150f, .058f}, smooth(.90f, 1.f, t) * (me.eaten ? .9f : L.age * (set > 1 ? .35f : 1.f)) * (.15f + 1.1f * smooth(.45f, .75f, noise(v * 13 + 50 * half, own2, 12))));
        H[j * (C + 1) + i] = k;
      }
    }
    static thread_local std::vector<V> N; N.resize(P.size()); auto G = [&](int j, int i) -> const V& { return P[std::min(R, std::max(0, j)) * (C + 1) + std::min(C, std::max(0, i))]; };
    for (int j = 0; j <= R; j++) for (int i = 0; i <= C; i++) { V e = G(j, i + 1) - G(j, i - 1), d = G(j + 1, i) - G(j - 1, i), q = cross(d, e); float l = len(q); V u = Q[j * (C + 1) + i]; q = l > 1e-7f ? q / l : u; if (dot(q, u) < 0) q = -q; N[j * (C + 1) + i] = map ? mapped(q, s * COL[set][i], std::min(.998f, VV[j * (C + 1) + i])) : q; }
    for (int j = 0; j < R; j++) for (int i = 0; i < C; i++) for (int e = 0; e < 2; e++) { int a = j * (C + 1) + i, b = e ? a + C + 2 : a + 1, d = e ? a + C + 1 : a + C + 2; V x = cross(P[b] - P[a], P[d] - P[a]); if (!(dot(x, x) > 1e-10f)) continue; m.color = (H[a] + H[b] + H[d]) / 3.f; T.push_back({P[a], P[b], P[d], N[a], N[b], N[d], m}); }
    if (set == 0) { Mat z = green(mix(L.color, V{.27f, .29f, .11f}, .6f), .5f, .22f); const V zc = z.color; for (int i = 0; i < n; i++) { const int j = AN[0] + i * PN[0] + 5; V q[7]; for (int k = 0; k < 7; k++) { int o = j * (C + 1) + k * (C - 2) / 6; q[k] = P[o] - Q[o] * (.0046f * L.len); } if (len(q[6] - q[0]) < .05f * L.len) continue; tube(T, q, 7, 4, [&](float u) { return .0042f * L.len * (1 - .75f * u); }, [&](float, float) { return zc; }, z); } }
  }
  if (set < 2) { Mat z = green(mix(L.color, V{.27f, .27f, .11f}, .65f), .5f, .2f); const V zc = z.color; const int S = set ? 7 : 14; V q[15]; for (int i = 0; i <= S; i++) { Fr b = rib(.955f * i / S); q[i] = b.p - b.y * (.0122f * L.len * (1 - .75f * i / S)); } tube(T, q, S + 1, set ? 4 : 6, [&](float u) { return .0078f * L.len * (1 - .80f * u); }, [&](float, float) { return zc; }, z); }
}
} }
