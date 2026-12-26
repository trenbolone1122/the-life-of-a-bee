// The two pairs of wings: folded over the abdomen, spread, or beating. Shapes and motion come from bee_wing.hpp; this file picks the detail,
// samples the open shutter and sets the materials. Beating wings are built N times inside one exposure, see MOTION BLUR in render_params.h.
#include "bee.hpp"
#include "bee_wing.hpp"
#include <optional>
namespace bee {
namespace {
namespace bw = beewing;
constexpr double SCREEN = 60, SHUTTER = .5;   // frames a second; share of the frame the shutter is open
constexpr float TAU_F = 6.2831853f;

enum Use { STILL, SLOW, FAST, FAN };                      // at rest; a short smear; a long one; a full fan, whose veins have melted into the membrane
bw::Detail mesh(int span, int hook, int chord, int around, double step, double relief) { bw::Detail d; d.span = span; d.hook = hook; d.chord = chord; d.around = around; d.veinStep = step; d.relief = relief; return d; }
bw::Detail detail(int lod, Use use) {
  if (lod <= 0) return use == STILL ? mesh(30, 14, 30, 10, .07, .011) : use == SLOW ? mesh(11, 5, 12, 5, .22, .011) : use == FAST ? mesh(7, 3, 6, 4, .34, .008) : mesh(8, 4, 12, 0, 1, .008);
  if (lod == 1) return use == STILL ? mesh(12, 5, 12, 6, .20, .011) : use == FAN ? mesh(4, 2, 8, 0, 1, 0) : mesh(3, 1, 3, 3, .9, 0);
  if (lod == 2) return use == STILL ? mesh(3, 1, 3, 2, .6, 0) : mesh(1, 1, 2, 0, 1, 0);
  return mesh(1, 1, 1, 0, 1, 0);
}
const bw::Rig& kit(int lod, Use use) {
  static const std::vector<bw::Rig> all = [] { std::vector<bw::Rig> r; for (int l = 0; l < 4; ++l) for (int u = 0; u < 4; ++u) r.emplace_back(detail(l, Use(u))); return r; }();
  return all[size_t(lod * 4 + use)];
}
float hash(int a, int b) { uint32_t h = uint32_t(a) * 374761393u + uint32_t(b) * 668265263u; h = (h ^ (h >> 13)) * 1274126177u; return float((h ^ (h >> 16)) & 0xffffff) / 16777216.f; }
float smooth(float a, float b, float x) { x = std::min(1.f, std::max(0.f, (x - a) / (b - a))); return x * x * (3 - 2 * x); }
V v3(const bw::Vec3& p) { return {float(p.x), float(p.y), float(p.z)}; }
V v3(const bw::Float3& p) { return {p.x, p.y, p.z}; }

// Film thickness in microns: thicker at the root and along the front edge, drifting slowly between. Thin film (.3-.6) looks like a soap bubble; this range stays pale.
float film(float x, float y, int wing, int seed) {
  const float r = x / 9.13f, s = hash(seed, 71) * TAU_F;
  return std::min(1.3f, std::max(.6f, .80f + .28f * (1 - r) * (1 - r) + .10f * std::exp(-y * 1.6f) + .085f * std::sin(1.25f * x + .9f * y + s + wing) + .055f * std::sin(2.3f * y - .8f * x + 2 * s)));
}
// Worn edge: how far (mm) the margin has frayed back at this place. Zero on a young bee.
float fray(float along, float age, int seed) {
  const float w = smooth(.62f, 1.f, age); if (w <= 0) return 0;
  const float u = along * 3.1f, i = std::floor(u), f = u - i, a = hash(int(i), seed), b = hash(int(i) + 1, seed), n = a + (b - a) * f * f * (3 - 2 * f);
  return w * .42f * std::max(0.f, n - .45f) / .55f;
}

// Standing with the abdomen raised past what breathing does (.08) and the wings going: she is fanning, with the wider stroke, steeper plane and slower beat measured for it.
double fanning(const Actor& a) { return smooth(.08f, .115f, a.abdomen) * (1 - smooth(0.f, .5f, a.flight)); }
bw::State stateOf(const Actor& a, double beats) {
  const double deploy = std::clamp(double(a.deploy), 0., 1.), gain = std::max(0.f, a.stroke), fan = fanning(a);
  const bw::Gait hover = bw::gaitOf(bw::Mode::Hover), fanned = bw::gaitOf(bw::Mode::Fanning);
  bw::State s; s.t = a.t; s.beats = beats; s.phase = beats - std::floor(beats); s.g = hover; s.g.open = deploy;
  s.g.hz = bw::mix(hover.hz, fanned.hz, fan); s.g.tilt = bw::mix(hover.tilt, fanned.tilt, fan);
  s.g.flap = std::min(1., gain) * smooth(.78f, .85f, float(deploy));                        // the hooks have closed at .8, so she never beats half folded
  s.g.stroke = std::min(140., bw::mix(hover.stroke, fanned.stroke, fan) * std::max(1., gain)); s.g.mean = bw::strokeCentre(s.g.stroke);   // larger strokes grow forward
  s.splay = 5 * (hash(a.seed, 11) - .3); s.lift = std::max(0.f, a.abdomen) * (180 / bw::PI) * .8;
  return s;
}
}  // namespace

void wings(Scene& s, const Actor& a) {
  if (a.pov) return;
  const int lod = std::min(3, std::max(0, a.lod));
  const bw::State now = stateOf(a, a.beats);
  // How much of a beat one exposure sees. From one beat up the fan is even, so one whole beat stands for all of them and cannot flicker.
  const double seen = now.g.flap > .001 ? std::min(1., now.g.hz * std::fabs(double(a.speed)) / SCREEN * SHUTTER) : 0, smear = seen * 2 * now.g.stroke * bw::DEG * now.g.flap * bw::plan::FORE;
  const float melt = smooth(5.f, 16.f, float(smear));                                                        // past here neighbouring moments of a vein stand apart as spokes
  const int N = smear < .02 ? 1 : lod == 0 ? (smear < 6 ? 16 : 32) : lod == 1 ? (melt < 1 ? 16 : 32) : lod == 2 ? 16 : 4;
  const Use use = N == 1 ? STILL : melt >= 1 ? FAN : N == 16 ? SLOW : FAST;
  std::optional<bw::Rig> thin; if (lod <= 1 && use != FAN && melt > 0) { bw::Detail d = detail(lod, use); d.thick = 1 - melt; thin.emplace(d); }
  const bw::Rig& rig = thin ? *thin : kit(lod, use);
  const bw::Topology &sheet = rig.membrane(), &tube = rig.veins();
  const size_t nm = sheet.part.size(), nv = tube.part.size(), each = nm + nv;
  const float young = 1 - smooth(0.f, .35f, a.age), old = smooth(.6f, 1.f, a.age);
  const V clear = mix(mix(V{.88f, .84f, .765f}, V{.88f, .87f, .84f}, young), V{.83f, .76f, .64f}, old);        // milky when new, browner with age
  // ART: a fan is spread so thin that the real tint would not be seen. It gets denser, smoke brown, and fades out at its free edges so that the moments merge.
  const V smoke{.105f, .093f, .077f}; const V sheetCol = lod > 1 ? mix(clear, smoke, .62f * melt) : clear;
  const V dark = mix(V{.060f, .025f, .010f}, V{.24f, .15f, .08f}, young), pale = mix(V{.115f, .050f, .019f}, V{.34f, .23f, .13f}, young);

  // Per-face values that do not move.
  std::vector<Mat> look(each); std::vector<uint8_t> keep(each * 2, 1);
  for (size_t f = 0; f < nm; ++f) {
    const auto &p = sheet.rest[sheet.index[0][3 * f]], &q = sheet.rest[sheet.index[0][3 * f + 1]], &r = sheet.rest[sheet.index[0][3 * f + 2]];
    const float x = float(p.x + q.x + r.x) / 3, y = float(p.y + q.y + r.y) / 3; const int wing = sheet.part[f];
    const float base = 1 - smooth(.2f, 1.6f, x);                                                             // leathery at the hinge
    const float beyond = wing ? smooth(4.6f, 5.6f, x) : smooth(7.0f, 8.2f, x + .35f * y);                    // past the last veins the wing is finely pleated: softer, less coloured
    float rim = 0; for (int k = 0; k < 3; ++k) { const uint32_t c = sheet.index[0][3 * f + size_t(k)]; const float u = sheet.uv[2 * c], v = sheet.uv[2 * c + 1]; rim += (u > .999f || (v > .999f && (wing || u > .58f))) ? .5f : 0; }
    float body = 0; if (lod <= 1 && melt > 0) {
      const auto& t0 = bw::plan::curve(wing ? bw::plan::hindTrail() : bw::plan::foreTrail(), std::min(1.f, sheet.uv[2 * sheet.index[0][3 * f]] + .02f)); const auto& l0 = bw::plan::curve(wing ? bw::plan::hindLead() : bw::plan::foreLead(), std::min(1.f, sheet.uv[2 * sheet.index[0][3 * f]] + .02f));
      const float front = wing ? (x > 4.4f ? float(y - l0.y) : 9.f) : float(y - l0.y), back = wing || x > 4.6f ? float(t0.y - y) : 9.f, end = (wing ? 6.3f : 9.13f) - x;
      body = smooth(-.05f, .8f, front) * smooth(-.05f, .8f, back) * smooth(0.f, 1.5f, end) * smooth(.1f, 1.8f, x); }
    look[f] = Mat{mix(mix(sheetCol, smoke, body * melt), V{.66f, .52f, .34f}, (1 - melt) * std::min(1.f, .7f * base + (lod ? .25f : .55f) * std::min(1.f, rim))), .115f + .035f * std::sin(2.1f * x + 1.7f * y) + .08f * young + .05f * old + .09f * beyond + .08f * melt, WING, .045f, film(x, y, wing, a.seed)};
    if (lod <= 1 && old > 0) for (int side = 0; side < 2; ++side) {                                          // nicks in the outer edge
      const uint32_t c = sheet.index[0][3 * f]; const float u = sheet.uv[2 * c], v = sheet.uv[2 * c + 1];
      const float edge = wing ? (u > .45f ? (1 - v) * 1.5f : 9.f) : std::min(u > .62f ? (1 - v) * 2.4f : 9.f, (1 - u) * 9.f);
      keep[f + size_t(side) * each] = edge >= fray(wing ? x + 20 : x + y * .7f, a.age, a.seed * 4 + side * 2 + wing);
    }
  }
  for (size_t f = 0; f < nv; ++f) {
    const auto& p = tube.rest[tube.index[0][3 * f]]; const float r = float(p.x) / 9.13f, front = std::exp(-float(p.y) * 1.8f);
    look[nm + f] = Mat{mix(mix(dark, pale, smooth(.1f, .8f, r)), dark, .55f * front), .34f, CHITIN, .045f, .12f + .18f * smooth(.1f, .8f, r)};
  }

  // Far away and beating, two triangles a side are enough.
  const std::vector<uint32_t> card{0, 1, 2, 2, 1, 3};
  const bool cards = lod == 3 && N > 1;
  const size_t count = cards ? 2 : each, start = s.tris.size(); s.tris.resize(start + size_t(N) * 2 * count);
#pragma omp parallel for schedule(static) if (each * size_t(N) > 6000)
  for (int job = 0; job < N * 2; ++job) {
    const int pose = job / 2, side = job % 2; const float moment = N > 1 ? 100.f * N + pose : 0;
    const double at = seen >= 1 ? std::floor(a.beats) + (pose + .5) / N : a.beats + ((pose + .5) / N - .5) * seen;   // a whole beat always uses the same moments, so its faint bands cannot crawl
    const bw::State st = N > 1 ? stateOf(a, at) : now;
    Tri* out = s.tris.data() + start + size_t(job) * count;
    if (cards) {
      const bw::Vec2 c[4] = {{.1, .3}, {.1, 1.3}, {8.6, .8}, {6.6, 3.1}}; V p[4]; for (int i = 0; i < 4; ++i) p[i] = a.pt(v3(rig.point(st, bw::Side(side), 0, c[i])));
      Mat m = look[0]; m.color = sheetCol; m.spec += moment;
      for (int f = 0; f < 2; ++f) { const V A = p[card[3 * f]], B = p[card[3 * f + 1]], C = p[card[3 * f + 2]], n = norm(cross(B - A, C - A)); out[f] = {A, B, C, n, n, n, m}; }
      continue;
    }
    bw::Posed m, v; rig.pose(st, bw::Side(side), m, v);
    for (int part = 0; part < 2; ++part) {
      const auto& P = part ? v : m; const auto& I = (part ? tube : sheet).index[side]; std::vector<V> w(P.p.size()), n(P.p.size());
      for (size_t i = 0; i < w.size(); ++i) { w[i] = a.pt(v3(P.p[i])); n[i] = a.vec(v3(P.n[i])); }
      Tri* o = out + (part ? nm : 0);
      for (size_t f = 0, e = part ? nv : nm; f < e; ++f) { const uint32_t x = I[3 * f], y = I[3 * f + 1], z = I[3 * f + 2]; o[f] = {w[x], w[y], w[z], n[x], n[y], n[z], look[(part ? nm : 0) + f]}; o[f].mat.spec += moment; }
    }
  }
  if (lod <= 1 && old > 0 && !cards) {                                                                       // drop the frayed pieces
    size_t w = start; for (size_t i = start; i < s.tris.size(); ++i) { const size_t f = (i - start) % (2 * each); if (keep[f]) s.tris[w++] = s.tris[i]; } s.tris.resize(w);
  }
  if (lod > 1) return;

  // Small hard plates in the hinge, dark and glossy, half sunk in the thorax.
  const Mat plate{{.05f, .021f, .009f}, .30f, CHITIN, .045f, .1f};
  for (int side = 0; side < 2; ++side) { const float m = side ? -1.f : 1.f;
    for (const Ball& b : {Ball{{1.45f, .95f, .47f}, .075f, plate}, Ball{{1.47f, .90f, .36f}, .085f, plate}, Ball{{1.44f, .86f, .24f}, .060f, plate}, Ball{{1.38f, .72f, -.38f}, .065f, plate}, Ball{{1.37f, .68f, -.48f}, .050f, plate}})
      s.ball(a.pt({b.p.x * m, b.p.y, b.p.z}), b.r * a.scale, plate); }
  if (lod || N > 1) return;

  // Close and still: the 21 hooks, and the short hairs that cover the wing and fringe its outer edge.
  const Mat hair{{.30f, .19f, .10f}, .32f, FUR, 0, 0}, hook{{.10f, .045f, .018f}, .3f, FUR, 0, 0};
  auto bristle = [&](int side, int wing, bw::Vec2 p, bw::Vec2 lean, double tall, float r, const Mat& m) {
    auto at = [&](double u, double h) { return a.pt(v3(rig.point(now, bw::Side(side), wing, {p.x + lean.x * u, p.y + lean.y * u}, h))); };
    s.strands.push_back({at(0, 0), at(.25, tall * .55), at(.6, tall * .95), at(1, tall), r * a.scale, r * .25f * a.scale, m}); };
  for (int side = 0; side < 2; ++side) {
    for (int i = 0; i < bw::plan::HOOKS; ++i) { const bw::Vec2 h = bw::Rig::hook(i); bristle(side, 1, h, {.02, -.10}, .055, .0065f, hook); }
    for (size_t f = 0; f < nm; ++f) {
      if (!keep[f + size_t(side) * each]) continue;
      const uint32_t i0 = sheet.index[0][3 * f]; const auto &p = sheet.rest[i0], &q = sheet.rest[sheet.index[0][3 * f + 1]], &r = sheet.rest[sheet.index[0][3 * f + 2]]; const int id = int(f) * 2 + side;
      const float g = hash(id, a.seed + 5), u = hash(id, a.seed + 6), v = hash(id, a.seed + 7) * (1 - u); const bool rim = sheet.uv[2 * i0 + 1] > .96f - 1 / 30.f && sheet.uv[2 * i0] > .5f;
      if (g > (rim ? .8f : .30f)) continue;
      const bw::Vec2 c{p.x + (q.x - p.x) * u + (r.x - p.x) * v, p.y + (q.y - p.y) * u + (r.y - p.y) * v};
      bristle(side, sheet.part[f], c, {.045 + .02 * g, rim ? .05 : .012}, (g < .12f ? -1 : 1) * (rim ? .012 : .030), .0016f, hair);
    }
  }
}
}  // namespace bee
