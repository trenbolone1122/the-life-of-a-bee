#pragma once
// Worker honey bee (Apis mellifera) wing rig. Header only, C++17, no dependencies.
//
// Space   millimetres, body frame: y up (dorsal), head toward +Z, anatomical left +X. Same axes as snow.hpp.
// Time    physical seconds. Slow motion is a smaller time step, never a lower wingbeat frequency.
// Phase   0 = start of downstroke (wing up and back), 0.5 = start of upstroke. Period 1, no seam.
// Tags    MEASURED  based on worker honeybee measurements
//         PROXY     measured on another bee, or a general hovering-insect value
//         ART       chosen here; no measurement claimed
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <utility>
#include <vector>

namespace beewing {

constexpr double PI = 3.14159265358979323846, TAU = 2 * PI, DEG = PI / 180;

struct Vec3 {
  double x = 0, y = 0, z = 0;
  Vec3 operator+(Vec3 b) const { return {x + b.x, y + b.y, z + b.z}; }
  Vec3 operator-(Vec3 b) const { return {x - b.x, y - b.y, z - b.z}; }
  Vec3 operator*(double s) const { return {x * s, y * s, z * s}; }
};
inline double dot(Vec3 a, Vec3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline Vec3 cross(Vec3 a, Vec3 b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
inline double length(Vec3 a) { return std::sqrt(dot(a, a)); }
inline Vec3 unit(Vec3 a) { return a * (1 / std::max(1e-300, length(a))); }
struct Vec2 { double x = 0, y = 0; };
struct Float3 { float x = 0, y = 0, z = 0; };

inline double clamp01(double x) { return x < 0 ? 0 : x > 1 ? 1 : x; }
inline double mix(double a, double b, double t) { return a + (b - a) * t; }
inline double ease(double u) { u = clamp01(u); return u * u * u * (u * (u * 6 - 15) + 10); }        // C2 at both ends
inline double easeIntegral(double u) { u = clamp01(u); return u * u * u * u * (u * (u - 3) + 2.5); }  // from 0 to u

enum class Side { Left = 0, Right = 1 };
enum class Mode { Folded, Open, Hover, Fanning, Takeoff };

// ---- What each mode does -------------------------------------------------------------------------------------------
struct Gait {
  double hz;      // wingbeats per second
  double stroke;  // peak-to-peak stroke angle, degrees
  double mean;    // stroke midpoint, degrees behind (dorsal of) the hinge line
  double tilt;    // stroke plane against the body's long axis, degrees. World stroke plane = tilt - nose-up body pitch
  double pitch;   // size of the measured forewing pitch curve, 1 = hover
  double foldDown, foldUp;  // peak hindwing fold about the hooks, degrees from flat
  double open, flap;        // 0..1
};
constexpr double REAR = 80;   // ART: larger strokes grow forward, so the wings never meet over the back
inline double strokeCentre(double stroke) { return std::min((76.0 - 19.3) / 2, REAR - stroke / 2); }   // MEASURED: 76.0 behind the hinge, 19.3 in front
inline Gait gaitOf(Mode m) {
  constexpr double level = 39.6 - 3.4;   // MEASURED apart, combined here: body 39.6 nose-up, stroke plane -3.4 from horizontal
  const double back = strokeCentre(90.8);
  switch (m) {
    case Mode::Folded:  return {0, 0, back, level, 1, 0, 0, 0, 0};
    case Mode::Open:    return {0, 0, back, level, 1, 0, 0, 1, 0};
    // hz, stroke: MEASURED. Folds: MEASURED range 135-235 deg.
    case Mode::Hover:   return {229.8, 90.8, back, level, 1, 45, 55, 1, 1};
    // hz, stroke, tilt: MEASURED (body level). Pitch and fold carried over from hover: ART.
    case Mode::Fanning: return {173.9, 118.3, strokeCentre(118.3), 54.5, 1, 45, 55, 1, 1};
    // hz, stroke, folds, pitch swing of 136 deg: PROXY Apis cerana. Tilt kept from hover: ART.
    case Mode::Takeoff: return {220, 125, strokeCentre(125), level, 136 / 106., 54, 56, 1, 1};
  }
  return {};
}

// Everything pose() needs for one instant. Plain data: edit one side's copy to steer.
struct State { double t = 0, beats = 0, phase = 0; Gait g = gaitOf(Mode::Folded); double splay = 0, lift = 0; };   // splay, lift: extra degrees on the folded pose, outward and up (one bee against another, a raised abdomen)
inline State stateAt(Mode m, double phase) { State s; s.g = gaitOf(m); s.beats = phase; s.phase = phase - std::floor(phase); return s; }

// ---- Modes over time. Phase is the exact integral of frequency, so any frame can be asked for in any order. ----------
struct Key { double t; Mode mode; double blend; };   // seconds; blend starts at t
class Timeline {
 public:
  explicit Timeline(std::vector<Key> keys, double phase0 = 0) : k_(std::move(keys)) {
    if (k_.empty()) throw std::invalid_argument("beewing::Timeline needs a key");
    k_[0].blend = 0; b_.push_back(phase0);
    for (size_t i = 1; i < k_.size(); ++i) {
      if (!(k_[i].blend >= 0) || k_[i].t < k_[i - 1].t + k_[i - 1].blend) throw std::invalid_argument("beewing::Timeline keys must be in order, with no overlapping blends");
      b_.push_back(b_[i - 1] + beats(i - 1, k_[i].t));
    }
  }
  State at(double t) const {
    size_t i = k_.size() - 1; while (i && t < k_[i].t) --i;
    State s; s.t = t; s.beats = b_[i] + beats(i, t); s.phase = s.beats - std::floor(s.beats);
    const Gait b = gaitOf(k_[i].mode); s.g = b; if (!i || t >= k_[i].t + k_[i].blend) return s;
    const Gait a = gaitOf(k_[i - 1].mode); const double u = (t - k_[i].t) / k_[i].blend, e = ease(u);
    const bool start = !a.flap && b.flap, stop = a.flap && !b.flap;   // at rest the beat's shape comes from the moving side
    const Gait& p = start ? b : a; const Gait& q = stop ? a : b;
    auto m = [&](double Gait::*f) { return mix(p.*f, q.*f, e); };
    s.g = {hz(i, u), m(&Gait::stroke), mix(a.mean, b.mean, e), mix(a.tilt, b.tilt, e), m(&Gait::pitch), m(&Gait::foldDown), m(&Gait::foldUp), 0, 0};
    double uo = u, uf = u;                                            // spread first, then beat; stop beating, then fold
    if (b.open > a.open && b.flap > 0) { uo = u / .45; uf = (u - .45) / .55; }
    if (b.open < a.open && a.flap > 0) { uf = u / .55; uo = (u - .55) / .45; }
    s.g.open = mix(a.open, b.open, ease(uo)); s.g.flap = mix(a.flap, b.flap, ease(uf));
    return s;
  }
  const std::vector<Key>& keys() const { return k_; }

 private:
  static constexpr double IDLE = .9;   // ART: beating starts and ends at 90% of full frequency
  std::pair<double, double> ends(size_t i) const {
    double a = i ? gaitOf(k_[i - 1].mode).hz : 0, b = gaitOf(k_[i].mode).hz;
    if (!i) a = b; else if (!a) a = b * IDLE; else if (!b) b = a * IDLE;
    return {a, b};
  }
  double hz(size_t i, double u) const { auto [a, b] = ends(i); return mix(a, b, ease(u)); }
  double beats(size_t i, double t) const {
    const double d = t - k_[i].t, T = k_[i].blend, full = gaitOf(k_[i].mode).hz; if (T <= 0) return full * d;
    auto [a, b] = ends(i); const double u = std::min(1., d / T);
    return T * (a * u + (b - a) * easeIntegral(u)) + full * std::max(0., d - T);
  }
  std::vector<Key> k_; std::vector<double> b_;
};

// ---- One wingbeat ----------------------------------------------------------------------------------------------------
namespace wave {
// MEASURED: one hovering forager, three beats, both wings. Degrees.
template <size_t N> double fourier(const std::array<double, N>& c, double p) { double s = c[0]; for (size_t k = 1; 2 * k < N; ++k) s += c[2 * k - 1] * std::cos(TAU * double(k) * p) + c[2 * k] * std::sin(TAU * double(k) * p); return s; }
inline double strokeRaw(double p) { return fourier<7>({24.31, 46.32, -4.16, 2.78, -.06, -.02, .22}, p); }
inline double stroke(double p) {                                        // -1 front .. +1 rear
  static const std::pair<double, double> r = [] { double a = 1e9, b = -1e9; for (int i = 0; i < 4096; ++i) { const double v = strokeRaw(i / 4096.); a = std::min(a, v); b = std::max(b, v); } return std::make_pair((a + b) / 2, (b - a) / 2); }();
  return (strokeRaw(p) - r.first) / r.second;
}
inline double deviation(double p) { return fourier<9>({-2.22, -1.94, 4.83, 4.19, -2.16, .56, -.08, .32, -.02}, p); }                      // out of the stroke plane, + up
inline double pitch(double p) { return fourier<11>({-3.70, 14.21, 55.27, -9.08, 3.15, 3.88, 5.84, -.80, -.31, .26, -.55}, p); }          // 0 = leading edge straight up, + = tipped forward
inline double flip(double p, double k = 2.7) { return std::tanh(k * std::sin(TAU * p)) / std::tanh(k); }   // smooth +1 down, -1 up
inline double foldRaw(double p) {                                       // early peak, lower plateau: shape PROXY
  const double s = flip(p - .015, 3), over = std::exp(6 * (std::cos(2 * TAU * (p - .11)) - 1));
  return s * mix(mix(37. / 56, 21. / 54, .5 * (1 + s)), 1, over);
}
inline double fold(double p, double down, double up) {                 // degrees, + = hindwing drops ventrally
  static const std::pair<double, double> k = [] { double a = 0, b = 0; for (int i = 0; i < 4096; ++i) { const double v = foldRaw(i / 4096.); a = std::max(a, v); b = std::max(b, -v); } return std::make_pair(a, b); }();
  const double v = foldRaw(p), d = down / k.first, u = up / k.second, q = (d - u) / (k.first + k.second); return v * (d - q * k.first + q * v);   // one smooth curve through both peaks
}
}  // namespace wave

// ---- Planform, flat and hooked together. x = span from hinge, y = toward the trailing edge. --------------------------
// Overall sizes MEASURED (forewing 9.13 x 3.00, hindwing 6.38 x 1.80 mm). Outline and vein points are drawn by eye: ART.
namespace plan {
using Line = std::vector<Vec2>;
constexpr double FORE = 9.13, HIND = 6.38;
constexpr int HOOKS = 21;                                   // MEASURED
constexpr Vec2 HOOK0{3.25, 2.25}, HOOK1{4.5, 2.5};           // 1.27 mm of hooks. PROXY: 1.23 mm in A. cerana
constexpr Vec2 ROOT{0, .55}, HINDROOT{.30, 1.30};
inline const Line& foreLead() { static const Line l{{0, .45}, {1, .28}, {2, .14}, {3.25, .04}, {4.5, 0}, {5.75, .04}, {6.9, .2}, {7.9, .5}, {8.6, .9}, {9.02, 1.25}}; return l; }
// ART: slow buckling of the membrane, -1..1, veins ride on it. Flat along the hooks, where the wings join.
inline double relief(double x, double y, int wing) {
  const double hx = HOOK1.x - HOOK0.x, hy = HOOK1.y - HOOK0.y, u = clamp01(((x - HOOK0.x) * hx + (y - HOOK0.y) * hy) / (hx * hx + hy * hy)), d = std::hypot(x - HOOK0.x - u * hx, y - HOOK0.y - u * hy), k = clamp01(d / .6);
  const double w = wing * 1.7; return k * k * (3 - 2 * k) * (.45 * std::sin(5.1 * x + 3.7 * y + w) * std::cos(4.3 * y - 1.9 * x) + .33 * std::sin(8.7 * x - 6.1 * y + 1.3 + w) + .22 * std::cos(11.9 * y + 3.1 * x - w));
}
inline const Line& foreTrail() { static const Line l{{.10, .95}, {1, 1.52}, {2, 2}, HOOK0, HOOK1, {5.75, 2.75}, {6.9, 2.97}, {7.9, 2.86}, {8.6, 2.4}, {8.98, 1.85}}; return l; }
inline const Line& foreTip() { static const Line l{{9.02, 1.25}, {9.13, 1.55}, {8.98, 1.85}}; return l; }
inline const Line& hindLead() { static const Line l{{.30, 1.15}, {1, 1.60}, {2, 2}, HOOK0, HOOK1, {5.75, 2.75}, {6.22, 2.98}}; return l; }
inline const Line& hindTrail() { static const Line l{{.28, 1.50}, {.8, 2.25}, {1.7, 3.05}, {2.9, 3.62}, {4.1, 3.95}, {5.2, 3.95}, {5.95, 3.62}}; return l; }
inline const Line& hindTip() { static const Line l{{6.22, 2.98}, {6.28, 3.32}, {5.95, 3.62}}; return l; }
struct Vein { int wing; double r0, r1; Line pts; };          // radii in mm, base to tip: ART
constexpr double CUBITAL = 2.3;                              // long : short part of the third submarginal cell's lower edge; worker means run about 2.0-2.8
inline const std::vector<Vein>& veins() {
  static const std::vector<Vein> v = [] {
    const Vec2 a{5.85, 1.25}, b{6.75, 1.42}; const double s = 1 / (1 + CUBITAL); const Vec2 m{a.x + (b.x - a.x) * s, a.y + (b.y - a.y) * s};
    return std::vector<Vein>{
      {0, .060, .030, {{.08, .52}, {1, .34}, {2, .20}, {3.25, .10}, {4.5, .06}, {5.75, .10}, {6.9, .26}, {7.85, .54}}},   // costal margin
      {0, .052, .034, {{.12, .62}, {1.1, .52}, {2.2, .38}, {3.45, .27}, {4.4, .19}, {5.05, .13}}},                       // subcosta + radius
      {0, .038, .026, {{5.05, .13}, {5.25, .55}, {6.2, .68}, {7.2, .68}, {7.85, .54}}},                                  // marginal cell
      {0, .050, .034, {{.14, .74}, {1.2, .94}, {2.55, 1.04}, {3.45, 1.42}, {4.85, 1.85}, {5.9, 2.10}}},                  // media + cubitus
      {0, .034, .028, {{2.55, 1.04}, {3.05, .66}, {3.45, .27}}},                                                       // basal vein
      {0, .034, .024, {{3.25, .48}, {4.0, .80}, {4.95, 1.02}, a, m, b}},                                               // lower edge of the submarginal cells
      {0, .028, .024, {{5.25, .55}, {5.05, .78}, {4.95, 1.02}}},                                                       // three cross veins
      {0, .028, .024, {{5.60, .61}, {5.66, .92}, a}},
      {0, .028, .024, {{7.0, .69}, {7.0, 1.08}, b}},
      {0, .030, .026, {{5.30, 1.10}, {5.18, 1.50}, {4.85, 1.85}}},                                                     // first recurrent vein
      {0, .030, .024, {m, {6.18, 1.72}, {5.9, 2.10}}},                                                                 // second recurrent vein
      {0, .042, .028, {{.16, .88}, {1.0, 1.38}, {2.1, 1.88}, {3.25, 2.13}, {4.4, 2.36}}},                               // anal vein, along the rolled edge
      {0, .030, .028, {{2.55, 1.04}, {2.52, 1.50}, {2.45, 1.97}}},
      {1, .044, .026, {{.36, 1.24}, {1.0, 1.66}, {2, 2.05}, {3.25, 2.30}, {4.45, 2.54}}},                               // hindwing costa, carries the hooks
      {1, .038, .018, {{.36, 1.30}, {1.5, 2.02}, {3.0, 2.52}, {4.2, 2.86}, {5.5, 3.20}}},
      {1, .036, .018, {{.36, 1.36}, {1.4, 2.24}, {2.6, 2.86}, {4.0, 3.32}}},
      {1, .026, .024, {{3.0, 2.52}, {2.84, 2.72}, {2.6, 2.86}}},
      {1, .030, .016, {{.35, 1.42}, {1.0, 2.20}, {1.9, 2.92}}}};
  }();
  return v;
}
inline Vec2 curve(const Line& l, double u) {                 // uniform Catmull-Rom, u in 0..1. Exactly straight through the hooks.
  const int n = int(l.size()) - 1; const double s = clamp01(u) * n; const int i = std::min(n - 1, int(s)); const double t = s - i;
  auto at = [&](int k) { return k < 0 ? Vec2{2 * l[0].x - l[1].x, 2 * l[0].y - l[1].y} : k > n ? Vec2{2 * l[n].x - l[n - 1].x, 2 * l[n].y - l[n - 1].y} : l[k]; };
  const Vec2 a = at(i - 1), b = at(i), c = at(i + 1), d = at(i + 2);
  auto f = [&](double p, double q, double r, double w) { return q + .5 * t * (r - p + t * (2 * p - 5 * q + 4 * r - w + t * (3 * (q - r) + w - p))); };
  return {f(a.x, b.x, c.x, d.x), f(a.y, b.y, c.y, d.y)};
}
}  // namespace plan

// ---- Meshes ------------------------------------------------------------------------------------------------------------
struct Rest { double x, y, h; int wing; };                   // flat position, height above the membrane, 0 fore / 1 hind
struct Topology {                                            // fixed for the whole film; share one copy between frames
  std::vector<Rest> rest;
  std::array<std::vector<uint32_t>, 2> index;                // per side: the right wing is mirrored, so its winding is reversed
  std::vector<float> uv;                                     // membrane: span, chord. veins: along, around
  std::vector<uint8_t> part;                                 // per face, 0 fore / 1 hind
  const std::vector<uint32_t>& indices(Side s) const { return index[int(s)]; }
};
struct Posed { std::vector<Float3> p, n; };
struct Detail { int span = 14, hook = 20, chord = 14, around = 6; double veinStep = .18, relief = 0, thick = 1; };   // span: cells inboard, and again outboard, of the hooks. around: 2 = flat ribbons, 0 = no veins. relief: height in mm of the membrane's gentle buckling, .01 catches the light. thick: scales every vein's radius
struct Fit {                                                 // where the left wings meet the body, and how they lie when folded. ART: from the body model
  Vec3 hinge{1.39, .90, .42}, hindRoot{1.32, .68, -.42};
  double sag = 1.35, wrap = .22;                              // folded: how far the tip bends down along the abdomen, and the chord arches over it. mm
  double splay = 15, droop = -5, roll = 27, tuck = 8;        // folded: outward from straight back, down toward the tip, leading edge lower than trailing, hindwing turned under the forewing. Degrees
};

class Rig {
 public:
  explicit Rig(Detail d = {}, Fit f = {}) : fit_(f) {
    sheet(0, plan::foreLead(), plan::foreTrail(), plan::foreTip(), d); sheet(1, plan::hindLead(), plan::hindTrail(), plan::hindTip(), d);
    if (d.around > 1) for (auto& v : plan::veins()) tube(v, d);
    for (Topology* t : {&membrane_, &veins_}) { t->index[1] = t->index[0]; for (size_t i = 0; i < t->index[1].size(); i += 3) std::swap(t->index[1][i + 1], t->index[1][i + 2]); }
  }
  const Topology& membrane() const { return membrane_; }
  const Topology& veins() const { return veins_; }
  void pose(const State& s, Side side, Posed& membrane, Posed& veins) const { const Frame f = frame(s); fill(f, side, membrane_, membrane); fill(f, side, veins_, veins); }

  // Any material point of either wing, for hooks, wing hairs, pollen, contact tests.
  Vec3 point(const State& s, Side side, int wing, Vec2 p, double h = 0) const { return mirror(place(frame(s), {p.x, p.y, h, wing}), side); }
  Vec3 tip(const State& s, Side side) const { return point(s, side, 0, {plan::FORE, plan::ROOT.y}); }
  Vec3 hinge(Side side) const { return mirror(fit_.hinge, side); }
  static Vec2 hook(int i) { const double u = double(i) / (plan::HOOKS - 1); return {mix(plan::HOOK0.x, plan::HOOK1.x, u), mix(plan::HOOK0.y, plan::HOOK1.y, u)}; }
  // Stroke plane axes for the left wing, body frame: outward, toward the back of the stroke, plane normal.
  static std::array<Vec3, 3> strokePlane(double tilt) { const double c = std::cos(tilt * DEG), s = std::sin(tilt * DEG); return {Vec3{1, 0, 0}, Vec3{0, s, -c}, Vec3{0, c, s}}; }

 private:
  struct Frame { Vec3 S, M, N, root; double phase, flap, pitch, fold, couple, swing, sag = 0, wrap = 0; Vec3 slack; };
  struct Quat { double w, x, y, z; };
  static Vec3 mirror(Vec3 p, Side s) { if (s == Side::Right) p.x = -p.x; return p; }
  static Quat quat(Vec3 X, Vec3 Y, Vec3 Z) {
    const double t = X.x + Y.y + Z.z; double s;
    if (t > 0) { s = 2 * std::sqrt(t + 1); return {s / 4, (Y.z - Z.y) / s, (Z.x - X.z) / s, (X.y - Y.x) / s}; }
    if (X.x > Y.y && X.x > Z.z) { s = 2 * std::sqrt(1 + X.x - Y.y - Z.z); return {(Y.z - Z.y) / s, s / 4, (Y.x + X.y) / s, (Z.x + X.z) / s}; }
    if (Y.y > Z.z) { s = 2 * std::sqrt(1 + Y.y - X.x - Z.z); return {(Z.x - X.z) / s, (Y.x + X.y) / s, s / 4, (Z.y + Y.z) / s}; }
    s = 2 * std::sqrt(1 + Z.z - X.x - Y.y); return {(X.y - Y.x) / s, (Z.x + X.z) / s, (Z.y + Y.z) / s, s / 4};
  }
  static Quat slerp(Quat a, Quat b, double t) {
    double d = a.w * b.w + a.x * b.x + a.y * b.y + a.z * b.z; if (d < 0) { b = {-b.w, -b.x, -b.y, -b.z}; d = -d; }
    const double o = std::acos(std::min(1., d)), k = std::sin(o), p = k < 1e-9 ? 1 - t : std::sin((1 - t) * o) / k, q = k < 1e-9 ? t : std::sin(t * o) / k;
    return {a.w * p + b.w * q, a.x * p + b.x * q, a.y * p + b.y * q, a.z * p + b.z * q};
  }
  Frame frame(const State& st) const { Frame f = axes(st); f.slack = {}; f.slack = fit_.hindRoot - place(f, {plan::HINDROOT.x, plan::HINDROOT.y, 0, 1}); return f; }
  Frame axes(const State& st) const {
    const Gait& g = st.g; const double p = st.phase; Frame f; f.root = fit_.hinge; f.phase = p; f.flap = g.flap; f.pitch = g.pitch;
    f.swing = ease(g.open / .8); f.couple = ease((g.open - .4) / .4);      // ART: swing out, then the hooks catch
    f.fold = wave::fold(p, g.foldDown, g.foldUp) * g.flap * f.couple * DEG;
    const auto [X, B, U] = strokePlane(g.tilt);
    const double phi = (g.mean + .5 * g.stroke * g.flap * wave::stroke(p)) * DEG, th = g.flap * wave::deviation(p) * DEG;
    const Vec3 flat = X * std::cos(phi) + B * std::sin(phi), M = B * std::cos(phi) - X * std::sin(phi);
    const Vec3 S = flat * std::cos(th) + U * std::sin(th), N = U * std::cos(th) - flat * std::sin(th);
    f.sag = fit_.sag * (1 - f.swing); f.wrap = fit_.wrap * (1 - f.swing);
    if (f.swing >= 1) { f.S = S; f.M = M; f.N = N; return f; }
    const double splay = (fit_.splay + st.splay) * DEG, droop = (fit_.droop - st.lift) * DEG, roll = fit_.roll * DEG;
    const Vec3 fs{std::sin(splay) * std::cos(droop), -std::sin(droop), -std::cos(splay) * std::cos(droop)}; Vec3 fn{std::sin(roll), std::cos(roll), 0};
    fn = unit(fn - fs * dot(fn, fs)); const Vec3 fm = cross(fn, fs);
    const Quat q = slerp(quat(fs, fm, fn), quat(S, M, N), f.swing); const double w = q.w, x = q.x, y = q.y, z = q.z;
    f.S = {1 - 2 * (y * y + z * z), 2 * (x * y + w * z), 2 * (x * z - w * y)}; f.M = {2 * (x * y - w * z), 1 - 2 * (x * x + z * z), 2 * (y * z + w * x)};
    f.N = cross(f.S, f.M); return f;
  }
  struct Station { Vec3 o, C, N; double camber; };                         // chord line at one span position
  static Station station(const Frame& f, double x) {
    const double r = x / plan::FORE, lag = f.phase - .015 * r;             // ART: the flip reaches the tip 1.5% of a beat late
    const double twist = 1 - .2 * (.7 - r);                                // PROXY: base 10-20 deg steeper than the tip; 10 here
    const double beat = wave::pitch(lag) * f.pitch * twist, rest = mix(90, 75, f.swing);
    const double a = mix(rest, beat, f.flap) * DEG, c = std::cos(a), s = std::sin(a);
    const double bend = f.flap * 1.5 * DEG * plan::FORE * r * r * std::sin(TAU * f.phase);   // ART: tip trails by at most 1.5 deg, zero at reversal
    const double k = clamp01((r - .3) / .7);
    return {f.root + f.S * x + f.M * bend - f.N * (f.sag * k * k), f.M * s - f.N * c, f.N * s + f.M * c, (f.flap * .08 * wave::flip(lag) + f.wrap) * r * (2 - r)};   // ART: 0.08 mm forewing camber
  }
  static Vec3 fore(const Frame& f, double x, double y, double h) {
    const Station s = station(f, x); const double e = (y - 1.4) / 1.4; return s.o + s.C * (y - plan::ROOT.y) + s.N * (h + s.camber * (1 - e * e));
  }
  Vec3 place(const Frame& f, Rest v) const {
    if (!v.wing) return fore(f, v.x, v.y, v.h);
    const double free = 1 - f.couple, r = fit_.tuck * DEG * free, c = std::cos(r), s = std::sin(r), dx = v.x - plan::HINDROOT.x, dy = v.y - plan::HINDROOT.y;
    const double x = plan::HINDROOT.x + dx * c + dy * s, y = plan::HINDROOT.y - dx * s + dy * c, h = v.h - free * (.12 - .15 * ease((v.y - 1.5) / .8) * ease((2.8 - v.x) / 1.6));   // unhooked: slides under the forewing, rear lobe curled up clear of the thorax
    const double hx = plan::HOOK1.x - plan::HOOK0.x, hy = plan::HOOK1.y - plan::HOOK0.y, L = std::sqrt(hx * hx + hy * hy), ex = hx / L, ey = hy / L;
    const double a = (x - plan::HOOK0.x) * ex + (y - plan::HOOK0.y) * ey, b = (y - plan::HOOK0.y) * ex - (x - plan::HOOK0.x) * ey;   // along and across the hook line
    const double lx = plan::HOOK0.x + a * ex, ly = plan::HOOK0.y + a * ey; const Station st = station(f, lx);
    const double in = std::min(0., a) / 3.2, fold = f.fold * std::max(0., 1 - in * in) + std::atan(2 * st.camber * (ly - 1.4) / (1.4 * 1.4));   // eases out toward the hindwing's own root; measured from the curved forewing at the hooks
    const Vec3 D = st.C * ex - f.S * ey, o = fore(f, lx, ly, 0); const double cf = std::cos(fold), sf = std::sin(fold);
    const double u = clamp01((v.x - plan::HINDROOT.x) / (plan::HOOK0.x - plan::HINDROOT.x)), soft = mix(u < .6 ? 1 - 1.25 * u : (1 - u) * (1 - u) / .64, 1, free);   // ART: the soft base takes up the gap to the hindwing's own hinge, none is left at the hooks. Unhooked, the whole hindwing rides on its own hinge
    return o + (D * cf - st.N * sf) * b + (st.N * cf + D * sf) * h + f.slack * soft;
  }
  void sheet(int wing, const plan::Line& lead, const plan::Line& trail, const plan::Line& tip, const Detail& d) {
    const int n = int(lead.size()) - 1; std::vector<double> us;           // rows land on both ends of the hook line, equal counts on both wings
    auto run = [&](double a, double b, int k) { for (int i = 0; i < k; ++i) us.push_back(mix(a, b, double(i) / k)); };
    run(0, 3. / n, d.span); run(3. / n, 4. / n, d.hook); run(4. / n, 1, d.span); us.push_back(1);
    const uint32_t base = uint32_t(membrane_.rest.size()), w = uint32_t(d.chord + 1);
    const Vec2 a0 = lead.front(), b0 = trail.front(), a1 = lead.back(), b1 = trail.back();
    for (double u : us) { const Vec2 a = plan::curve(lead, u), b = plan::curve(trail, u);
      for (int j = 0; j <= d.chord; ++j) { const double v = double(j) / d.chord; const Vec2 e = plan::curve(tip, v);   // Coons patch
        auto c = [&](double A, double B, double E, double A0, double B0, double A1, double B1) { return mix(A, B, v) + (1 - u) * mix(A0, B0, v) + u * E - (1 - u) * mix(A0, B0, v) - u * mix(A1, B1, v); };
        membrane_.rest.push_back({c(a.x, b.x, e.x, a0.x, b0.x, a1.x, b1.x), c(a.y, b.y, e.y, a0.y, b0.y, a1.y, b1.y), 0, wing}); { Rest& r = membrane_.rest.back(); r.h = d.relief * plan::relief(r.x, r.y, wing); }
        membrane_.uv.push_back(float(u)); membrane_.uv.push_back(float(v)); } }
    for (uint32_t i = 0; i + 1 < us.size(); ++i) for (uint32_t j = 0; j + 1 < w; ++j) {
      const uint32_t p = base + i * w + j, q = p + w; auto fat = [&](uint32_t A, uint32_t B, uint32_t C) { const Rest &a = membrane_.rest[A], &b = membrane_.rest[B], &c = membrane_.rest[C]; return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x); };
      const bool cut = std::min(fat(p, q, p + 1), fat(p + 1, q, q + 1)) >= std::min(fat(p, q, q + 1), fat(p, q + 1, p + 1));   // the diagonal that leaves no sliver in the tip's corners
      for (uint32_t k : cut ? std::array<uint32_t, 6>{p, q, p + 1, p + 1, q, q + 1} : std::array<uint32_t, 6>{p, q, q + 1, p, q + 1, p + 1})
        membrane_.index[0].push_back(k);
      membrane_.part.push_back(uint8_t(wing)); membrane_.part.push_back(uint8_t(wing)); }
  }
  void tube(const plan::Vein& v, const Detail& d) {
    double len = 0; for (size_t i = 1; i < v.pts.size(); ++i) len += std::hypot(v.pts[i].x - v.pts[i - 1].x, v.pts[i].y - v.pts[i - 1].y);
    const int n = std::max(d.around > 2 ? 3 : 1, int(std::ceil(len / d.veinStep))), m = d.around; const uint32_t base = uint32_t(veins_.rest.size());
    auto put = [&](double x, double y, double h, double u, double w) { veins_.rest.push_back({x, y, h + d.relief * plan::relief(x, y, v.wing), v.wing}); veins_.uv.push_back(float(u)); veins_.uv.push_back(float(w)); };
    auto face = [&](uint32_t a, uint32_t b, uint32_t c) { for (uint32_t k : {a, b, c}) veins_.index[0].push_back(base + k); veins_.part.push_back(uint8_t(v.wing)); };
    for (int i = 0; i <= n; ++i) { const double u = double(i) / n, r = d.thick * mix(v.r0, v.r1, u); const Vec2 c = plan::curve(v.pts, u), a = plan::curve(v.pts, u - .5 / n), b = plan::curve(v.pts, u + .5 / n);
      const double tx = b.x - a.x, ty = b.y - a.y, tl = std::hypot(tx, ty), px = -ty / tl, py = tx / tl;
      for (int j = 0; j < m; ++j) { const double q = TAU * j / m; put(c.x + px * r * std::cos(q), c.y + py * r * std::cos(q), r * std::sin(q) - .45 * r, u, double(j) / m); } }   // MEASURED: veins stand proud on the ventral side
    if (m == 2) { for (int i = 0; i < n; ++i) { const uint32_t p = uint32_t(2 * i); face(p, p + 1, p + 2); face(p + 1, p + 3, p + 2); } return; }   // flat ribbon
    const uint32_t A = uint32_t((n + 1) * m), B = A + 1; const Vec2 a = plan::curve(v.pts, 0), b = plan::curve(v.pts, 1); put(a.x, a.y, -.45 * d.thick * v.r0, 0, 0); put(b.x, b.y, -.45 * d.thick * v.r1, 1, 0);
    for (int i = 0; i < n; ++i) for (int j = 0; j < m; ++j) { const uint32_t p = uint32_t(i * m + j), q = uint32_t(i * m + (j + 1) % m), r = p + uint32_t(m), s = q + uint32_t(m); face(p, r, q); face(q, r, s); }
    for (int j = 0; j < m; ++j) { const uint32_t p = uint32_t(j), q = uint32_t((j + 1) % m), e = uint32_t(n * m); face(A, p, q); face(B, e + q, e + p); }
  }
  void fill(const Frame& f, Side side, const Topology& t, Posed& out) const {
    const size_t n = t.rest.size(); std::vector<Vec3> p(n), nn(n); for (size_t i = 0; i < n; ++i) p[i] = place(f, t.rest[i]);
    const auto& ix = t.index[0]; for (size_t i = 0; i < ix.size(); i += 3) { const Vec3 c = cross(p[ix[i + 1]] - p[ix[i]], p[ix[i + 2]] - p[ix[i]]); for (int k = 0; k < 3; ++k) nn[ix[i + k]] = nn[ix[i + k]] + c; }
    out.p.resize(n); out.n.resize(n);
    for (size_t i = 0; i < n; ++i) { const Vec3 a = mirror(p[i], side), b = mirror(unit(nn[i]), side); out.p[i] = {float(a.x), float(a.y), float(a.z)}; out.n[i] = {float(b.x), float(b.y), float(b.z)}; }
  }
  Fit fit_; Topology membrane_, veins_;
};

// ---- Shutter -------------------------------------------------------------------------------------------------------------
// Centred on `time`, step = physical seconds between frames, shutter = open fraction.
inline std::vector<double> shutterTimes(double time, double step, double shutter, int n) { std::vector<double> t; for (int b = 0; b < n; ++b) t.push_back(time + ((b + .5) / n - .5) * shutter * step); return t; }
// Largest gap between sampled wing phases, in beats. Few distinct phases show as separate ghost wings.
inline double phaseGap(double hz, double exposure, int n) {
  std::vector<double> p; for (int b = 0; b < n; ++b) { const double x = (b + .5) / n * hz * exposure; p.push_back(x - std::floor(x)); }
  std::sort(p.begin(), p.end()); double g = p.front() + 1 - p.back(); for (size_t i = 1; i < p.size(); ++i) g = std::max(g, p[i] - p[i - 1]); return g;
}
// Fewest samples that spread the blur evenly. Under one beat: enough to keep `phases` per beat. Over one: avoids counts that revisit the same few phases.
inline int blurSamples(double hz, double exposure, int phases = 24, int most = 256) {
  const double beats = hz * exposure; if (beats < 1) return std::clamp(int(std::ceil(beats * phases)), 1, most);
  for (int n = phases; n <= most; ++n) if (phaseGap(hz, exposure, n) <= 1.5 / phases) return n;
  return most;
}
// Shutter fraction nearest `wanted` that holds a whole number of beats, so the blur fan does not flicker between frames.
inline double beatLockedShutter(double hz, double step, double wanted) { const double per = hz * step, n = std::round(per * wanted); if (n < 1) return wanted; const double s = n / per; return s <= 1 ? s : std::max(1., n - 1) / per <= 1 ? std::max(1., n - 1) / per : wanted; }

}  // namespace beewing
