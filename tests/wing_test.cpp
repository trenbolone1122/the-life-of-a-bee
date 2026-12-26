// CPU checks for bee_wing.hpp. Prints what was measured on the posed mesh, not what was asked for. Exit code 1 on any failure.
#include "bee_wing.hpp"
#include <cstdio>
#include <cstring>
#include <limits>
#include <random>
using namespace beewing;

static int bad = 0;
template <class... A> static void check(bool ok, const char* f, A... a) { std::printf(ok ? "  ok    " : "  FAIL  "); if constexpr (sizeof...(a)) std::printf(f, a...); else std::fputs(f, stdout); std::puts(""); bad += !ok; }
static bool in(double x, double a, double b) { return x >= a && x <= b; }
static Vec3 up(Float3 a) { return {a.x, a.y, a.z}; }
static const Mode MOVING[] = {Mode::Hover, Mode::Fanning, Mode::Takeoff};
static const char* name(Mode m) { static const char* n[] = {"folded", "open", "hover", "fanning", "takeoff"}; return n[int(m)]; }

// Angle of the tip inside the stroke plane, degrees behind the hinge line.
static double strokeAngle(const Rig& r, const State& s) { auto a = Rig::strokePlane(s.g.tilt); Vec3 d = r.tip(s, Side::Left) - r.hinge(Side::Left); return std::atan2(dot(d, a[1]), dot(d, a[0])) / DEG; }
// Fore/hind angle read from three points: ahead of the hooks, on them, behind them. 180 = flat, below 180 = hindwing dropped ventrally.
static double hingeAngle(const Rig& r, const State& s) {
  const Vec2 h = Rig::hook(10), e{plan::HOOK1.x - plan::HOOK0.x, plan::HOOK1.y - plan::HOOK0.y}; const double L = std::hypot(e.x, e.y), nx = -e.y / L * .02, ny = e.x / L * .02;
  const Vec3 o = r.point(s, Side::Left, 0, h), a = r.point(s, Side::Left, 0, {h.x - nx, h.y - ny}) - o, b = r.point(s, Side::Left, 1, {h.x + nx, h.y + ny}) - o, n = r.point(s, Side::Left, 0, h, 1) - o;
  const double ang = std::acos(std::max(-1., std::min(1., dot(unit(a), unit(b))))) / DEG; return dot(b, n) < 0 ? ang : 360 - ang;
}

static void planform(const Rig& r) {
  std::puts("planform");
  double x0 = 9, x1 = 0, y0 = 9, y1 = 0, far = 0, h0 = 99, h1 = -99, area[2] = {0, 0}; const auto& m = r.membrane(); const double c = std::cos(20 * DEG), s = std::sin(20 * DEG);
  for (auto& v : m.rest) if (!v.wing) { x0 = std::min(x0, v.x); x1 = std::max(x1, v.x); y0 = std::min(y0, v.y); y1 = std::max(y1, v.y); }
    else { far = std::max(far, std::hypot(v.x - .30, v.y - 1.15)); const double w = v.y * c - v.x * s; h0 = std::min(h0, w); h1 = std::max(h1, w); }
  for (size_t f = 0; f < m.part.size(); ++f) { auto &a = m.rest[m.index[0][3 * f]], &b = m.rest[m.index[0][3 * f + 1]], &d = m.rest[m.index[0][3 * f + 2]]; area[m.part[f]] += .5 * std::fabs((b.x - a.x) * (d.y - a.y) - (b.y - a.y) * (d.x - a.x)); }
  check(in(x1, 9.13 - .18, 9.13 + .18), "forewing length %.2f mm (measured mean 9.13 +- 0.18)", x1);
  check(in(y1 - y0, 3 - .08, 3 + .08), "forewing width %.2f mm (3.00 +- 0.08)", y1 - y0);
  check(in(far, 6.38 - .14, 6.38 + .14), "hindwing length %.2f mm (6.38 +- 0.14)", far);
  check(in(h1 - h0, 1.8 - .1, 1.8 + .1), "hindwing width %.2f mm (1.80 +- 0.05, drawn to 0.1)", h1 - h0);
  std::printf("  info  areas %.1f and %.1f mm2\n", area[0], area[1]);
  int out = 0; for (auto& v : plan::veins()) for (int i = 0; i <= 50; ++i) { const Vec2 q = plan::curve(v.pts, i / 50.); bool hit = false;
      for (size_t f = 0; f < m.part.size() && !hit; ++f) if (m.part[f] == v.wing) { double lo = 1, hi = -1; for (int k = 0; k < 3; ++k) { auto &a = m.rest[m.index[0][3 * f + k]], &b = m.rest[m.index[0][3 * f + (k + 1) % 3]]; double e = (b.x - a.x) * (q.y - a.y) - (b.y - a.y) * (q.x - a.x); lo = std::min(lo, e); hi = std::max(hi, e); } hit = lo >= -1e-9 || hi <= 1e-9; }
      out += !hit; }
  check(!out, "%zu veins stay on their membrane (%d stray samples)", plan::veins().size(), out);
  std::printf("  info  membrane %zu vertices %zu faces, veins %zu vertices %zu faces, per side\n", m.rest.size(), m.part.size(), r.veins().rest.size(), r.veins().part.size());
}

static void kinematics(const Rig& r) {
  std::puts("wingbeat, read back from the posed tip");
  for (Mode m : MOVING) {
    const Gait g = gaitOf(m); const Timeline tl({{0, m, 0}}); const int N = 200000; double lo = 999, hi = -999, path = 0, prev = 0; int down = 0; Vec3 q{};
    for (int i = 0; i <= N; ++i) { const State s = tl.at(double(i) / N + .001); const double a = strokeAngle(r, s) - g.mean; const Vec3 p = r.tip(s, Side::Left); if (i) { down += prev > 0 && a <= 0; path += length(p - q); } prev = a; q = p; lo = std::min(lo, a); hi = std::max(hi, a); }
    check(std::fabs(down - g.hz) <= 1.5, "%-7s %d beats counted in one second (asked %.1f)", name(m), down, g.hz);
    check(std::fabs(hi - lo - g.stroke) < 1.5, "%-7s stroke %.1f deg: %.1f behind the hinge, %.1f in front (asked %.1f)", name(m), hi - lo, hi + g.mean, -(lo + g.mean), g.stroke);
    const double u = path / 1000, ideal = 2 * g.stroke * DEG * g.hz * plan::FORE / 1000; check(in(u / ideal, .97, 1.08), "%-7s mean tip speed %.2f m/s (2 x stroke x hz x length = %.2f)", name(m), u, ideal);
    double a = 999, b = 0; for (int i = 0; i < 2000; ++i) { const double h = hingeAngle(r, stateAt(m, i / 2000.)); a = std::min(a, h); b = std::max(b, h); }
    check(std::fabs(a - (180 - g.foldDown)) < 1.5 && std::fabs(b - (180 + g.foldUp)) < 1.5, "%-7s fore/hind angle %.1f to %.1f deg (asked %.0f to %.0f)", name(m), a, b, 180 - g.foldDown, 180 + g.foldUp);
  }
  check(in(gaitOf(Mode::Hover).hz, 229.8 - 11, 229.8 + 11) && in(gaitOf(Mode::Fanning).hz, 173.9 - 20.4, 173.9 + 20.4) && in(gaitOf(Mode::Takeoff).hz, 180, 260), "frequencies inside the published spreads");
}

static void seam(const Rig& r) {
  std::puts("phase seam");
  for (Mode m : MOVING) {
    const int N = 4000; const double h = 1. / N; auto P = [&](double p, int w, Vec2 q) { return r.point(stateAt(m, p), Side::Left, w, q); };
    double most[2] = {0, 0}, at[2] = {0, 0}, exact = 0; const std::pair<int, Vec2> probe[] = {{0, {9.13, 1.55}}, {0, {6.9, 2.97}}, {1, {4.1, 3.95}}, {1, {6.28, 3.32}}};
    for (auto& [w, q] : probe) { exact = std::max(exact, length(P(0, w, q) - P(1, w, q)));
      for (int i = 0; i < N; ++i) { const Vec3 a = P((i - 1) * h, w, q), b = P(i * h, w, q), c = P((i + 1) * h, w, q); const double v = length(c - b), k = length(c - b * 2 + a); most[0] = std::max(most[0], v); most[1] = std::max(most[1], k); if (!i) { at[0] = std::max(at[0], v); at[1] = std::max(at[1], k); } } }
    check(exact < 1e-12 && at[0] <= most[0] && at[1] <= most[1] && most[1] < .05 * most[0], "%-7s wrap gap %.1e mm; step at the wrap %.4f of %.4f mm; bend %.1e of %.1e", name(m), exact, at[0], most[0], at[1], most[1]);
  }
}

static void transitions(const Rig& r) {
  std::puts("mode changes");
  const Timeline tl({{0, Mode::Folded, 0}, {.05, Mode::Open, .08}, {.15, Mode::Takeoff, .02}, {.25, Mode::Hover, .03}, {.35, Mode::Fanning, .03}, {.45, Mode::Folded, .10}, {.60, Mode::Hover, .10}, {.75, Mode::Folded, .10}});
  const double h = 2e-6, end = .9; double top = 0, jump = 0, acc = 0, sum = 0, err = 0, back = 0; Vec3 a[3], b[3]; double last = 0; const std::pair<int, Vec2> probe[3] = {{0, {9.13, 1.55}}, {1, {4.1, 3.95}}, {1, {6.28, 3.32}}};
  for (int i = 0; i <= int(end / h); ++i) { const State s = tl.at(i * h); if (i) { sum += h * tl.at((i - .5) * h).g.hz; back = std::max(back, last - s.beats); } last = s.beats; err = std::max(err, std::fabs(s.beats - sum));
    for (int k = 0; k < 3; ++k) { const Vec3 p = r.point(s, Side::Left, probe[k].first, probe[k].second); if (i) jump = std::max(jump, length(p - b[k])); if (i > 1) acc = std::max(acc, length(p - b[k] * 2 + a[k])); a[k] = b[k]; b[k] = p; } }
  for (Mode m : MOVING) for (int i = 0; i < 2000; ++i) { const double d = 1e-4; for (auto& q : probe) top = std::max(top, length(r.point(stateAt(m, i / 2000. + d), Side::Left, q.first, q.second) - r.point(stateAt(m, i / 2000.), Side::Left, q.first, q.second)) / d * gaitOf(m).hz); }
  check(jump <= 1.05 * top * h, "no pops across 7 changes: fastest point %.1f m/s, fastest steady beat %.1f m/s", jump / h / 1000, top / 1000);
  check(acc < .05 * jump, "velocity is continuous: largest change per 2 us step is %.1f%% of the largest step", 100 * acc / jump);
  check(err < 1e-4 && back <= 0, "phase equals the integral of frequency within %.1e beats and never runs backwards", err);
  std::vector<int> o(400); for (int i = 0; i < 400; ++i) o[i] = i; std::shuffle(o.begin(), o.end(), std::mt19937(7)); std::vector<State> f(400); for (int i : o) f[i] = tl.at(i * .00225); bool same = true; for (int i = 0; i < 400; ++i) { const State s = tl.at(i * .00225); same &= s.beats == f[i].beats && s.g.open == f[i].g.open && s.g.flap == f[i].g.flap; }
  check(same, "frames asked for in any order match");
  bool early = false; for (int i = 0; i < 90000; ++i) { const State s = tl.at(i * 1e-5); early |= s.g.flap > 0 && s.g.open < 1; } check(!early, "never beats while partly folded");
  int thrown = 0; try { Timeline({{0, Mode::Hover, 0}, {1, Mode::Fanning, .5}, {1.2, Mode::Hover, .1}}); } catch (const std::invalid_argument&) { thrown = 1; } check(thrown, "overlapping blends are refused");
  const State folded = stateAt(Mode::Folded, 0); double under = 1e9, mid = 1e9; Posed m, v; r.pose(folded, Side::Left, m, v); const auto& rest = r.membrane().rest; const Vec3 n = unit(r.point(folded, Side::Left, 0, {3, 1}, 1) - r.point(folded, Side::Left, 0, {3, 1})), o0 = r.point(folded, Side::Left, 0, {3, 1});
  double zmax = -99; for (size_t i = 0; i < rest.size(); ++i) { mid = std::min(mid, double(m.p[i].x)); zmax = std::max(zmax, double(m.p[i].z)); if (rest[i].wing) under = std::min(under, -dot(up(m.p[i]) - o0, n)); }
  check(under > .05 && mid > 0 && zmax < 1, "folded: hindwing %.2f mm under the forewing, wings clear the midline by %.2f mm, nothing ahead of the hinge", under, mid);
}

static void symmetryAndMesh(const Rig& r) {
  std::puts("mesh over every mode, 240 phases, and the whole of a fold and unfold");
  std::vector<std::pair<const char*, State>> all; for (Mode m : MOVING) for (int i = 0; i < 240; ++i) all.push_back({name(m), stateAt(m, i / 240.)});
  const Timeline tl({{0, Mode::Folded, 0}, {.0, Mode::Hover, .1}, {.12, Mode::Folded, .1}}); for (int i = 0; i <= 480; ++i) all.push_back({"change", tl.at(i * .23 / 480)});
  bool finite = true, mirror = true, facing = true; double least = 1e9, sliver = 1e9, stretch = 0, shrink = 9, mid = 1e9, hook = 0, shared = 0, normal = 0, baseHi = 0, baseLo = 9; const char *where = "", *worst = "";
  std::vector<uint32_t> f, h; const auto& M = r.membrane(); const Detail d; for (int i = 0; i <= d.hook; ++i) { f.push_back(uint32_t((d.span + i) * (d.chord + 1) + d.chord)); h.push_back(uint32_t((2 * d.span + d.hook + 1 + d.span + i) * (d.chord + 1))); }
  for (auto& [tag, s] : all) { Posed p[2][2]; for (int k = 0; k < 2; ++k) r.pose(s, Side(k), p[k][0], p[k][1]);
    for (int j = 0; j < 2; ++j) { const Topology& t = j ? r.veins() : M; const Posed &a = p[0][j], &b = p[1][j];
      for (size_t i = 0; i < a.p.size(); ++i) { const Float3 x = a.p[i], y = b.p[i], n = a.n[i], q = b.n[i]; finite &= std::isfinite(x.x + x.y + x.z + n.x + n.y + n.z); mirror &= x.x == -y.x && x.y == y.y && x.z == y.z && n.x == -q.x && n.y == q.y && n.z == q.z; normal = std::max(normal, std::fabs(length(up(n)) - 1)); if (x.x < mid) { mid = x.x; where = tag; } }
      for (int k = 0; k < 2; ++k) for (size_t i = 0; i < t.part.size(); ++i) { const uint32_t* q = &t.index[k][3 * i]; const Posed& z = p[k][j]; const Vec3 A = up(z.p[q[0]]), B = up(z.p[q[1]]), C = up(z.p[q[2]]), c = cross(B - A, C - A); const double e = std::max({length(B - A), length(C - B), length(A - C)}); least = std::min(least, .5 * length(c)); sliver = std::min(sliver, length(c) / (e * e));
          facing &= dot(c, up(z.n[q[0]]) + up(z.n[q[1]]) + up(z.n[q[2]])) > 0;
          if (!j && !k) for (int w = 0; w < 3; ++w) { const uint32_t u = q[w], v = q[(w + 1) % 3]; const double l = std::hypot(M.rest[u].x - M.rest[v].x, M.rest[u].y - M.rest[v].y), g = length(up(z.p[u]) - up(z.p[v])) / l; if (M.rest[u].wing && std::min(M.rest[u].x, M.rest[v].x) < plan::HOOK0.x - 1e-6) { baseHi = std::max(baseHi, g); baseLo = std::min(baseLo, g); continue; } if (g > stretch) { stretch = g; worst = tag; } shrink = std::min(shrink, g); } } }
    if (s.g.open >= 1) { for (int i = 0; i < plan::HOOKS; ++i) hook = std::max(hook, length(r.point(s, Side::Left, 0, Rig::hook(i)) - r.point(s, Side::Left, 1, Rig::hook(i)))); for (size_t i = 0; i < f.size(); ++i) shared = std::max(shared, length(up(p[0][0].p[f[i]]) - up(p[0][0].p[h[i]]))); } }
  check(finite, "no NaN or infinity in %zu poses", all.size()); check(mirror, "right wing is the exact mirror of the left, positions and normals");
  check(least > 1e-6 && sliver > .01, "no degenerate faces: smallest %.1e mm2, thinnest height/length %.3f", least, sliver); check(facing && normal < 1e-5, "winding and normals agree on both sides");
  check(stretch < 1.1 && shrink > .9, "forewing, and hindwing from the hooks out: edges stay within %.0f%% to %.0f%% of flat length (worst in %s)", 100 * shrink, 100 * stretch, worst);
  check(baseHi < 1.5 && baseLo > .8, "hindwing's soft base, pinned to the body: edges stay within %.0f%% to %.0f%%", 100 * baseLo, 100 * baseHi);
  check(hook < 1e-12 && shared < 1e-5, "all %d hooks stay closed while spread: gap %.1e mm, shared mesh vertices %.1e mm", plan::HOOKS, hook, shared);
  check(mid > 0, "wings never cross the midline: closest %.2f mm, in %s", mid, where);
}

static void shutter(const Rig& r) {
  std::puts("shutter"); const double hz = gaitOf(Mode::Hover).hz; const Timeline tl({{0, Mode::Hover, 0}});
  auto covered = [&](double t, double step, double open, int n) { std::vector<int> hit(12); for (double x : shutterTimes(t, step, open, n)) hit[int(tl.at(x).phase * 12) % 12]++; return hit; };
  for (double fps : {24., 60.}) { const double step = 1 / fps, e = .5 * step; const int n = blurSamples(hz, e); int full = 12; for (int f = 0; f < 240; ++f) { auto h = covered(f * step, step, .5, n); full = std::min(full, 12 - int(std::count(h.begin(), h.end(), 0))); }
    check(hz * e > 1 && phaseGap(hz, e, n) <= 1.5 / 24 && full == 12, "real time %.0f fps, 180 deg: %.2f beats per exposure, %d samples, widest phase gap %.3f, %d of 12 phase bins hit in every frame", fps, hz * e, n, phaseGap(hz, e, n), full); }
  int trap = 0; double g = 0; for (int n = 12; n <= 64; ++n) { const double q = phaseGap(hz, 1 / 48., n); if (q > g) { g = q; trap = n; } } check(g > .15, "bad count found at 24 fps: %d samples leave a gap of %.2f beats, about %d ghost wings", trap, g, int(std::round(1 / g)));
  for (double fps : {24., 60.}) { const double step = 1 / fps, s = beatLockedShutter(hz, step, .5), b = hz * step * s; double lo = 1e9, hi = -1e9, lo2 = 1e9, hi2 = -1e9; for (int f = 0; f < 240; ++f) { double a = 0, c = 0; for (double x : shutterTimes(f * step, step, s, 960)) a += strokeAngle(r, tl.at(x)) / 960; for (double x : shutterTimes(f * step, step, .5, 960)) c += strokeAngle(r, tl.at(x)) / 960; lo = std::min(lo, a); hi = std::max(hi, a); lo2 = std::min(lo2, c); hi2 = std::max(hi2, c); }
    check(std::fabs(b - std::round(b)) < 1e-9 && hi - lo < .01 && hi2 - lo2 > hi - lo, "beat-locked shutter %.4f at %.0f fps = %.0f beats: blur centre wanders %.4f deg, against %.2f deg at 0.5", s, fps, b, hi - lo, hi2 - lo2); }
  for (double cap : {2400., 6000.}) { const double step = 1 / cap, e = .5 * step; double smear = 0, move = 0; for (int f = 0; f < 400; ++f) { auto t = shutterTimes(f * step, step, .5, 2); smear = std::max(smear, 2 * length(r.tip(tl.at(t[1]), Side::Left) - r.tip(tl.at(t[0]), Side::Left))); move = std::max(move, length(r.tip(tl.at((f + 1) * step), Side::Left) - r.tip(tl.at(f * step), Side::Left))); }
    check(hz * e < .1 && smear < 2.5 && cap / hz > 10, "macro at %.0f frames/s: %.1f frames per beat, tip smear %.2f mm, tip moves %.2f mm per frame, %d samples", cap, cap / hz, smear, move, blurSamples(hz, e)); }
  double drift = 0; for (int i = 0; i < 2000; ++i) { const double t = 60 + i * .0137; drift = std::max(drift, std::fabs(tl.at(double(float(t))).beats - tl.at(t).beats)); } check(drift < .002, "single-precision Frame.t after a minute shifts phase by at most %.1e beats", drift);
}

int main() {
  const Rig r; planform(r); kinematics(r); seam(r); transitions(r); symmetryAndMesh(r); shutter(r);
  std::printf(bad ? "\n%d FAILED\n" : "\nall passed\n", bad); return bad != 0;
}
