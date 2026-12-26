// src/wings.cpp on the CPU: triangle budgets, shutter moments, clearance from the body. Run make wing-check.
#include "shell.hpp"
#include "bee_wing.hpp"
#include <chrono>
#include <cstdio>
#include <set>
using namespace bee;
static int bad = 0;
template <class... A> static void check(bool ok, const char* f, A... a) { std::printf(ok ? "  ok    " : "  FAIL  "); bad += !ok; if constexpr (sizeof...(a)) std::printf(f, a...); else std::fputs(f, stdout); std::puts(""); }
static Actor flying(int lod, float speed) { Actor a; a.lod = lod; a.deploy = a.flight = 1; a.speed = speed; a.beats = 3.37; return a; }
static bool same(V a, V b, float e = 1e-5f) { return len(a - b) < e; }
int main() {
  std::puts("budgets, both sides, every shutter moment");
  const int most[4] = {150000, 27000, 1300, 26};
  for (int lod = 0; lod < 4; ++lod) for (int k = 0; k < 4; ++k) {
    Actor a = flying(lod, k == 2 ? .017f : 1); if (k < 1) a.deploy = a.flight = 0; if (k == 1) a.stroke = 0;
    Scene s; s.tri({0, 0, 0}, {1, 0, 0}, {0, 1, 0}, Mat{}); wings(s, a); const auto t0 = std::chrono::steady_clock::now(); Scene z; wings(z, a);
    const double ms = 1e3 * std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::set<int> N, K; bool fine = true, unit = true, kind = true;
    for (size_t i = 1; i < s.tris.size(); ++i) { const Tri& t = s.tris[i]; const int c = int(t.mat.spec); N.insert(c / 100); K.insert(c % 100); kind &= t.mat.kind == WING || t.mat.kind == CHITIN;
      const float q = t.a.x + t.b.y + t.c.z + t.na.x + t.mat.extra + t.mat.color.x; fine &= std::isfinite(q); unit &= std::fabs(len(t.na) - 1) < 1e-3f && len(cross(t.b - t.a, t.c - t.a)) > 1e-8f; }
    const char* what[4] = {"folded", "spread", "slow motion .017", "real time"}; const int n = *N.begin(); const bool still = k < 2;
    check(int(s.tris.size()) - 1 <= most[lod] && fine && unit && kind && N.size() == 1 && int(K.size()) == std::max(1, n) && *K.rbegin() == std::max(1, n) - 1 && (still ? n == 0 : n >= 4 && 32 % n == 0) && s.tris[0].mat.kind == DIFFUSE,
          "lod %d %-16s %6zu triangles, %5zu hairs, %2zu balls, %2d moments, %.0f ms", lod, what[k], s.tris.size() - 1, s.strands.size(), s.balls.size(), std::max(1, n), ms);
  }
  std::puts("motion");
  { Actor a = flying(0, .017f); std::vector<Scene> f(2); wings(f[0], a); a.beats += 229.8 * .017 / 60; wings(f[1], a); const size_t n = f[0].tris.size() / 16;
    // the same vertex, first and last moment of one exposure, and the first moment of the next
    size_t tip = 0; for (size_t i = 0; i < n / 2; ++i) if (f[0].tris[i].a.x > f[0].tris[tip].a.x) tip = i; const V p = f[0].tris[tip].a, q = f[0].tris[tip + 15 * n].a, r = f[1].tris[tip].a;
    check(std::fabs(len(q - p) / len(r - p) - .46875f) < .04f, "slow motion: blur covers %.2f mm of the %.2f mm the tip moves in a frame (half-open shutter, 15/16 of it between end samples)", len(q - p), len(r - p)); }
  { Actor a = flying(1, 1); Scene x, y; wings(x, a); a.beats += 230 / 60.; wings(y, a); auto mean = [](const Scene& s) { V m{}; for (auto& t : s.tris) m = m + t.a * (1.f / s.tris.size()); return m; }; check(len(mean(x) - mean(y)) < .02f, "real time: the blur fan's centre moves %.4f mm between frames (no flicker)", len(mean(x) - mean(y))); }
  { Actor a; a.lod = 1; Scene s; wings(s, a); const size_t n = s.tris.size() / 2; bool m = true; for (size_t i = 0; i < n; ++i) { V p = s.tris[i].a; p.x = -p.x; m &= same(p, s.tris[i + n].a); } check(m, "left and right mirror exactly");
    Actor b = a; b.scale = 2; b.b = facing({5, 6, 7}, {1, 0, 1}); Scene u; wings(u, b); bool ok = true; for (size_t i = 0; i < s.tris.size(); ++i) ok &= same(u.tris[i].a, b.pt(s.tris[i].a), 1e-4f); check(ok, "Actor basis and scale applied once"); }
  { Actor a; a.lod = 1; a.age = 1; Scene s, t; wings(s, a); a.age = .5f; wings(t, a); check(s.tris.size() < t.tris.size() && s.tris.size() > t.tris.size() * .9, "worn wings lose %zu of %zu triangles at the edge", t.tris.size() - s.tris.size(), t.tris.size()); }
  { Actor a = flying(1, 1); a.flight = 0; a.deploy = .85f; a.abdomen = .12f; Scene s; wings(s, a); check(s.tris[0].mat.spec > 100, "a standing fanner at deploy .85 beats"); a.pov = true; Scene p; wings(p, a); check(p.tris.empty(), "pov adds nothing"); }
  std::puts("clearance when folded, above the bare surface");
  for (float up : {0.f, .1f, .2f}) { float over = 9, side = 9, mid = 9; for (int seed = 1; seed <= 20; ++seed) { Actor a; a.lod = 1; a.seed = seed; a.abdomen = up; Scene s; wings(s, a);
      for (auto& t : s.tris) { if (t.mat.kind != WING) continue; V p = t.a; p.x = std::fabs(p.x); mid = std::min(mid, p.x); if (len(p - form::wingHind) > 1.f && len(p - form::wingFore) > 1.f) side = std::min(side, form::thoraxSdf(p));
        const V w = form::waist; const float c = std::cos(up), k = std::sin(up), y = p.y - w.y, z = p.z - w.z; V q{p.x, w.y + y * c + z * k, w.z + z * c - y * k}; if (q.z > -2.2f || q.z < form::ring(10).z) continue;   // undo the lift
        float lo = 0, hi = 10; for (int i = 0; i < 20; ++i) { const float m = (lo + hi) / 2; (form::ring(m).z > q.z ? lo : hi) = m; } const form::Ring r = form::ring(lo); const float h = (r.low + r.top) * .5f, u = q.x / r.half; if (u < 1) over = std::min(over, q.y - h - (r.top - h) * std::sqrt(1 - u * u)); } }
    check(over > .05f && side > 0 && mid > 0, "abdomen raised %.1f rad: %.2f mm above it, %.2f mm off the thorax beyond 1 mm from a hinge, %.2f mm from the midline, 20 bees", up, over, side, mid); }
  std::printf("\n%s\n", bad ? "FAILED" : "all passed"); return bad != 0;
}
