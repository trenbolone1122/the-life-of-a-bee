"""Reads the real lens path from ../include/field_world.hpp so the sound follows the picture's own motion."""
import re, os
import numpy as np
from dsp import HERE, SR
SRC = open(os.path.join(HERE, "..", "include", "field_world.hpp")).read()
num = r"-?[\d.]+f?"
def table(name, k):
    body = re.search(name + r"\[\]\s*=\s*\{(.*?)\};", SRC, re.S).group(1)
    return np.array([[float(v.rstrip("f")) for v in m] for m in re.findall(r"\{" + ",".join([f"\\s*({num})\\s*"] * k) + r"\}", body)])
def scalar(n): return float(re.search(n + r"\s*=\s*(-?[\d.]+)", SRC).group(1))
def vec(n): return np.array([float(v.rstrip("f")) for v in re.search(n + r"\s*\{(.*?)\}", SRC).group(1).split(",")])
OUT, HOME, GATES = table("OUT", 3), table("HOME", 3), table("GATES", 3)
WATER_Y, WATER_Z0, WATER_Z1, BRANCH, DT = scalar("WATER_Y"), scalar("WATER_Z0"), scalar("WATER_Z1"), vec("BRANCH"), scalar("DT")
def spline(c, s):
    x = np.clip(np.asarray(s) / DT, 0, len(c) - 3.001); i = x.astype(int); f = (x - i)[:, None]; g = 1 - f
    return (c[i] * g**3 + c[i+1] * (3*f**3 - 6*f**2 + 4) + c[i+2] * (-3*f**3 + 3*f**2 + 3*f + 1) + c[i+3] * f**3) / 6
class Path:
    """Film seconds t0..t1. pos mm, speed m/s, turn (+ right, rad/s), climb m/s."""
    def __init__(s, c, t0, t1, rate=240):
        s.t = np.arange(t0, t1, 1 / rate); s.p = spline(c, s.t - t0); s.v = np.gradient(s.p, 1 / rate, axis=0) / 1000
        s.speed = np.linalg.norm(s.v, axis=1); s.climb = s.v[:, 1]; h = np.unwrap(np.arctan2(s.v[:, 0], s.v[:, 2])); s.turn = -np.gradient(h, 1 / rate)
        f = s.v * [1, 0, 1]; s.f = f / np.maximum(np.linalg.norm(f, axis=1, keepdims=True), 1e-6); s.right = np.stack([-s.f[:, 2], 0 * s.f[:, 0], s.f[:, 0]], 1)
    def near(s, x, z):
        """closest pass of a vertical stem: film time, side (+ right), distance m"""
        d = np.array([x, 0, z]) - s.p; d[:, 1] = 0; r = np.linalg.norm(d, axis=1); i = int(r.argmin())
        return float(s.t[i]), float(np.dot(d[i], s.right[i]) / r[i]), float(r[i] / 1000)
    def at(s, a, n, t0): return np.interp(t0 + np.arange(n) / SR, s.t, a)
out, home = Path(OUT, 24, 39), Path(HOME, 56, 64)
if __name__ == "__main__":
    for nme, P in (("OUT", out), ("HOME", home)):
        print(nme); [print(f"  {P.t[i]:.1f}s speed {P.speed[i]:.2f} m/s turn {P.turn[i]:+.1f} climb {P.climb[i]:+.2f} y {P.p[i,1]:.0f} z {P.p[i,2]:.0f}") for i in range(0, len(P.t), 180)]
        for g in GATES: print("  gate %s: %.2fs side %+.2f %.0f mm" % ((g[:2],) + (lambda a: (a[0], a[1], a[2] * 1000))(P.near(g[0], g[1]))))
    i = np.abs(out.p[:, 2] - BRANCH[2]).argmin(); print("branch overhead", out.t[i], BRANCH[1] - out.p[i, 1], "mm above")
    w = (out.p[:, 2] > WATER_Z0) & (out.p[:, 2] < WATER_Z1); print("over water", out.t[w][0], out.t[w][-1], "lowest", (out.p[w, 1] - WATER_Y).min(), "mm at", out.t[w][(out.p[w, 1]).argmin()])
