#!/usr/bin/env python3
"""Reads the CSV of `probe_contact.sh ... land` and reports how the landing moves. No build, no GPU.
  checks/probe_motion.py out.csv [HOLD_END]     HOLD_END: film second her feet should stay put until (default 45.0, before her first step)
Positions of the toes are flower-local mm, so a foot that rides the moving flower counts as still."""
import csv, math, sys

NAMES = ["L fore", "R fore", "L mid", "R mid", "L hind", "R hind"]
KEYS = ["L0", "R0", "L1", "R1", "L2", "R2"]
rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(open(sys.argv[1])) if None not in r.values()]
hold = float(sys.argv[2]) if len(sys.argv) > 2 else 45.0
t = [r["film"] for r in rows]
dip = [r["disk_rest_y"] - r["disk_y"] for r in rows]
body = [r["thorax_y"] for r in rows]
print(f"film {t[0]:.3f} to {t[-1]:.3f}, {len(rows)} moments, {1/(t[1]-t[0]):.0f} per film second")

peak = max(range(len(dip)), key=lambda i: dip[i])
start = next((t[i] for i in range(len(dip)) if dip[i] > .02), None)
print(f"\nflower: first moves more than 0.02 mm at {start}, lowest {dip[peak]:.2f} mm at {t[peak]:.3f}, {dip[-1]:.2f} mm at the end")
turns = [i for i in range(1, len(dip) - 1) if (dip[i] - dip[i-1]) * (dip[i+1] - dip[i]) < 0 and dip[i] > .02]
print("flower turns (mm below rest): " + (", ".join(f"{dip[i]:.2f} @{t[i]:.3f}" for i in turns) or "none"))

print(f"\n{'leg':7} {'touches':>8} {'toe slides till ' + format(hold, '.2f'):>24} {'lifts off again':>16} {'largest toe step per moment':>28}")
for n, k in zip(NAMES, KEYS):
    gap = [r[k + "_gap"] for r in rows]
    p = [(r[k + "_toe_x"], r[k + "_toe_y"], r[k + "_toe_z"]) for r in rows]
    c = next((i for i in range(1, len(gap)) if gap[i] <= .05 < gap[i-1]), None)
    jump = max(range(1, len(p)), key=lambda i: math.dist(p[i], p[i-1]))
    if c is None:
        print(f"{n:7} {'never':>8} {'-':>24} {'-':>16} {math.dist(p[jump], p[jump-1]):18.2f} mm @{t[jump]:.3f}")
        continue
    held = [i for i in range(c, len(t)) if t[i] <= hold]
    slide = max((math.hypot(p[i][0] - p[c][0], p[i][2] - p[c][2]) for i in held), default=0)
    air = max((gap[i] for i in held), default=0)
    print(f"{n:7} {t[c]:8.3f} {slide:21.3f} mm {air:13.3f} mm {math.dist(p[jump], p[jump-1]):18.2f} mm @{t[jump]:.3f}")

v = [(body[i] - body[i-1]) / (t[i] - t[i-1]) for i in range(1, len(t))]
a = [(v[i] - v[i-1]) / (t[i+1] - t[i]) for i in range(1, len(v))]
worst = max(range(len(a)), key=lambda i: abs(a[i]))
print(f"\nthorax: hardest change of speed {a[worst]:+.0f} mm/s2 at {t[worst+1]:.3f}")
stop = [i for i in range(1, len(v)) if start and t[i+1] < start and abs(v[i]) < 1]
print("thorax hangs still before the flower moves: " + (f"{t[stop[0]+1]:.3f} to {t[stop[-1]+1]:.3f}" if stop else "no"))
print("\n   film   thorax mm/s   flower mm/s   flower below rest   lowest foot clearance")
for i in range(1, len(t)):
    if start and start - .3 < t[i] < start + 1.05:
        g = min(rows[i][k + "_gap"] for k in KEYS)
        print(f"{t[i]:8.3f} {v[i-1]:+11.2f} {-(dip[i]-dip[i-1])/(t[i]-t[i-1]):+13.2f} {dip[i]:15.2f} {g:+20.3f}")
