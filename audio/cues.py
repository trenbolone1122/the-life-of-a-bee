"""Film-time cues. Hive and flower values are read from the picture's own headers; the rest is set here."""
import re, os
import numpy as np
from dsp import HERE
def consts(f):
    s = open(os.path.join(HERE, "..", "include", f)).read(); s = re.sub(r"//.*", "", s); d = {}
    for n, v in re.findall(r"(\w+)\[\]\s*=\s*\{([^{}]*)\}", s): d[n] = [float(x.strip().rstrip("f")) for x in v.split(",")]
    for n, v in re.findall(r"(\w+)\s*=\s*(-?[\d.]+)f?\s*(?=[,;])", s): d.setdefault(n, float(v))
    return d
H, B = consts("hive_cues.hpp"), consts("blossom.hpp")
_f = open(os.path.join(HERE, "..", "include", "field_cues.hpp")).read()
F = consts("field_cues.hpp")
def passes(n):  # film second, side (+1 = right for the mix), metres
    b = re.search(n + r"\[\]\s*=\s*\{(.*?)\};", _f, re.S).group(1)
    return [(float(t), -float(s), float(d) / 1000) for t, s, d in re.findall(r"\{\s*([\d.]+)f?\s*,\s*([+-]?\d+)\s*,\s*([\d.]+)f?\s*\}", b)]
PASS5, PASS9 = passes("PASS5"), passes("PASS9")
def ramp(a, b, x): x = np.clip((x - a) / (b - a), 0, 1); return x * x * x * (x * (6 * x - 15) + 10)
def _speed(n):                                                              # start value and every ramp of the curve, straight from the header
    body = re.search(n + r"\(float f\)\{return (.*?);\}", _f).group(1); k = r"(-?[\d.]+)f"
    return float(re.match(k, body).group(1)), [tuple(map(float, m)) for m in re.findall(rf"\({k}-{k}\)\*ramp\({k},{k},f\)", body)]
def heard(n, t):                                                            # wing beats per second as seen on screen
    a, r = _speed(n); return F["WINGBEAT"] * (a + sum((b - c) * ramp(t0, t1, t) for b, c, t0, t1 in r))
def beats(n, t, zero):                                                      # beat count, 0 at `zero`; whole numbers start a downstroke (bee_wing.hpp)
    x = np.arange(min(t[0], zero) - .01, max(t[-1], zero) + .01, 1 / 960); c = np.cumsum(heard(n, x)) / 960; return np.interp(t, x, c) - np.interp(zero, x, c)
laps = [B["LAP_FROM"] + i * B["LAP_PERIOD"] for i in range(int(B["LAPS"]))]
GB = B["GROOM_FROM"], B["GROOM_BEAT"]
puffs = B["PUFFS"]
# Landing and lift-off on the daisy, measured by the blossom artist from blossom.cpp on 26 Dec
FEET6 = dict(hind=44.40, others=44.435, lowest=44.65, highest=44.90)
STEP7 = (45.02, 45.65), (45.76, 46.29)          # one gentle step: three feet, then the other three (lift, down)
OFF8 = dict(front=55.32, middle=55.34, hind=55.41)
