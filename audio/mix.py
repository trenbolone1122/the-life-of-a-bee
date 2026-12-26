"""python3 mix.py [tag]  ->  out/bee_mix_<tag>.wav (48 kHz 24-bit) and .mp3 (256k). Deterministic."""
import sys, subprocess, json, os
SCRATCH = os.environ.get("BEE_SCRATCH", os.path.join(os.path.dirname(os.path.abspath(__file__)), "out", "work")); os.makedirs(SCRATCH, exist_ok=True)
import soundfile as sf
from scipy.signal import iirnotch, filtfilt, sosfilt
from dsp import *
from cues import H, B, F, laps, GB, puffs, PASS5, PASS9, heard, beats, FEET6, STEP7, OFF8
from flightpath import out as P5, home as P9, GATES, BRANCH, WATER_Z0, WATER_Z1, WATER_Y
output_dir = os.environ.get("BEE_OUT", f"{HERE}/out")
if os.path.exists(os.path.join(output_dir, f"bee_mix_{sys.argv[1] if len(sys.argv) > 1 else 'v1'}.wav")): sys.exit("That mix already exists. Use a new tag.")
DUR = 78.; N = int(DUR * SR); R = np.random.default_rng(78)
bus = {k: np.zeros((N, 2), np.float32) for k in "hive wax feet wing pass air meadow water nectar dusk wood".split()}

# ---- raw takes, cleaned
def decomb(x, ks=range(1, 31)):
    for k in ks:
        b, a = iirnotch(200. * k, 200. * k / 7., SR); x = filtfilt(b, a, x, axis=0)
    return x
def norm(x, to=-24): return x * db(to - 20 * np.log10(rms(x)))
def shelf(x, f, g): l = lp(x, f, 1); return l * db(g) + (x - l)          # low part by g dB
def level(x, amount=.75, win=.7):                                          # ride a take towards even loudness, slowly
    e = np.sqrt(np.maximum(uniform_filter1d((x ** 2).mean(1), int(win * SR)), 0)); e = np.maximum(e, np.percentile(e, 20) * .5); return x * ((np.median(e) / e) ** amount)[:, None]
raw = {k: load(k) for k in "hive_interior wax_chew feet_fuzz bee_takeoff_pass bee_flight_close bee_flight_close_b meadow_day wind_foliage pond_skim nectar_sip dusk_evening".split()}
miss = [k for k, v in raw.items() if v is None]
if miss: sys.exit(f"missing raw: {miss}")
OPT = "hive_natural meadow_birds wind_grass bee_soft evening_birds".split(); extra = {k: load(k) for k in OPT}; raw.update({k: v for k, v in extra.items() if v is not None}); print("natural takes:", [k for k in OPT if k in raw])
raw = {k: lp(v, 17000, 4) for k, v in raw.items()}
def pickraw(new, old): return raw[new] if new in raw else raw[old]
for k in [q for q in "wax_chew feet_fuzz meadow_day wind_foliage pond_skim nectar_sip dusk_evening meadow_birds wind_grass evening_birds".split() if q in raw]: raw[k] = decomb(raw[k])
def dip(x, f, q, g):                                                      # gentle bell cut
    b, a = iirnotch(f, q, SR); return x + (filtfilt(b, a, x, axis=0) - x) * (1 - db(g))
def trimq(x, a=.4, z=.4): return x[int(a * SR):len(x) - int(z * SR)]
def one_colony(x):                                                          # a single natural take, never layered with itself: only a fixed, gentle tone correction
    x = trimq(x)
    for f, q, g in ((190, 1.1, -2.5), (310, 1., -4), (470, 1.3, -2.5), (1500, .9, -2)): x = dip(x, f, q, g)
    return norm(lp(hp(x, 90, 1), 5200, 1))
hive = one_colony(raw["hive_natural"])
day = norm(lp(level(raw["meadow_day"][int(1.5 * SR):int(20.3 * SR)], .5, 2), 5200, 1)); meadow = day
if "meadow_birds" in raw: b_ = trimq(raw["meadow_birds"]); meadow = norm(level(b_, .35, 3)); meadow[:len(day)] += day[:len(meadow)] * db(-9)
dusk = norm(lp(trimq(raw["dusk_evening"], .3, .3), 7000, 1), -30)
if "meadow_birds" in raw: far = varispeed(b_, np.full(len(dusk), .8), 4.); dusk = norm(dusk + room(norm(lp(far, 2600, 1), -27), 380, 1800, 21, .9))
def tame(x): return norm(level(lp(x, 900, 1) * .9 + .1 * lp(x, 2600, 2), .5))   # wing hum: body kept, rasp removed
flyA = tame(raw["bee_flight_close"][int(4.75 * SR):int(17.35 * SR)]); flyB = tame(trimq(pickraw("bee_soft", "bee_flight_close_b"), .2, .2)); flyC = tame(raw["bee_flight_close_b"])
grass = norm(level(trimq(raw["wind_grass"]), .3, 3)) if "wind_grass" in raw else None
# woodland behind the comb: birds a long way off among trunks, and leaves overhead
b_ = trimq(raw["meadow_birds"]); birds_far = norm(room(lp(hp(level(b_, .3, 3), 900), 3000, 1), 480, 2200, 33, .5))
leaves = norm(lp(hp(width(level(trimq(raw["wind_grass"]), .5, 2), .55), 320), 5200, 1), -26.5)
gust = raw["wind_foliage"][int(.8 * SR):int(7 * SR)]; gust = norm(gust); water = norm(lp(raw["pond_skim"], 2800, 1))
wax = [g / np.abs(g).max() for g in grains(raw["wax_chew"], -26, longest=.45)]; feet = [g / np.abs(g).max() for g in grains(raw["feet_fuzz"], -24, longest=.3)]
sips = [g / np.abs(g).max() for g in grains(raw["nectar_sip"], -26, gap=.09, longest=.42)]
print("events: wax", len(wax), "feet", len(feet), "sips", len(sips))

# ---- placing
def mono(x): return x.mean(1) if x.ndim == 2 else x
def add(b, x, t, g=0., pan=None):
    if pan is not None: m = mono(x); x = np.stack([m * np.cos((1 + pan) * np.pi / 4), m * np.sin((1 + pan) * np.pi / 4)], 1) * 1.2
    i = int(round(t * SR)); a, e = max(0, -i), min(len(x), N - i)
    if e > a: bus[b][i + a:i + e] += x[a:e] * (db(g) if np.ndim(g) == 0 else db(g)[a:e, None])
_bag = {}
def pick(name, pool):                                                      # never the same grain twice until all are used
    q = _bag.setdefault(name, [])
    if not q: q.extend(R.permutation(len(pool)))
    return pool[q.pop()]
def bed(b, src, t0, t1, gain, cut=None, rate=.0, off=0., a=.4, z=.4, wide=1., seed=1, flip=False):
    n = int((t1 - t0) * SR); r = 1 + rate + .012 * slow_noise(n, .15, seed); x = varispeed(src, r, off); need = off + (t1 - t0) * (1 + rate)
    if need > len(src) / SR + .05:                                         # continue the take from elsewhere under a long crossfade
        c = int((len(src) / SR - off) * SR / (1 + rate) - 2.6 * SR); y = varispeed(src[:, ::-1], r, 1.3); w = np.clip((np.arange(n) - c) / (2.2 * SR), 0, 1)
        x = x * np.cos(w * np.pi / 2)[:, None] + read_at(y, np.arange(n) - float(c)) * np.sin(w * np.pi / 2)[:, None]
    if cut is not None: x = open_filter(x, curve(cut, n, t0))
    if flip: x = x[:, ::-1]
    add(b, fade(width(x, wide), a, z), t0, curve(gain, n, t0))
def pitch(x, r): n = int(len(x) / r) - 2; return varispeed(x, np.full(n, r))
def soft(x, r, cut, attack):                                               # a contact felt more than heard: no edge, no top
    y = pitch(np.concatenate([np.zeros((int(.05 * SR), 2)), x, np.zeros((int(.12 * SR), 2))]), r); y = lp(lp(y, cut, 2), cut * 1.6, 2); y /= np.abs(y).max() + 1e-9
    e = np.sqrt(np.maximum(uniform_filter1d((y ** 2).mean(1), int(attack * SR)), 0)); e = lp(e, .5 / attack, 1); y = y * (np.minimum(1, .28 / np.maximum(e, .05)) * np.clip(e / (e.max() + 1e-9), 0, 1))[:, None]; return fade(y / (np.abs(y).max() + 1e-9), .03, .08)
def bite(t, g, pan=0.):                                                    # wax gives: a low, crumbly press
    add("wax", soft(pick("wax", wax), .55, 1000, .035), t - .06, g - 4, pan); swish("wax", t - .05, .3, g - 7, 300, 1700, pan, pan + .15, int(t * 100), .3)
def crumbs(t0, t1, n, g, spread=.5): swish("wax", t0, max(t1 - t0, .35), g - 5, 500, 2400, -spread, spread, int(t0 * 90), .35)
def step(t, g, pan=0., r=1.):
    if g > -18.5: add("feet", soft(pick("feet", feet), .6 * r, 800, .03), t - .07, g - 6, pan)   # weight-bearing contacts only; small ticks are left out
def shaped(n, lo, hi, seed): r = np.random.default_rng(seed); return norm(lp(hp(r.standard_normal((n, 2)), lo), hi))
def swish(b, t, length, g, lo=1200, hi=6500, p0=0., p1=0., seed=0, peak=.4):
    n = int(length * SR); u = np.arange(n) / n; e = np.where(u < peak, np.sin(np.pi / 2 * u / peak) ** 2, np.cos(np.pi / 2 * (u - peak) / (1 - peak)) ** 2)
    x = lp(shaped(n, lo, min(hi, 4200), seed + 500), min(hi, 4200) * .6, 1).mean(1) * e * .75; q = p0 + (p1 - p0) * u; add(b, np.stack([x * np.cos((1 + q) * np.pi / 4), x * np.sin((1 + q) * np.pi / 4)], 1) * 1.7, t, g)
def passby(t, side, d, g, length=.9, src=gust, off=2.3, spd=.4, b="air"):
    """Something the lens passes: from ahead, to its side, to behind, on the real closest distance."""
    n = int(length * SR); tt = np.arange(n) / SR - length / 2; r = np.sqrt(d * d + (spd * tt) ** 2); lat = side * d / r
    x = mono(varispeed(src, np.full(n, R.uniform(.9, 1.1)), off)); x = lp(x, 3200, 1); e = np.exp(-(tt / (length * .24)) ** 2); add(b, fade(spatial(x * e, lat * .9, r, ref=d, near=.01), .02, .05), t - length / 2, g)

def pingpong(src, n, off, rate=1.): p = (off * SR + np.arange(n) * rate) % (2 * (len(src) - 1)); return read_at(src, np.where(p > len(src) - 1, 2 * (len(src) - 1) - p, p))
def birds(t0, t1, gain, cut, off, rate, seed, flip=False): bed("wood", birds_far, t0, t1, gain, cut, rate=rate, off=off, a=.8, z=.8, seed=seed, flip=flip)
def canopy(t0, t1, gain, cut, seed, off):                                  # leaves overhead: one steady image, only the gust strength changes
    n = int((t1 - t0) * SR); x = pingpong(leaves, n, off, .93); sw = slow_noise(n, .22, seed)[:, None] * 1.4
    add("wood", fade(open_filter(x * db(sw), curve(cut, n, t0)), .8, .8), t0, curve(gain, n, t0))
def colony(t0, t1, gain, cut, off, a=.8, z=.8):                              # the take as recorded: no speed wander, no widening
    n = int((t1 - t0) * SR); x = hive[int(off * SR):int(off * SR) + n]; assert len(x) == n, "colony take too short"
    add("hive", fade(open_filter(x, curve(cut, n, t0)), a, z), t0, curve(gain, n, t0))
FLYBY = dict(pass_=("bee_takeoff_pass", 1.6, 6.4), soft1=("bee_soft", 1.2, 2.6), soft2=("bee_soft", 5.6, 8.0), soft3=("bee_soft", 17.2, 20.4), near1=("bee_flight_close_b", 2.5, 4.3), near2=("bee_flight_close_b", 14.6, 16.6))
def single(t, take, p0, p1, g, cut=2400, rate=1.):
    """One bee flies by, loudest at t. Level and pan only: no ear delays, so nothing can phase."""
    k, a, b = FLYBY[take]; x = mono(raw[k][int(a * SR):int(b * SR)]); x = lp(lp(varispeed(x, np.full(int(len(x) / rate), rate)), cut, 1), cut * 2, 2); n = len(x)
    e = np.sqrt(uniform_filter1d(x * x, int(.12 * SR))); m = int(np.argmax(e[n // 6:-n // 6])) + n // 6; x = x / e[m] * db(-24); u = np.arange(n)
    w = np.where(u < m, np.sin(np.pi / 2 * u / m) ** 2, np.cos(np.pi / 2 * (u - m) / (n - m)) ** 2); q = p0 + (p1 - p0) * (.5 + .5 * np.tanh((u - m) / (.35 * SR)))
    add("pass", fade(np.stack([x * w * np.cos((1 + q) * np.pi / 4), x * w * np.sin((1 + q) * np.pi / 4)], 1) * 1.4, .1, .15), t - m / SR, g)

# ==== the woodland, under everything that happens on the comb
birds(0, 20.6, [[0, -26], [1.35, -22], [2.9, -17], [4.2, -11.5], [5.4, -10], [12, -10], [16, -8], [18, -5.5], [19.2, -7], [20.6, -20]], [[0, 300], [1.35, 420], [2.9, 1000], [4.3, 9000], [20.6, 9000]], .2, -.06, 41)
canopy(0, 25, [[0, -24], [1.35, -20], [2.9, -15.5], [4.2, -10.5], [6, -10], [12, -10], [16, -8.5], [18.4, -6], [20.6, -9], [23, -9], [25, -16]], [[0, 300], [1.35, 450], [2.9, 1000], [4.3, 12000], [19.6, 12000], [21, 3500], [23.4, 5000], [25, 12000]], 42, 1.)
canopy(23.8, 46, [[23.8, -18], [25.4, -8], [32.6, -8], [33.8, -4.5], [35, -9], [38.6, -8], [40, -13], [46, -14]], [[23.8, 5000], [25, 14000], [38.6, 14000], [40, 3200], [46, 4200]], 45, 9.)
canopy(45, 65, [[45, -15], [50, -15], [54.8, -12], [57, -9], [62, -8.5], [65, -11]], [[45, 4000], [50, 6000], [56, 12000], [65, 12000]], 47, 4.)
birds(49, 57, [[49, -26], [51, -15], [54.8, -11.5], [57, -18]], [[49, 3000], [57, 9000]], 12.4, -.1, 48, True)
birds(61.6, 70.6, [[61.6, -22], [63.8, -10], [65, -10.5], [68.6, -10], [70.6, -20]], [[61.6, 9000]], 6.2, -.12, 49, True); canopy(64, 78, [[64, -11], [68.6, -11], [71, -12], [73.8, -13], [74.2, -16], [75.2, -13.5], [76.6, -9.5], [78, -9.5]], [[64, 9000], [73.8, 8000], [74.15, 900], [75.2, 2200], [76.6, 11000], [78, 11000]], 51, 13.)
birds(74.2, 78, [[74.2, -26], [75.3, -17], [76.6, -9], [78, -9]], [[74.2, 700], [75.3, 2000], [76.6, 9000], [78, 9000]], 1.4, -.04, 54)

# ==== 0-18 on the comb
colony(0, 20.6, [[0, -13], [1.35, -12], [2.9, -9.5], [4.2, -5], [5.2, -3.5], [6, -4], [7.8, -4.5], [12, -4], [15.5, -3.5], [17.0, -5], [18.2, -8.5], [19.6, -13], [20.6, -18]],
    [[0, 260], [1.3, 300], [1.5, 480], [2.9, 900], [3.6, 1800], [4.3, 21000], [20.6, 21000]], .3, z=1.4)
colony(19.2, 24.6, [[19.2, -18], [21, -17], [23.4, -16.5], [24.6, -30]], [[19.2, 6000]], 1.2, 1.4, 1.)
for q in ((1.95, "soft1", -.2, .3, -11, 420, .95), (5.55, "pass_", -.7, .8, -2.5, 2600, 1.), (9.35, "soft2", .6, -.3, -7, 1700, .96), (11.75, "near1", -.5, .6, -5, 2200, 1.03), (14.75, "soft3", .8, -.6, -4.5, 2400, 1.), (16.95, "pass_", .6, -.75, -3.5, 2500, 1.06)): single(*q)
for i, t in enumerate(H["BITE0"]): bite(t, [-15, -17, -9, -14, -12, -15, -10][i], [-.1, .15, 0, -.2, .2, -.1, .05][i])
crumbs(1.36, 1.8, 5, -16); crumbs(2.9, 3.3, 5, -17); crumbs(H["PUSH0"], H["FREE0"], 16, -14, .8)
for k, t in enumerate(np.arange(H["PUSH0"], H["FREE0"], .31)): swish("feet", t, .34, -17 + 2 * (k % 2), 500, 3800, -.5 * (-1) ** k, .3 * (-1) ** k, k)
step(H["FOOT0L"], -9, -.45, .8); step(H["FOOT0R"], -9, .45, .8); swish("feet", H["HEAD0"] - .12, .5, -13, 300, 5000, 0, 0, 40, .3)
for t in (6.15, 6.42, 6.6): step(t, -19, .3 - (t - 6) * .3)
for i, t in enumerate(H["TOUCH1"] + np.cumsum(R.uniform(.09, .17, 8))): step(t, -21 - .6 * i, .25 * (-1) ** i, 1.5)
def drink(t0, t1, gap, g, pan=0.):
    t = t0
    while t < t1: add("nectar", soft(pick("sip", sips), R.uniform(.6, .75), 1000, .04), t, g - 10 + R.uniform(-3, 1) - 3 * (t > t1 - .6), pan + R.uniform(-.12, .12)); t += gap * R.uniform(.82, 1.2)
drink(H["FEED1A"] + .1, H["FEED1B"] - .15, .8, -17, .08); step(H["PART1"], -19, .2, 1.4); swish("feet", 11.35, .5, -20, 400, 3500, .1, .6, 41)
for k, t in enumerate(12.1 + np.cumsum(R.uniform(.5, .85, 8))): swish("feet", t, .55, -21 + R.uniform(-3, 1), 220, 1500, .35 * (-1) ** k, -.2 * (-1) ** k, 700 + k, .45)   # walking: cloth-soft shuffle, not counted steps
for k, (t, s) in enumerate(zip(H["PASS2"], H["SIDE2"])):
    swish("feet", t - .28, .55, -14, 500, 4500, .1 * s, .85 * s, 50 + k)
    for q in range(4): step(t - .2 + .11 * q, -18, s * (.3 + .17 * q), 1.1)

# ==== outdoors
bed("meadow", meadow, H["GLOW2"], 57.0, [[13.5, -34], [15.5, -20], [17, -11], [18.6, -4.5], [19.5, -4], [20.8, -7], [22.8, -7], [24, -2.5], [29, -1.5], [38.4, -1.5], [39.8, -8], [44.3, -7.5], [46, -9], [50, -12], [54.8, -8.5], [56.2, -5], [57, -20]],
    [[13.5, 1500], [15.5, 5000], [17.4, 14000], [19.6, 14000], [20.8, 4200], [22.8, 4600], [24, 16000], [38.6, 16000], [40, 3600], [44.4, 5000], [46.5, 8000], [50.2, 4200], [54.9, 6000], [56, 12000]], off=.4, z=.9, wide=1.25, seed=5)
bed("meadow", meadow, 55.6, 64.6, [[55.6, -18], [56.7, -4], [61, -4], [63.2, -7], [64.6, -26]], [[55.6, 9000], [63, 9000], [64.6, 6000]], off=8.6, a=.8, z=.5, wide=1.25, seed=6, flip=True)
def wind(t0, t1, gain, seed, lo=120, hi=1100, z=.6):
    n = int((t1 - t0) * SR); g = curve(gain, n, t0); s = lp(shaped(n, lo, hi, seed), 700, 1); sw = np.stack([slow_noise(n, .4, seed + 1), slow_noise(n, .4, seed + 2)], 1) * 2.2; add("air", fade(s * db(sw), .7, z), t0, g - (5 if grass is not None else 0))
    if grass is not None:
        p = ((seed % 17) * SR + np.arange(n)) % (2 * (len(grass) - 1)); p = np.where(p > len(grass) - 1, 2 * (len(grass) - 1) - p, p); add("air", fade(read_at(lp(grass, 6500, 1), p) * db(sw * .6), .7, z), t0, g + 2)
wind(17.2, 45.6, [[17.2, -28], [18.4, -14], [20.6, -17], [23.4, -14], [24.6, -10], [29, -8], [34, -6.5], [38.2, -6], [39.8, -14], [44.4, -17], [45.6, -24]], 900)
wind(45, 56.6, [[45, -21], [50, -20], [55, -17], [56.6, -13]], 910); wind(55.4, 64.4, [[55.4, -24], [56.4, -10], [60, -8], [62.5, -11], [63.6, -18], [64.4, -34]], 921, z=.5)

# shot 3: slow wing deployment and launch. Stroke rate is exactly what the picture shows
def slowair(t0, t1, sp, zero, eff, seed, g, depth=.20):                    # loudest in mid-downstroke, a quarter beat after each whole number
    n = int((t1 - t0) * SR); t = t0 + np.arange(n) / SR; f = heard(sp, t); ph = beats(sp, t, zero) - .25; e = curve(eff, n, t0); s = lp(shaped(n, 90, 900, seed), 480, 1)
    k = depth * np.clip((14 - f) / 8, 0, 1); pulse = 1 - k * (.5 - .5 * np.cos(2 * np.pi * ph)); lean = .12 * np.sin(2 * np.pi * ph) * k / max(depth, .01)
    y = s * (pulse * e)[:, None]; y[:, 0] *= 1 - lean; y[:, 1] *= 1 + lean; add("wing", fade(y, .5, .6), t0, g)
def hum(src, off, t0, t1, gain, a, z, rate=1., cut=900, pan=0.):
    n = int((t1 - t0) * SR); x = lp(mono(varispeed(src, rate * (1 + .006 * slow_noise(n, 1.1, int(t0 * 10)))  , off)), cut, 1); y = np.stack([x * np.cos((1 + pan) * np.pi / 4), x * np.sin((1 + pan) * np.pi / 4)], 1) * 1.35; add("wing", fade(room(y, 18, 3500, 6, .2), a, z), t0, curve(gain, n, t0))
for q, k in ((-.2, 0), (.2, .09)): step(F["ANT3"] + k, -21, q, 1.6)
for k, t in enumerate((18.75, 19.02, 19.3)): step(t, -19, .12 * (-1) ** k, .75)
U, S = F["SPREAD3A"], F["SPREAD3B"]
swish("wing", U, S - U + .1, -13, 260, 2600, -.3, .4, 60, .7); swish("wing", U + .12, .6, -16, 1800, 7000, .3, -.4, 61, .6)
for k in range(8): step(U + .06 + .08 * k + R.uniform(0, .03), -24, R.uniform(-.5, .5), 1.7)
slowair(F["BEAT3"] - .3, 24.3, "speed3", F["BEAT3"], [[F["BEAT3"], .3], [F["BEAT3FULL"], 1], [23.3, .9], [24.3, .2]], 70, -10)
for k, q in enumerate((-.3, .3, -.1)): step(F["LIFT3"] - .16 + .08 * k, -13, q, .55)
swish("air", F["LIFT3"] - .1, 1.5, -11, 180, 2000, -.2, .1, 62, .5); swish("air", F["TURN3A"], F["TURN3B"] - F["TURN3A"], -15, 160, 1500, .35, -.45, 59, .5)
fore = norm(raw["bee_takeoff_pass"][int(2.2 * SR):int(6.2 * SR)])
def other(t0, off, n_s, side, dist, g): n = int(n_s * SR); add("pass", fade(spatial(mono(varispeed(fore, np.full(n, R.uniform(.96, 1.04)), off)), curve(side, n), curve(dist, n), ref=.4), .15, .3), t0, g)
other(18.0, .1, 2.0, [[0, .2], [2, 1]], [[0, .25], [2, 2.2]], -13); other(24.5, .4, 2.6, [[0, -1], [2.6, .5]], [[0, 1.6], [1.4, .5], [2.6, 1.8]], -13); other(61.0, .3, 2.3, [[0, 1], [2.3, -.1]], [[0, 1.8], [1.7, .35], [2.3, .3]], -12)

# her own wings in real-time flight: pitch and effort follow the true path
def flight(src, P, t0, t1, gain, seed, off, base=1., heavy=0., a=.25, z=.3, tail=None):
    n = int((t1 - t0) * SR); q = lambda v: P.at(v, n, t0); turn, climb, spd = q(P.turn), q(P.climb), q(P.speed)
    rate = base * (1 + .010 * np.clip(climb / .15, -1, 1) + .006 * np.clip(np.abs(turn), 0, 2) / 2 + .004 * slow_noise(n, 1.2, seed))
    if tail is not None: rate = rate * curve(tail, n, t0)
    x = mono(varispeed(src, rate, off)); x = shelf(x, 420, heavy) if heavy else x; eff = 1.6 * np.clip(climb / .15, -1, 1) + .8 * np.clip(np.abs(turn), 0, 2) / 2 + .7 * slow_noise(n, 1.6, seed + 1)
    tt = t0 + np.arange(n) / SR; k4 = np.clip((29.75 - tt) / 2.6, 0, 1) if P is P5 else 0.; pan = np.clip(.17 * lp(turn, 3) * (1 - k4) + 2. * q(P.v[:, 0]) * k4, -.34, .34); d = 3 * slow_noise(n, .8, seed + 2); c = .72 * lp(x, 1500) + .62 * (x - lp(x, 1500)); L_, R_ = c + .4 * read_at(x, np.arange(n) - 9 - d), c + .4 * read_at(x, np.arange(n) - 15. + d)
    y = np.stack([L_ * np.cos((1 + pan) * np.pi / 4), R_ * np.sin((1 + pan) * np.pi / 4)], 1) * 1.35
    return y, fade, eff + curve(gain, n, t0), (a, z), t0
def fly(*k, water=False, **kw):
    y, f, g, (a, z), t0 = flight(*k, **kw); y = room(y, 14, 6000, 5, .16)
    if water:                                                              # reflection off the pond, delay from the true height
        n = len(y); hgt = P5.at(P5.p[:, 1] - WATER_Y, n, t0) / 1000; zz = P5.at(P5.p[:, 2], n, t0); w = np.clip((zz - WATER_Z0) / 120, 0, 1) * np.clip((WATER_Z1 - zz) / 120, 0, 1)
        y = y + read_at(y, np.arange(n) - 2 * hgt / 343 * SR) * (.3 * w)[:, None]
    add("wing", f(y, a, z), t0, g)
fly(flyB, P5, 23.3, 39.9, [[23.3, -30], [24.2, -13], [26, -11.5], [29, -11], [31, -10], [34, -10], [36.2, -8.5], [38.2, -8], [39.0, -13], [39.9, -34]], 80, .3, a=.7, z=.8, water=True)
n = int(5.6 * SR); zz = P5.at(P5.p[:, 2], n, 23.6) / 1000; hv = mono(hive[int(9 * SR):int(9 * SR) + n]); lat = -P5.at(P5.p[:, 0], n, 23.6) / 1000 / np.maximum(zz, .12) * .5; lat = np.clip(lat + .9 * curve([[F['BANK4A'], 0], [F['BANK4B'], 1]], n, 23.6), -1, 1)
add("hive", fade(spatial(hv, lat, zz, ref=.12, near=.1), .4, .6), 23.6, -8)     # the comb shrinking as she backs away
for spd, L_ in ((.4, PASS5), (.33, PASS9)):
    for t, s, d in L_:
        g = -2.5 - 60 * (d - .062); passby(t, s, d, g, .75, gust, R.uniform(2.1, 3.1), spd); swish("air", t - .2, .5, g - 6, 2200, 9000, .15 * s, .95 * s, int(t * 10), .45)
        for q in range(4): step(t - .06 + .04 * q, g - 14, s * (.5 + .1 * q), 1.5)
tb = F["BRANCH5"]; passby(tb, .1, .09, -4, .9, gust, 2.4); swish("air", tb - .3, .65, -10, 900, 5000, -.5, .5, 63, .5)
ov = P5.t[(P5.p[:, 2] > WATER_Z0) & (P5.p[:, 2] < WATER_Z1)]; w0, w1 = F["POND5A"], F["POND5B"]
bed("water", water, w0 - .35, w1 + .5, [[w0 - .35, -26], [w0 + .25, -7], [35.5, -4], [w1 - .2, -7], [w1 + .5, -28]], off=2.9, a=.45, z=.5, wide=1., seed=8); bed("water", water, w0 - .1, w1 + .2, [[w0, -14], [35.4, -8], [w1 + .2, -20]], off=.35, a=.5, z=.5, wide=1.1, seed=9, flip=True)
swish("air", w1 - .15, 2.4, -11, 220, 3200, 0, .15, 64, .45)                       # climb out
# shot 6: time slows, then the daisy takes her weight
slowair(38.8, 45.0, "speed6", 44.40, [[38.8, .3], [39.8, .9], [43.4, .8], [44.4, .7], [45, 0]], 90, -11)
for k in range(6): step(F["LEGS6A"] + .42 * k, -23, .3 * (-1) ** k, 1.2)
swish("air", 38.95, 1.1, -11, 120, 1400, .1, -.1, 65, .25); T = B["TOUCHDOWN"]
step(T, -14, -.1, .5); step(FEET6["others"], -17, .12, .55)
swish("feet", T, .62, -12, 150, 1500, -.15, .15, 66, (FEET6["lowest"] - T) / .62); swish("feet", FEET6["lowest"] + .02, .85, -18, 300, 2600, .3, -.25, 67, (FEET6["highest"] - FEET6["lowest"]) / .85); swish("wing", T + .25, .75, -21, 900, 4200, .3, -.1, 68, .4)
# shots 7-8: macro, half speed
for k, (up, dn) in enumerate(STEP7): swish("feet", up, dn - up + .12, -20, 300, 2000, -.2 * (-1) ** k, .2 * (-1) ** k, 74 + k, .75); step(dn, -16.5, .2 * (-1) ** k, .6)
for k, (t, l, g, lo, hi) in enumerate([(GB[0], .42, -13, 600, 4200), (GB[0] + .5 * GB[1], .42, -13.5, 600, 4200), (GB[0] + GB[1], .8, -15, 400, 3000), (GB[0] + 2 * GB[1], .7, -14, 350, 2600), (GB[0] + 3 * GB[1], .42, -14, 600, 4200), (GB[0] + 3.5 * GB[1], .3, -17, 600, 4200)]):
    s = (-1) ** k; swish("feet", t, l, g, lo, hi, -.35 * s, .3 * s, 100 + k, .4); step(t + .03, -20, -.3 * s, .65); step(t + l * .8, -23, .3 * s, .8)
for t in puffs:
    swish("feet", t - .02, .3, -19, 350, 2200, 0, 0, int(t * 7), .2)
swish("feet", t + .03, .6, -23, 900, 3600, -.3, .35, int(t * 13), .25)
swish("nectar", B["SIP_OUT"], .65, -20, 500, 2600, -.1, .1, 140, .7)
for k, t in enumerate(laps): add("nectar", soft(pick("sip", sips), R.uniform(.5, .62), 900, .05), t - .03, -25 + R.uniform(-3, 1) - 5 * (k % 2), .12 * (-1) ** k); swish("feet", t, .3, -26, 300, 1800, -.1, .1, 150 + k, .4)
swish("nectar", B["SIP_IN"], .42, -19, 600, 3400, .1, -.1, 170, .4)
W = B["WINGS_ON"]; hum(flyC, 3., W, 56.5, [[W, -26], [55.3, -17], [55.9, -12.5], [56.5, -16]], .5, .5, rate=.97, cut=600)
swish("feet", B["LIFTOFF"], .75, -15, 180, 1900, .2, -.2, 171, (OFF8["hind"] - B["LIFTOFF"]) / .75); step(OFF8["front"], -17.5, .1, .6); step(OFF8["hind"], -17, -.12, .5)
for k in range(2): swish("feet", OFF8["hind"] + .04 + .74 * k, .7, -20 - 5 * k, 300, 2400, -.25 * (-1) ** k, .3 * (-1) ** k, 172 + k, .5)   # the freed flower nods at 1.35 Hz
# shot 9: loaded and heading home
fly(flyA, P9, 55.6, 64.0, [[55.6, -24], [56.6, -12], [59.5, -9.5], [62, -9.5], [63.2, -12], [63.6, -17], [64.0, -36]], 85, .2, base=.905, heavy=2., a=.5, z=.3)
n = int(5 * SR); zz = P9.at(P9.p[:, 2], n, 59.1) / 1000; add("hive", fade(spatial(mono(hive[int(15 * SR):int(15 * SR) + n]), 0., zz, ref=.12, near=.06), .8, .1), 59.1, -7)
for q, k in ((-.3, 0), (.25, .04), (0, .1)): step(F["LAND9"] + k, -9, q, .75)
for k in range(2): step(63.74 + .13 * k, -16, .2 * (-1) ** k)

# ==== 64-78 back on the comb, dusk, the next bee
colony(63.2, 78, [[63.2, -20], [64.2, -5], [65.5, -4.5], [67.9, -4.5], [68.6, -6], [69.6, -10.5], [72.6, -13], [73.9, -12.5], [74.15, -10.5], [74.6, -9.5], [75.3, -7.5], [76.6, -4], [77.3, -4], [78, -8]],
    [[63.2, 9000], [64.2, 21000], [68.6, 21000], [69.6, 6000], [73.8, 4000], [74.15, 420], [74.6, 700], [75.2, 1800], [76.5, 21000], [78, 21000]], 5.1, .7, .05)
for q in ((65.25, "pass_", .7, -.7, -3, 2500, .97), (67.45, "near2", -.6, .3, -7, 1800, .98), (70.45, "soft3", -.7, .2, -9, 1500, .92), (73.0, "soft1", .5, -.2, -14, 1200, .9), (76.75, "pass_", -.65, .7, -4, 2500, 1.03)): single(*q)
for k, t in enumerate((64.15, 64.4, 64.65, H["STOP10"])): step(t, -17, .3 * (-1) ** k, .85)
for i in range(5): step(H["TOUCH10"] + .1 * i, -21, .2 * (-1) ** i, 1.5)
drink(H["FEED10A"] + .08, H["FEED10B"] - .1, .8, -17, -.05); swish("feet", H["TURN10"], .6, -18, 400, 3400, 0, -.7, 180)
bed("dusk", dusk, 68.4, 75.4, [[68.4, -30], [69.7, -8], [72.6, -6], [73.7, -7.5], [74.7, -24], [75.2, -40]], None, off=1.5, a=.6, z=.5, wide=.8, seed=12); wind(68.9, 74.4, [[68.9, -30], [70, -23], [72.6, -21.5], [73.8, -24], [74.3, -40]], 930)
for k, t in enumerate(H["STEP11"]): step(t, -13.5 - 1.5 * k, .2 * (-1) ** k, .78 - .03 * k); step(t + .09, -18 - 1.5 * k, -.2 * (-1) ** k, .85)
for t, e, l in zip(H["FLICK11"], (.55, .32), (.24, .17)):
    hum(flyC, 8. + e, t - .04, t + l + .08, [[t, -17 + 8 * e]], .09, .13, rate=.8, cut=700)
swish("feet", 72.2, .7, -23, 200, 1600, 0, 0, 181, .3)
for i, t in enumerate(H["BITE12"]): bite(t, [-12, -7.5, -9][i], [.1, 0, -.15][i])
crumbs(H["CAP12"], 74.95, 5, -16); crumbs(H["HEAD12A"], H["HEAD12B"], 12, -16, .6)
for k, t in enumerate(np.arange(H["HEAD12A"], H["HEAD12B"], .36)): swish("feet", t, .38, -18, 500, 3800, -.4 * (-1) ** k, .3 * (-1) ** k, 190 + k)
step(H["FOOT12"], -10, .3, .8)
for t in H["ANT12"] + np.array([0, .14]): step(t, -20, .1, 1.5)
for t in (76.95, 77.2, 77.55): step(t, -21, R.uniform(-.3, .3), 1.5)

# ==== balance and master
for k in "raw extra hive meadow day dusk far b_ birds_far leaves grass gust water fore flyA flyB flyC hv wax feet sips".split(): globals().pop(k, None)     # free the takes before mastering
TRIM = dict(hive=-.7, wax=-4, feet=-2, wing=0, **{"pass": 0}, air=0, meadow=0, water=-6, nectar=-6, dusk=0, wood=0); TRIM.update(json.loads(sys.argv[2]) if len(sys.argv) > 2 else {})
for k in ("wax", "feet", "nectar"):                                       # close and in the open: a breath of scatter, no box, no hard edges
    b = room(lp(bus[k], 2200 if k == "wax" else 2600, 1), 16, 3000, 7, .10); f_ = np.sqrt(np.maximum(uniform_filter1d((b ** 2).mean(1), int(.006 * SR)), 0)); s_ = np.sqrt(np.maximum(uniform_filter1d((b ** 2).mean(1), int(.16 * SR)), 0)); bus[k] = b * uniform_filter1d(np.minimum(1, 1.5 * s_ / np.maximum(f_, 1e-6)), int(.004 * SR))[:, None]
mixd = np.zeros((N, 2))
for k in bus: mixd += bus[k] * db(TRIM[k])
mixd = hp(mixd, 32)
arc = curve([[0, 1.5], [6, 0], [18, 0], [24, 0], [29.5, 1], [38.4, 1.5], [40, .5], [45, 2], [54.7, 2.5], [56.6, .5], [63.4, .5], [64.4, 0], [69.7, 1.5], [73.8, 1.5], [78, 1]], N); mixd *= db(arc)[:, None]
mixd *= curve([[0, 0], [.25, 1], [77.35, 1], [77.98, 0]], N)[:, None]
CEIL = -2.6
for _ in range(3): mixd *= db(-19 - lufs(limit(mixd, CEIL)[0]))
y, gr = limit(mixd, CEIL); tag = sys.argv[1] if len(sys.argv) > 1 else "v1"; OUT = os.environ.get("BEE_OUT", f"{HERE}/out"); os.makedirs(OUT, exist_ok=True); p = f"{OUT}/bee_mix_{tag}"
y += np.random.default_rng(1).triangular(-1, 0, 1, y.shape) / 2 ** 23 * .5
sf.write(p + ".wav", y, SR, subtype="PCM_24"); subprocess.run(["ffmpeg", "-v", "error", "-y", "-i", p + ".wav", "-b:a", "256k", p + ".mp3"], check=True)
print(f"{p}: {lufs(y):.2f} LUFS, {true_peak(y):.2f} dBTP, deepest limiting {gr:.1f} dB"); np.save(f"{SCRATCH}/contacts_{tag}.npy", sum(bus[k] * db(TRIM[k]) for k in ("wax", "feet", "nectar")).astype(np.float32)); np.savez_compressed(f"{SCRATCH}/stems_env_{tag}.npz", **{k: np.sqrt((bus[k][:N // 4800 * 4800] ** 2).mean(1).reshape(-1, 4800).mean(1)) * db(TRIM[k]) for k in bus})
