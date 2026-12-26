"""Signal tools for the bee mix. All audio is float64, 48 kHz, shape (n, 2) or (n,)."""
import subprocess, glob, os
import numpy as np
from scipy.signal import butter, sosfilt, sosfiltfilt, fftconvolve, resample_poly, lfilter
from scipy.ndimage import map_coordinates, minimum_filter1d, uniform_filter1d
SR = 48000
HERE = os.path.dirname(os.path.abspath(__file__))
db = lambda x: 10 ** (np.asarray(x, float) / 20)

def load(name):
    hits = [p for e in ("wav", "flac", "mp3", "m4a", "ogg") for p in glob.glob(f"{HERE}/raw/{name}.{e}")]
    if not hits: return None
    raw = subprocess.run(["ffmpeg", "-v", "error", "-i", hits[0], "-f", "f32le", "-ac", "2", "-ar", str(SR), "-"],
                         capture_output=True, check=True).stdout
    x = np.frombuffer(raw, np.float32).reshape(-1, 2).astype(float)
    return hp(x - x.mean(0), 35)

def _sos(k, f, o=2): return butter(o, np.clip(f, 15, SR * .47) / (SR / 2), k, output="sos")
def hp(x, f, o=2): return sosfiltfilt(_sos("high", f, o), x, axis=0)
def lp(x, f, o=2): return sosfiltfilt(_sos("low", f, o), x, axis=0)
def rms(x): return float(np.sqrt(np.mean(np.square(x)) + 1e-20))

def curve(pts, n, t0=0., smooth=True):
    """Breakpoints [[sec, value], ...] in film time -> per-sample curve starting at t0."""
    t = t0 + np.arange(n) / SR; p = np.asarray(pts, float)
    if len(p) == 1: return np.full(n, p[0, 1])
    i = np.clip(np.searchsorted(p[:, 0], t, "right") - 1, 0, len(p) - 2)
    u = np.clip((t - p[i, 0]) / np.maximum(p[i + 1, 0] - p[i, 0], 1e-6), 0, 1)
    if smooth: u = u * u * (3 - 2 * u)
    return p[i, 1] + (p[i + 1, 1] - p[i, 1]) * u

def slow_noise(n, hz, seed, order=2):
    """Unit-variance wandering control signal, for effort and gusts that never repeat."""
    m = int(n / SR * hz * 8) + 64
    r = np.random.default_rng(seed).standard_normal(m)
    r = sosfiltfilt(butter(order, .25, output="sos"), r); r /= r.std() + 1e-9
    return map_coordinates(r, [np.linspace(16, 16 + n / SR * hz * 8, n)], order=3, mode="nearest")

def read_at(x, pos):
    """Read x at fractional sample positions, cubic."""
    if x.ndim == 1: return map_coordinates(x, [pos], order=3, mode="constant")
    return np.stack([map_coordinates(x[:, c], [pos], order=3, mode="constant") for c in range(x.shape[1])], 1)

def varispeed(x, rate, start=0.):
    return read_at(x, start * SR + np.concatenate([[0], np.cumsum(rate[:-1])]))

BANDS = np.array([250, 500, 1000, 2000, 4000, 8000, 21000.])
def open_filter(x, cutoff):
    """Moving low-pass: crossfade between fixed zero-phase filters."""
    k = np.interp(np.log2(np.clip(cutoff, BANDS[0], BANDS[-1])), np.log2(BANDS), np.arange(len(BANDS)))
    out = np.zeros_like(x)
    for i, f in enumerate(BANDS):
        w = np.clip(1 - np.abs(k - i), 0, 1)
        if w.max() <= 0: continue
        y = x if f > 20000 else lp(x, f)
        out += y * (w[:, None] if x.ndim == 2 else w)
    return out

def spatial(mono, side, dist, ref=.15, near=.06, air=9000.):
    """Point source to stereo. side -1 left .. 1 right, dist in metres: level, Doppler, air loss, ear delay and head shadow."""
    n = len(mono); side = np.clip(np.broadcast_to(side, n), -1, 1); d = np.maximum(np.broadcast_to(dist, n), near)
    src = open_filter(mono, np.clip(air / (d / ref) ** .45, 700, 21000)); dark = lp(src, 2200); t = np.arange(n, dtype=float)
    g = (ref / d) ** .8; out = []
    for s in (-1, 1):
        away = np.clip(-s * side, 0, 1); delay = (d - d[0]) / 343 * SR + away * .00055 * SR
        a, b = read_at(src, t - delay), read_at(dark, t - delay)
        out.append((a * (1 - .75 * away) + b * .55 * away) * g * np.cos((1 - s * side) * np.pi / 4) * 1.2)
    return np.stack(out, 1)

def fade(x, a=.005, b=.02):
    x = x.copy(); i, j = max(2, int(a * SR)), max(2, int(b * SR)); i, j = min(i, len(x) // 2), min(j, len(x) // 2)
    w = np.ones(len(x)); w[:i] = .5 - .5 * np.cos(np.pi * np.arange(i) / i); w[-j:] = .5 + .5 * np.cos(np.pi * np.arange(1, j + 1) / j)
    return x * (w[:, None] if x.ndim == 2 else w)

def width(x, w):
    m, s = x.mean(1, keepdims=True), (x[:, :1] - x[:, 1:]) / 2
    return np.concatenate([m + s * w, m - s * w], 1)

def grains(x, floor_db=-32, gap=.07, longest=.6, pre=.006):
    """Cut a foley take into single events at their natural onsets, sorted by time."""
    m = np.abs(x).max(1); e = np.sqrt(uniform_filter1d(m * m, int(.004 * SR))); s = np.sqrt(uniform_filter1d(m * m, int(.06 * SR)))
    r = e / (np.roll(s, int(.04 * SR)) + 10 ** (-60 / 20)); top = np.percentile(e, 99.7); hits, last = [], -1e9
    for i in np.flatnonzero((r > 1.7) & (e > top * 10 ** (floor_db / 20))):
        if i - last > gap * SR: hits.append(i)
        last = i
    out = []
    for k, i in enumerate(hits):
        a = max(0, i - int(pre * SR)); b = min(len(x), i + int(longest * SR), hits[k + 1] - int(.004 * SR) if k + 1 < len(hits) else len(x))
        if b - a > .03 * SR: out.append(fade(x[a:b], .003, min(.12, .5 * (b - a) / SR)))
    return out

def room(x, ms, bright, seed, wet):
    """Short irregular reflections: waxed wood box, or open-air scatter when wet is tiny."""
    n = int(ms / 1000 * SR * 2.2); r = np.random.default_rng(seed); t = np.arange(n) / SR
    ir = r.standard_normal((n, 2)) * np.exp(-6.9 * t / (ms / 1000))[:, None] * (r.random((n, 1)) < .25)
    ir = lp(ir, bright); ir[:int(.0012 * SR)] = 0; ir /= np.sqrt((ir ** 2).sum(0)) + 1e-12
    y = np.stack([fftconvolve(x[:, c], ir[:, c])[:len(x)] for c in (0, 1)], 1)
    return x + y * wet

def wing(freq, effort, seed, breath=.35):
    """One bee from its actual wing phase. Works from separate slow-motion strokes up to 250 Hz flight.
    freq: beats per second as heard, effort 0..1. Returns mono."""
    n = len(freq); r = np.random.default_rng(seed); ph = np.cumsum(freq) / SR
    cyc = ph.astype(int); jit = r.standard_normal(cyc.max() + 3)
    j = np.interp(ph, np.arange(len(jit)), jit); ph = ph + .006 * j; amp = 1 + .07 * j + .05 * slow_noise(n, 9, seed + 1)
    tone = np.zeros(n)
    for h, a in enumerate([1, .82, .5, .36, .27, .2, .15, .11, .085, .065, .05, .038, .03, .022], 1):
        ok = np.clip((9000 - h * freq) / 2000, 0, 1); tone += a * (.55 + .45 * effort * min(1, .4 + .1 * h)) * ok * np.sin(2 * np.pi * (h * ph + .13 * h * h % 1))
    s = np.sin(2 * np.pi * ph); down, up = np.clip(s, 0, 1) ** 2, np.clip(-s, 0, 1) ** 3
    air = r.standard_normal(n); lo, hi = lp(hp(air, 180), 1400), lp(hp(air, 900), 5200)
    puff = lo * down * 1.5 + hi * up * .8
    slow = np.clip((70 - freq) / 50, 0, 1)      # separate strokes are air, not tone
    y = tone * (1 - slow) * .24 + puff * (breath * (1 - slow) + 1.25 * slow) + slow * .22 * lp(tone, 900)
    return y * amp * effort

# ---- loudness, ITU-R BS.1770-4 at 48 kHz
def kweight(x):
    x = lfilter([1.53512485958697, -2.69169618940638, 1.19839281085285], [1, -1.69065929318241, .73248077421585], x, axis=0)
    return lfilter([1, -2, 1], [1, -1.99004745483398, .99007225036621], x, axis=0)
def blocks(x, win=.4, hop=.1):
    p = np.concatenate([[0], np.cumsum((kweight(x) ** 2).sum(1))]); w, h = int(win * SR), int(hop * SR)
    i = np.arange(0, len(x) - w + 1, h); return (p[i + w] - p[i]) / w
L = lambda p: -.691 + 10 * np.log10(np.maximum(p, 1e-12))
def lufs(x):
    p = blocks(x); p = p[L(p) > -70]
    if not len(p): return -99.
    q = p[L(p) > L(p.mean()) - 10]; return float(L(q.mean()))
def peaks8(x, block=5 * SR, pad=256):
    """Highest 8x-oversampled value within each sample, worked out in short blocks to keep memory low."""
    out = np.empty(len(x))
    for i in range(0, len(x), block):
        a, e = max(0, i - pad), min(len(x), i + block + pad); y = np.abs(resample_poly(x[a:e], 8, 1, axis=0)).max(1).reshape(-1, 8).max(1); m = min(block, len(x) - i); out[i:i + m] = y[i - a:i - a + m]
    return out
def true_peak(x): return float(20 * np.log10(peaks8(x).max() + 1e-12))
def limit(x, ceiling, look=.004, rel=.09):
    pk = peaks8(x); w = int(look * SR)
    g = np.minimum(1, db(ceiling) / np.maximum(pk, 1e-9)); g = minimum_filter1d(g, 2 * w + 1)
    r = np.empty_like(g); s, k = 1., 1 - np.exp(-1 / (rel * SR))
    for i, v in enumerate(g): s = v if v < s else s + (v - s) * k; r[i] = s
    return x * uniform_filter1d(r, w | 1)[:, None], float(20 * np.log10(g.min()))
