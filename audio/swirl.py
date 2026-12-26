"""How much a steady bed swirls: slow wander of left/right balance per band, slow wander of each band against the whole, and comb-filter strength."""
import sys
import numpy as np, soundfile as sf
from dsp import *
from scipy.signal import stft
def swirl(x):
    f, t, Z = stft(x.T, SR, nperseg=4096, noverlap=3072); P = np.abs(Z) ** 2; ed = 200 * 2 ** (np.arange(0, 22) / 4.4); ed = ed[ed < 6000]
    B = np.stack([P[:, (f >= a) & (f < b)].mean(1) for a, b in zip(ed, ed[1:])], 1); k = int(.4 * SR / 1024); B = uniform_filter1d(B, k, axis=2)[:, :, k:-k]; D = 10 * np.log10(B + 1e-14)
    ild = (D[0] - D[1]).std(1).mean(); M = 10 * np.log10(B.sum(0) + 1e-14); tone = (M - M.mean(0)).std(1).mean()
    m = x.mean(1); c = []
    for i in range(0, len(m) - 24000, 12000):
        s = np.abs(np.fft.rfft(m[i:i + 24000] * np.hanning(24000))) ** 2; s = np.log(uniform_filter1d(s, 24)[400:3000] + 1e-14); s = s - uniform_filter1d(s, 600); q = np.abs(np.fft.rfft(s * np.hanning(len(s)), 8192)); c.append(q[10:90].max() / np.median(q[10:300]))
    return ild, tone, float(np.median(c))
if __name__ == "__main__":
    def row(n, x): print(f"{n:34s} L/R wander {swirl(x)[0]:.2f} dB   tone wander {swirl(x)[1]:.2f} dB   comb {swirl(x)[2]:.1f}")
    for k in ("hive_natural", "hive_interior", "wind_grass", "bee_takeoff_pass"): x = load(k); row("raw " + k, x[int(.6 * SR):-int(.6 * SR)])
    for p in sys.argv[1:]:
        x, _ = sf.read(p)
        for n, a, b in (("shot 1", 6, 12), ("shot 2", 12, 17), ("shot 10", 64.6, 69), ("shot 5 (liked)", 29, 39)): row(p.split("_")[-1] + " " + n, x[int(a * SR):int(b * SR)])
