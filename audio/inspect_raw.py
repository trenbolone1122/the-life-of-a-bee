"""python3 inspect_raw.py name [...]: pitch track, level track, events, spectrum, plus a spectrogram in scratch/."""
import sys, os, subprocess, glob
from dsp import *
os.makedirs(f"{HERE}/scratch", exist_ok=True)
def f0(m, lo=140, hi=330, w=.12, hop=.25):
    out = []
    for a in np.arange(0, len(m) / SR - w, hop):
        s = m[int(a * SR):int((a + w) * SR)]; s = lp(s, 1500) * np.hanning(len(s)); A = np.fft.irfft(np.abs(np.fft.rfft(s, 4 * len(s))) ** 2)
        i, j = int(SR / hi), int(SR / lo); k = i + int(np.argmax(A[i:j])); out.append((SR / k, A[k] / A[0]))
    return np.array(out)
for name in sys.argv[1:]:
    x = load(name)
    if x is None: print(name, "missing"); continue
    m = x.mean(1); sd = (x[:, 0] - x[:, 1]) / 2; lev = [20 * np.log10(rms(m[int(a * SR):int((a + .5) * SR)])) for a in np.arange(0, len(m) / SR - .5, .5)]
    print(f"== {name}: {len(m)/SR:.2f}s lufs {lufs(x):.1f} tp {true_peak(x):.1f} side/mid {20*np.log10(rms(sd)/rms(m)):.1f} dB events {len(grains(x))}")
    print(" level/0.5s:", " ".join(f"{v:.0f}" for v in lev))
    P = np.abs(np.fft.rfft(m)) ** 2; F = np.fft.rfftfreq(len(m), 1 / SR); ed = [35, 100, 200, 400, 800, 1600, 3200, 6400, 12800, 24000]
    print(" bands dB:", " ".join(f"{a}:{10*np.log10(P[(F>=a)&(F<b)].sum()/P.sum()+1e-12):.0f}" for a, b in zip(ed, ed[1:])))
    q = f0(m); print(" f0:", " ".join(f"{a:.0f}" if c > .3 else "-" for a, c in q))
    subprocess.run(["ffmpeg", "-v", "error", "-y", "-i", glob.glob(f"{HERE}/raw/{name}.*")[0], "-lavfi", "showspectrumpic=s=1400x420:legend=1:scale=log:fscale=log:stop=16000", f"{HERE}/scratch/{name}.png"])
