"""python3 qa.py out/x.wav: loudness, true peak, clicks, repeats, per-shot table, spectrogram. Independent of mix.py's master stage."""
import sys, subprocess, re, os
import soundfile as sf
from dsp import *
from scipy.ndimage import median_filter
p = sys.argv[1]; x, sr = sf.read(p); i = sf.info(p); print(i.subtype, sr, x.shape, f"{len(x)/sr:.3f}s DC {x.mean(0)}")
o = subprocess.run(["ffmpeg", "-hide_banner", "-nostats", "-i", p, "-af", "ebur128=peak=true", "-f", "null", "-"], capture_output=True, text=True).stderr
print("ffmpeg:", re.findall(r"I:\s+(-?[\d.]+) LUFS", o)[-1], "LUFS, TP", re.findall(r"Peak:\s+(-?[\d.]+) dBFS", o)[-1], "LRA", re.findall(r"LRA:\s+(-?[\d.]+)", o)[-1], "| 8x TP", round(true_peak(x), 2))
E_ = [0, 6, 12, 18, 24, 29, 39, 45, 50, 56, 64, 69, 74, 78]
for k, (a, b) in enumerate(zip(E_, E_[1:])):
    s = x[a*SR:b*SR]; m = L(blocks(s)); c = np.corrcoef(s.T)[0, 1]; bal = 20*np.log10(rms(s[:, 1])/rms(s[:, 0]))
    P = np.abs(np.fft.rfft(s.mean(1)))**2; f = np.fft.rfftfreq(len(s), 1/SR); cen = 2**(np.sum(P[1:]*np.log2(f[1:]))/P[1:].sum())
    print(f"shot {k:2d} {a:2d}-{b:2d}s  {lufs(s):6.1f} LUFS  loudest {m.max():6.1f} quietest {m.min():6.1f}  peak {20*np.log10(abs(s).max()):6.1f}  corr {c:.2f}  R-L {bal:+.1f} dB  centroid {cen:.0f} Hz")
d = np.abs(np.diff(hp(x, 6000), 2, axis=0)).max(1); r = np.sqrt(np.maximum(uniform_filter1d(d*d, 2400), 0)); q = d/(r+1e-6); k = np.flatnonzero((q > 14) & (d > .004)); k = k[np.r_[True, np.diff(k) > 480]] if len(k) else k
print("click suspects:", [round(v/SR, 3) for v in k][:40])
st = [i for i in range(1, len(x)) if False]; print("digital silence runs >20ms:", int((uniform_filter1d((np.abs(x).max(1) < 1e-6).astype(float), 960) > .999).sum()))
for a, b in ((24, 39), (56, 63.5)):                                          # does the envelope of the flight repeat?
    s = x[int(a*SR):int(b*SR)].mean(1); e = np.log(np.sqrt(np.maximum(uniform_filter1d(s*s, 960), 1e-12)))[::480]; e = e - uniform_filter1d(e, 200); A = np.correlate(e, e, "full")[len(e)-1:]; A /= A[0]
    print(f"flight {a}-{b}: strongest repeat beyond 0.5 s = {A[50:len(A)//2].max():.2f} (a loop would be near 1)")
h = hp(x.mean(1), 1500); e = np.sqrt(np.maximum(uniform_filter1d(h*h, 96), 1e-14))[::48]; bg = np.sqrt(np.maximum(uniform_filter1d(h*h, 12000), 1e-14))[::48]; T = 20*np.log10(e/bg)
tick = np.flatnonzero((T > 7) & (np.r_[np.zeros(6), T[6:]-T[:-6]] > 7)); tick = tick[np.r_[True, np.diff(tick) > 25]] if len(tick) else tick
print("sharp ticks per second by shot:", " ".join(f"{((tick>=a*1000)&(tick<b*1000)).sum()/(b-a):.1f}" for a, b in zip(E_, E_[1:])))
j = x.mean(1); lv = np.array([10*np.log10(np.mean(j[i:i+4800]**2)+1e-12) for i in range(0, len(j)-4800, 4800)]); print("level change across cuts (dB, 0.3 s either side):", " ".join(f"{c}:{lv[c*10:c*10+3].mean()-lv[c*10-3:c*10].mean():+.1f}" for c in E_[1:-1]))
for a, b, n in ((20.6, 23.6, "launch"), (40, 43.8, "approach")):              # chopping: slow-motion level swing at the stroke rate
    s = lp(x[int(a*SR):int(b*SR)].mean(1), 1500); e = np.sqrt(np.maximum(uniform_filter1d(s*s, 2400), 1e-14))[::480]; e = e/uniform_filter1d(e, 100); S = np.abs(np.fft.rfft((e-1)*np.hanning(len(e))))*4/len(e); f = np.fft.rfftfreq(len(e), .01)
    print(f"{n}: envelope swing at 3-6 Hz {100*S[(f>3)&(f<6)].max():.0f}% of level")
for a, b in ((24, 39), (56, 63)):                                            # buzz prominence: harmonics over the bed around them
    s = x[a*SR:b*SR].mean(1); P = np.array([np.abs(np.fft.rfft(s[i:i+16384]*np.hanning(16384)))**2 for i in range(0, len(s)-16384, 8192)]); f = np.fft.rfftfreq(16384, 1/SR); T = 10*np.log10(P[:, (f>180)&(f<1200)].sum(1).mean()/P[:, (f>1200)&(f<9000)].sum(1).mean()); H = P[:, (f>1200)&(f<4000)]; print(f"flight {a}-{b}: hum band over air/bird band {T:+.1f} dB, 1.2-4 kHz tonality (peak/median) {10*np.log10((H.max(1)/np.median(H,1)).mean()):.0f} dB")
scratch = os.environ.get("BEE_SCRATCH", os.path.join(HERE, "out", "work"))
os.makedirs(scratch, exist_ok=True)
subprocess.run(["ffmpeg", "-v", "error", "-y", "-i", p, "-lavfi", "showspectrumpic=s=1800x500:legend=1:scale=log:fscale=log:stop=16000:mode=combined", os.path.join(scratch, os.path.basename(p)[:-4] + ".png")], check=True)
