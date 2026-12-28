"""Independent check for legacy-36f4513e650a (Energies 2021, 14, 3255, Sec. 4.2-4.3, Fig. 12, Table 4).
(1) straight-line (rigid tilt about the base) amplitude ratio between nacelle and laser height;
(2) synthetic test: pure scaling leaves Pearson r and FFT peak frequency unchanged, so neither calibrates amplitude.
"""
import numpy as np

# (1) heights from the paper: hub 128 m (Table 1), tower 57 m + 69 m = 126 m (Table 1),
# laser heights h (Table 4): low wind 115.5 m, strong wind 113.5 m, braking 112.6 m
for name, h in [("low", 115.5), ("strong", 113.5), ("braking", 112.6)]:
    for top in (126.0, 128.0):
        print(f"{name:8s} h={h:6.1f} top={top:5.1f}  top/h={top/h:.4f}  (+{100*(top/h-1):.1f}%)")
# paper text: 10 m difference -> 8.3 %
for top in (126.0, 128.0):
    print(f"10 m below top={top}: top/(top-10)-1 = {100*(top/(top-10)-1):.2f}%, 10/top = {100*10/top:.2f}%")
print("10/120 =", round(100 * 10 / 120, 2), "%")
# Fig. 12 peak heights read by eye from the published image (approx., +-0.0005 m)
peaks = {"x_M": (0.0115, 0.0101), "y_M": (0.0238, 0.0125)}
for k, (v, l) in peaks.items():
    print(f"Fig12 {k}: video/laser peak ratio ~ {v/l:.2f}")

# (2) synthetic scaling test
rng = np.random.default_rng(1)
fs, T = 20.0, 600.0
t = np.arange(0, T, 1 / fs)
s = 0.03 * np.sin(2 * np.pi * 0.2967 * t) + 0.01 * np.sin(2 * np.pi * 0.05 * t + 1.0)
s += 0.005 * rng.standard_normal(t.size)
def peak(x):
    X = np.abs(np.fft.rfft(x - np.median(x))) * 2 / x.size
    f = np.fft.rfftfreq(x.size, 1 / fs)
    m = (f > 0.2) & (f < 0.4)
    i = np.argmax(X[m])
    return f[m][i], X[m][i]
f0, a0 = peak(s)
print(f"reference: peak {f0:.5f} Hz, amp {a0:.5f} m")
for k in (0.5, 0.887, 1.0, 1.128, 1.9, 3.0):
    v = k * s
    r = np.corrcoef(s, v)[0, 1]
    f1, a1 = peak(v)
    print(f"k={k:5.3f}: r={r:.6f}  peak {f1:.5f} Hz  amp ratio {a1/a0:.4f}")
# negative control: different frequency must move the peak
f2, _ = peak(0.03 * np.sin(2 * np.pi * 0.35 * t))
print(f"negative control (0.35 Hz input): peak {f2:.5f} Hz")
# with independent noise, r < 1 but still independent of the true ratio k only through SNR
for k in (1.0, 1.9):
    v = k * s + 0.02 * rng.standard_normal(t.size)
    print(f"k={k} + noise: r={np.corrcoef(s, v)[0,1]:.3f}, amp ratio {peak(v)[1]/a0:.3f}")

# (3) Table 4 geometry: h = d * tan(alpha) (scanner height neglected)
for name, d, a, h in [("low", 127, 42.3, 115.5), ("strong", 127, 41.8, 113.5), ("braking", 155, 36.0, 112.6)]:
    print(f"{name:8s} d*tan(alpha) = {d*np.tan(np.radians(a)):.2f} m (Table 4: {h})")
# height gaps with h = 113.5 m and dh = 5, 10 m (rigid straight-line deflection)
h = 113.5
for dh in (5, 10):
    print(f"dh={dh}: dh/h={100*dh/h:.3f}%  dh/(h+dh)={100*dh/(h+dh):.3f}%")

# (4) paper's preprocessing (subtract median, rolling median of 10 samples) with positive gain + offset,
# and a second component at 0.50 Hz that survives removal of the best least-squares gain.
# numpy rewrite of the target record's synthetic test with the same parameters (not an independent design).
n, fs2 = 400, 20.0
j = np.arange(n)
w6 = 0.1 * np.sin(2 * np.pi * 6 * j / n)     # 0.30 Hz on 20 Hz grid, 20 s
w10 = 0.1 * np.sin(2 * np.pi * 10 * j / n)   # 0.50 Hz
def proc(x):
    x = np.asarray(x) - np.median(x)
    xp = np.concatenate([x[-9:], x])         # periodic padding, causal 10-sample window
    return np.array([np.median(xp[i:i + 10]) for i in range(n)])
def pk(x):
    X = 2 * np.abs(np.fft.rfft(x)) / n
    k = 1 + np.argmax(X[1:n // 2])
    return k * fs2 / n, X[k]
p = proc(w6)
fp, ap = pk(p)
for g in (1.0, 1.25, 3.0):
    q = proc(g * w6 + 0.4)
    fq, aq = pk(q)
    print(f"gain {g}: peak {fq:.2f} Hz, r={np.corrcoef(p, q)[0,1]:.6f}, amp ratio {aq/ap:.6f}")
q = proc(w6 + 0.2 * w10)
G = p @ q / (p @ p)
res = q - G * p
fr, ar = pk(res)
print(f"mixed: main peak {pk(q)[0]:.2f} Hz, r={np.corrcoef(p, q)[0,1]:.5f}, best gain {G:.4f}, residual peak {fr:.2f} Hz amp {ar:.5f} m")
