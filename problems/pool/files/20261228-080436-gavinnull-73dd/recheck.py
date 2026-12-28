# Independent re-implementation (own code) of the items reported in legacy-16e42f99ed8c.
# Inputs from Yalcin et al., WES 11, 299-319 (2026), Sect. 3.1-3.2 and Eqs. (13)-(15).
import numpy as np
from scipy.optimize import brentq
from scipy.signal import welch

ke = 0.7468 / 150.0          # Eq. (14) text: ke = 0.7468/L, L = 150 m (Sect. 3.1)
U = 8.0

def P(f):                     # streamwise vK reference spectrum (record's assumption)
    return (1 + (2 * np.pi * f / (U * ke))**2)**(-5 / 6)

def Ffilt(f, c, n):
    return 1 / (1 + (f / c)**n)

def E(f):
    return 1 / (1 + (f / 0.3)**(2 / 3))

def slope(f, S):              # equal-weight LS of log S on log f with intercept
    x, y = np.log(f), np.log(S)
    x0 = x - x.mean()
    return float((x0 * (y - y.mean())).sum() / (x0 * x0).sum())

print("== 1. deterministic counterexample ==")
f = 80 * np.arange(6, 82) / 4096
print("n_points=%d f_min=%.6f f_max=%.6f" % (f.size, f[0], f[-1]))
sA = slope(f, P(f) * Ffilt(f, 0.2, 2) * E(f))
print("case A slope = %.11f" % sA)
for n in (2.0, 4.0):
    print("case B n=%.0f slope = %.11f" % (n, slope(f, P(f) * Ffilt(f, 0.1, n))))
nstar = brentq(lambda n: slope(f, P(f) * Ffilt(f, 0.1, n)) - sA, 2, 4, xtol=1e-14)
print("n* = %.11f slope_B(n*) = %.11f" % (nstar, slope(f, P(f) * Ffilt(f, 0.1, nstar))))
# is slope_B monotone in n on [2,4]? (uniqueness of n*)
ns = np.linspace(2, 4, 201)
sb = np.array([slope(f, P(f) * Ffilt(f, 0.1, n)) for n in ns])
print("slope_B monotone decreasing in n on [2,4]:", bool(np.all(np.diff(sb) < 0)))
print("two spectra identical? max |log ratio| (after removing mean) = %.4f" %
      np.ptp(np.log(P(f) * Ffilt(f, 0.2, 2) * E(f)) - np.log(P(f) * Ffilt(f, 0.1, nstar))))
for c, n in ((0.1, 2), (0.2, 2), (0.1, 4)):
    print("deterministic P*F(%.1f,%d) slope = %.10f" % (c, n, slope(f, P(f) * Ffilt(f, c, n))))
print("E contribution on 76 linear points = %.6f" % slope(f, E(f)))
fl = np.logspace(np.log10(0.1), np.log10(1.6), 400)
print("E contribution on 400 log-uniform points = %.6f" % slope(fl, E(fl)))
grid = np.arange(2048) * 80 / 4096
print("bins in [0.1,1.6]: %d ; in [0.02,0.1]: %d" %
      (((grid >= 0.1) & (grid <= 1.6)).sum(), ((grid >= 0.02) & (grid <= 0.1)).sum()))

print("== 2. bookkeeping / mapping ==")
Om = 9 * 2 * np.pi / 60
print("BPF = %.4f Hz" % (3 * 9 / 60))
print("lambda at 0.1 Hz = %.1f m = %.2f cells of 10 m; at 1.6 Hz = %.3f m = %.2f cells of 0.625 m"
      % (U / 0.1, U / 0.1 / 10, U / 1.6, U / 1.6 / 0.625))
T = 225 / (9 / 60)
print("225 rev = %.1f s, samples at 80 Hz = %.0f, Nyquist 40 Hz; 1/(2*0.125) = %.1f Hz; 1/(2*0.5) = %.1f Hz"
      % (T, T * 80, 1 / 0.25, 1 / 1.0))
r = 0.4 * 126
for a in (0.0, 0.2, 1 / 3):
    Uc = U * (1 - a)
    ratio = np.hypot(Om * r, Uc) / Uc
    print("a=%.3f Omega*r=%.3f ratio=%.3f 0.1->%.2f 1.6->%.2f Hz; 100 Hz needs f_fix=%.3f Hz lambda=%.3f m; cells at 1.6 Hz on 0.625 m=%.2f"
          % (a, Om * r, ratio, 0.1 * ratio, 1.6 * ratio, 100 / ratio, Uc * ratio / 100, Uc / 1.6 / 0.625))

print("== 3. local log-log slopes (numerical derivative) ==")
def phi22(f):  # Eq. (15) shape, kx = 2 pi f / U
    k = 2 * np.pi * f / U / ke
    return (3 + 8 * k**2) / (1 + k**2)**(11 / 6)
for f0 in (0.00634, 0.02, 0.1, 0.4, 1.6):
    h = 1e-5
    d11 = (np.log(P(f0 * np.exp(h))) - np.log(P(f0 * np.exp(-h)))) / (2 * h)
    d22 = (np.log(phi22(f0 * np.exp(h))) - np.log(phi22(f0 * np.exp(-h)))) / (2 * h)
    print("f=%.5f khat=%.3f slope11=%+.5f slope22=%+.5f" % (f0, 2 * np.pi * f0 / U / ke, d11, d22))

print("== 4. Monte Carlo (own generator: complex Gaussian spectrum, Welch Hann nperseg 4096) ==")
fs, N = 80.0, 120000
fr = np.fft.rfftfreq(N, 1 / fs)
fp = fr.copy(); fp[0] = fr[1]
base = P(fp)
cases = [("vK only", base),
         ("vK*F(0.1,2)", base * Ffilt(fp, 0.1, 2)),
         ("vK*F(0.2,2)", base * Ffilt(fp, 0.2, 2)),
         ("vK*F(0.1,4)", base * Ffilt(fp, 0.1, 4)),
         ("vK*E", base * E(fp)),
         ("vK*E*F(0.2,2)", base * E(fp) * Ffilt(fp, 0.2, 2))]
wins = [(0.02, 0.1), (0.1, 0.4), (0.4, 1.6), (0.1, 1.6)]
rng = np.random.default_rng(777)
R = 40
for name, S in cases:
    for floor in (1e-9, 0.0):
        amp = np.sqrt(S + floor); amp[0] = 0
        res = {w: [] for w in wins}
        for _ in range(R):
            X = amp * (rng.standard_normal(amp.size) + 1j * rng.standard_normal(amp.size)) / np.sqrt(2)
            x = np.fft.irfft(X, n=N)
            ff, Pw = welch(x, fs=fs, nperseg=4096)
            for w in wins:
                m = (ff >= w[0]) & (ff <= w[1])
                res[w].append(np.polyfit(np.log(ff[m]), np.log(Pw[m]), 1)[0])
        print("%-15s floor=%g " % (name, floor) +
              " | ".join("[%g,%g]: %+.3f+-%.3f" % (w[0], w[1], np.mean(res[w]), np.std(res[w], ddof=1)) for w in wins))
