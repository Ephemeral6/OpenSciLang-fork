"""Independent 4-window check: same two-height w coherence, same S_eta,
different eta-w phase pairing -> different Eq. (9) share gamma^2_{eta,w15}.
Pure tones at f0 = 0.125 Hz; fs = 8 Hz; 4 non-overlapping boxcar windows
of 64 samples (8 s), so f0 is exactly FFT bin 1 of each window."""
import numpy as np
from scipy import signal

fs, nper, K, f0 = 8.0, 64, 4, 0.125
t = np.arange(nper) / fs
rng = np.random.default_rng(0)

theta = rng.uniform(0, 2 * np.pi, K)          # wind phase per window
amp15 = np.full(K, 0.5)                       # m/s, same in every window
delta = np.arccos(np.sqrt(0.96))              # |mean e^{i chi}| = sqrt(0.96)
chi = np.array([delta, -delta, delta, -delta])  # 15 m -> 20 m phase offsets
alpha = np.arccos(0.2)                         # |sum e^{i psi}| = 2.4 -> 0.36
psi_A = np.array([0.0, 0.0, alpha, -alpha])
psi_B = np.array([0.0, np.pi / 2, np.pi, 3 * np.pi / 2])
psi_C = np.zeros(K)                            # positive control: gamma^2 = 1
eta_amp = 0.4                                  # m, same in every window


def build(psi):
    w15 = np.concatenate([amp15[k] * np.cos(2 * np.pi * f0 * t + theta[k]) for k in range(K)])
    w20 = np.concatenate([amp15[k] * np.cos(2 * np.pi * f0 * t + theta[k] + chi[k]) for k in range(K)])
    eta = np.concatenate([eta_amp * np.cos(2 * np.pi * f0 * t + theta[k] + psi[k]) for k in range(K)])
    return w15, w20, eta


def own(x, y):
    """Averaged cross-spectrum at bin 1 from own FFTs, one-sided scaling."""
    X = np.fft.rfft(x.reshape(K, nper), axis=1)[:, 1]
    Y = np.fft.rfft(y.reshape(K, nper), axis=1)[:, 1]
    return np.mean(np.conj(X) * Y) * 2 / (fs * nper)


def coh2_own(x, y):
    return abs(own(x, y)) ** 2 / (own(x, x).real * own(y, y).real)


def coh2_scipy(x, y):
    f, c = signal.coherence(x, y, fs=fs, window="boxcar", nperseg=nper, noverlap=0, detrend=False)
    return f, c


for name, psi in [("A", psi_A), ("B", psi_B), ("C(control)", psi_C)]:
    w15, w20, eta = build(psi)
    f, c12 = coh2_scipy(w15, w20)
    _, ce = coh2_scipy(eta, w15)
    i = int(np.argmin(abs(f - f0)))
    S15 = own(w15, w15).real
    Seta = own(eta, eta).real
    g2 = coh2_own(eta, w15)
    print(f"case {name}: f={f[i]:.3f} Hz  coh2(w15,w20) own={coh2_own(w15, w20):.6f} scipy={c12[i]:.6f}"
          f"  S_eta={Seta:.6f} m^2/Hz  S_w15={S15:.6f}  coh2(eta,w15) own={g2:.6f} scipy={ce[i]:.6f}"
          f"  Eq9 wave share={g2:.4f}  E_ww~={g2 * S15:.6f}  E_w'w'={(1 - g2) * S15:.6f}")

# negative control: independent white noise eta, many windows
n = rng.standard_normal(nper * 400)
m = rng.standard_normal(nper * 400)
f, c = signal.coherence(n, m, fs=fs, window="boxcar", nperseg=nper, noverlap=0)
print(f"neg control (400 windows white noise): mean coh2 = {c[1:-1].mean():.4f} (expect ~1/400=0.0025)")

# 3x3 coherence matrix PSD check: with |c12|^2 = 0.96, any |c_eta1| in [0,1] is admissible
c12 = np.sqrt(0.96)
for a in [0.0, 0.6, 1.0]:
    M = np.array([[1, a, a * c12], [a, 1, c12], [a * c12, c12, 1]])
    print(f"|c_eta,15|^2={a**2:.2f}: min eigenvalue of [eta,w15,w20] coherence matrix = {np.linalg.eigvalsh(M).min():.4f}")


# --- Recompute the record's integer example with my own code (written after comparison) ---
from fractions import Fraction as Fr
X, Y = (7, -1, 1, -7), (7, 1, -1, -7)          # 0.01 m/s, per-window real coefficients
A, B = (1, 1, -1, -1), (1, -1, -1, 1)          # 0.1 m
df = Fr(1, 32)
def Sx(u, v, su, sv):
    return sum(Fr(a, su) * Fr(b, sv) for a, b in zip(u, v)) / 4 / df
Sxx, Syy, Sxy = Sx(X, X, 100, 100), Sx(Y, Y, 100, 100), Sx(X, Y, 100, 100)
assert Sxx == Syy and Sxy / Sxx == Fr(96, 100)   # Eq. (12) gamma = |Sxy|/sqrt(Sxx*Syy)
print("record example exact: Sxx", Sxx, "Syy", Syy, "Sxy", Sxy, "gamma(Eq.12)=", Sxy / Sxx, "gamma^2=", Sxy**2 / (Sxx * Syy))
for nm, H in (("A", A), ("B", B)):
    See = Sx(H, H, 10, 10)
    for lab, W in (("15m", X), ("20m", Y)):
        c2 = Sx(W, H, 100, 10) ** 2 / (Sx(W, W, 100, 100) * See)
        print(f"  {nm} {lab}: S_eta={See} C2={c2} wave={c2 * Sx(W, W, 100, 100)} resid={(1 - c2) * Sx(W, W, 100, 100)}")
print("  two-point substitution for 15 m: gamma^2*Sxx =", float(Sxy**2 / (Sxx * Syy) * Sxx))

# time-series realisation of the record's example: 25 Hz, 4 x 800-sample boxcar windows, bin 4
fs2, N2 = 25.0, 800
n2 = np.arange(N2)
def series(c, scale):
    return np.concatenate([np.sqrt(2) * (ci * scale) * np.cos(2 * np.pi * 4 * n2 / N2) for ci in c])
x, y = series(X, 0.01), series(Y, 0.01)
for nm, H in (("A", A), ("B", B)):
    h = series(H, 0.1)
    f, cxy = signal.coherence(x, y, fs=fs2, window="boxcar", nperseg=N2, noverlap=0, detrend=False)
    _, cxh = signal.coherence(x, h, fs=fs2, window="boxcar", nperseg=N2, noverlap=0, detrend=False)
    _, Pxx = signal.welch(x, fs=fs2, window="boxcar", nperseg=N2, noverlap=0, detrend=False)
    _, Phh = signal.welch(h, fs=fs2, window="boxcar", nperseg=N2, noverlap=0, detrend=False)
    print(f"  scipy {nm}: f={f[4]:.4f} Hz coh2(x,y)={cxy[4]:.6f} Sxx={Pxx[4]:.6f} S_eta={Phh[4]:.6f} coh2(x,eta)={cxh[4]:.6f}")
