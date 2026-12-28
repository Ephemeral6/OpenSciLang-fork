"""Independent check of the absolute M_q floor of Eq. (19), Entropy 2026, 28(9), 972, Sec. 2.3.2.

Pipeline as stated in Sec. 2.3.2: q = 0.25..10 step 0.25 (40 values); tau log-spaced from
0.5 s to tau_max, ~20 points per decade, at least 30 points; OLS of log10 M_q on log10 tau,
excluding points with M_q < 1e-15; zeta undefined if fewer than 3 valid points remain.
Synthetic input: |dx(tau)| = A * (tau / 1 s)^(1/2), A = 1e-3 m = 0.1 cm (exact zeta = q/2).
Control: an ensemble of Brownian paths with the same rms increment at 1 s.
Also: Table A1 bounds as epicentral distance (h = 8.3 km), normalised Arias fraction under a unit
change, Sec. 3.2 moment ordering in cm vs mm, and Eq. (18) ensembles with amplitude factors.
Run: python -I floor_check.py  (numpy only; a few seconds)
"""
import numpy as np

FLOOR = 1e-15
Q = np.arange(1, 41) * 0.25


def tau_grid(tmax, tmin=0.5):
    n = max(30, int(round(20 * np.log10(tmax / tmin))))
    return np.logspace(np.log10(tmin), np.log10(tmax), n)


def zeta(tau, mq):
    ok = np.isfinite(mq) & (mq >= FLOOR)
    if ok.sum() < 3:
        return np.nan, int(ok.sum())
    return np.polyfit(np.log10(tau[ok]), np.log10(mq[ok]), 1)[0], int(ok.sum())


def spectrum(A, tmax):
    tau = tau_grid(tmax)
    return np.array([zeta(tau, (A * np.sqrt(tau)) ** q)[0] for q in Q])


def first_undefined(z):
    bad = np.where(np.isnan(z))[0]
    return Q[bad[0]] if bad.size else None


print("analytic: M_q(tau) >= 1e-15 in metres  <=>  tau >= 10^(6 - 30/q) s")
for q in (5.0, 5.25, 5.5, 6.0, 8.0, 10.0):
    print(f"  q={q:5.2f}  tau* = {10 ** (6 - 30 / q):10.4g} s (m);  {10 ** (2 - 30 / q):10.4g} s (cm)")

print("\ndeterministic power law, A = 1e-3 m vs 0.1 cm")
print(" tau_max[s]  first undefined q (m)  #defined(m)  max|zeta-q/2| (m, defined)  #defined(cm)  max|zeta-q/2| (cm)")
for tmax in (2, 3, 4, 5, 10, 30, 100, 1000):
    zm, zc = spectrum(1e-3, tmax), spectrum(0.1, tmax)
    dm = np.nanmax(np.abs(zm - Q / 2))
    dc = np.nanmax(np.abs(zc - Q / 2))
    print(f" {tmax:9g}  {str(first_undefined(zm)):>20}  {np.isfinite(zm).sum():11d}  {dm:26.2e}  {np.isfinite(zc).sum():12d}  {dc:18.2e}")

# Control: Brownian ensemble, 186 traces, dt = 0.005 s (200 Hz), rms dx(1 s) = 1e-3 m.
rng = np.random.default_rng(0)
dt, tmax, N = 0.005, 4.0, 186
nstep = int(round(tmax / dt))
paths = np.cumsum(rng.standard_normal((N, nstep + 1)) * 1e-3 * np.sqrt(dt), axis=1)
paths -= paths[:, :1]
lag = np.unique(np.maximum(1, np.round(tau_grid(tmax) / dt).astype(int)))
tau = lag * dt
for unit, s in (("m", 1.0), ("cm", 100.0)):
    dx = np.abs(paths[:, lag] * s)  # increments from window start t0 (Eq. 18)
    z = np.array([zeta(tau, np.mean(dx ** q, axis=0))[0] for q in Q])
    print(f"\nBrownian ensemble ({unit}, tau_max = {tmax} s): first undefined q = {first_undefined(z)}, "
          f"#defined = {np.isfinite(z).sum()}, zeta(2) = {z[7]:.3f}, zeta(4) = {z[15]:.3f}")

# P-window case tau_max = 2.2 s (Sec. 2.4.2: tau_max ~ 2.1-2.4 s), 30 log points.
tau = np.logspace(np.log10(0.5), np.log10(2.2), 30)
print("\ntau in [0.5, 2.2] s, 30 points, metres: valid points per q")
for q in (5.0, 5.25, 5.5, 6.0, 10.0):
    z, n = zeta(tau, (1e-3 * np.sqrt(tau)) ** q)
    zc, nc = zeta(tau, (0.1 * np.sqrt(tau)) ** q)
    print(f"  q={q:5.2f}: m {n:2d}/30 zeta={z:.6f}   cm {nc:2d}/30 zeta={zc:.6f}")

# Distances (Eq. 2, Table A1, h = 8.3 km)
print("\nTable A1 bounds as epicentral distance (h = 8.3 km):")
for b in (82.62, 175.66):
    e = np.sqrt(b * b - 8.3 ** 2)
    print(f"  {b} km hypo -> {e:.4f} km epi, gap {b - e:.4f} km")
for e in (82203, 175464):  # metres; floor of hypocentral distance vs exact squared comparison
    s = e * e + 8300 ** 2
    print(f"  d_epi={e} m: d_hypo={np.sqrt(s):.3f} m, floor={int(np.floor(np.sqrt(s)))} m, "
          f"exceeds bound by squares: {s - 82620 ** 2 if e < 100000 else s - 175660 ** 2} m^2")

# Normalised Arias fraction under a unit change (own test signal)
x = rng.standard_normal(4000) * np.exp(-((np.arange(4000) - 1200) / 500.0) ** 2)
f = lambda a: np.cumsum(a ** 2) / np.sum(a ** 2)
print(f"\nArias D95 index m/s^2: {np.argmax(f(x) >= 0.95)}, cm/s^2: {np.argmax(f(100 * x) >= 0.95)}, "
      f"max diff {np.max(np.abs(f(x) - f(100 * x))):.1e}")

# Sec. 3.2 ordering: same 5 mm increment in cm and in mm
for unit, v in (("cm", 0.5), ("mm", 5.0)):
    print(f"  |dx|=5 mm in {unit}: M_1={v}, M_4={v ** 4:g}")

# Eq. 18 ensemble with amplitude factors a_i = site/(r_i/1 km), floor disabled
def ens(st, q):
    m = np.mean([(a * tau ** H) ** q for a, H in st], axis=0)
    return np.polyfit(np.log10(tau), np.log10(m), 1)[0]

print("\nEq.18 ensemble, tau in [0.5, 2.2] s, no floor")
for name, st in (("equal H=0.5, r=10,100,400", [(0.1, .5), (0.01, .5), (0.0025, .5)]),
                 ("near H=0.8 r=10, far H=0.2 r=100", [(0.1, .8), (0.01, .2)]),
                 ("near H=0.2 r=10, far H=0.8 r=100", [(0.1, .2), (0.01, .8)])):
    print(f"  {name}: " + "  ".join(f"q={q:g}:{ens(st, q):.4f}" for q in (0.25, 1, 2, 5, 10)))
for q in (1, 2, 5, 10):
    a, b = ens([(0.1, .8), (4 / 100, .2)], q), ens([(0.1, .8), (1 / 25, .2)], q)
    print(f"  site x4 at 100 km vs 25 km, q={q}: {a:.12f} {b:.12f} diff {abs(a - b):.1e}")
