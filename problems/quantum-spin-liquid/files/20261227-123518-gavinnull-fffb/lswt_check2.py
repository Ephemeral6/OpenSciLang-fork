"""Second pass: collinear side near g=1/2, energies, other-S zeros, closed-form residuals.
Collinear written with eps = g - 1/2 (no cancellation), normalised a = A/(2S):
  a = qy + 2 eps,  a-b = px qy + eps (px qy + qx py),  a+b = qx qy + eps (px py + qx qy)
with p = 1 - cos k, q = 1 + cos k.  Delta = (1/2)<a/w> - 1/2,  w = sqrt((a-b)(a+b)).
Neel (eps = 1/2 - g), a = A/(4S): a-b = eps(px+py) + g px py, a+b = eps(qx+qy) + g qx qy.
"""
import sys
import numpy as np
from scipy import optimize
sys.path.insert(0, ".")
from lswt_check import ts_nodes


def parts(kind, eps, P, Q):
    (px, py), (qx, qy) = P, Q
    if kind == "neel":
        g = 0.5 - eps
        a = 1.0 - 0.5 * g * (px * qy + qx * py)
        amb = eps * (px + py) + g * px * py
        apb = eps * (qx + qy) + g * qx * qy
    else:
        a = qy + 2.0 * eps
        amb = px * qy + eps * (px * qy + qx * py)
        apb = qx * qy + eps * (px * py + qx * qy)
    return a, np.sqrt(amb * apb)


def bz_avg(kind, eps, level, fn):
    w, p, q, _ = ts_nodes(level)
    tot = 0.0
    for i in range(0, len(w), 256):
        sl = slice(i, i + 256)
        a, om = parts(kind, eps, (p[sl, None], p[None, :]), (q[sl, None], q[None, :]))
        tot += ((w[sl, None] * w[None, :]) * fn(a, om)).sum()
    return tot / np.pi ** 2


def delta(kind, eps, level=8):
    return 0.5 * bz_avg(kind, eps, level, lambda a, om: a / om) - 0.5


def energy_half(kind, g, level=8):
    """E/N for S=1/2: E_cl + (1/2)<omega - A> in physical units."""
    if kind == "neel":
        eps = 0.5 - g
        scale = 2.0            # A_phys = 4S a
        ecl = -2 * 0.25 * (1 - g)
    else:
        eps = g - 0.5
        scale = 1.0            # A_phys = 2S a
        ecl = -2 * g * 0.25
    return ecl + 0.5 * scale * bz_avg(kind, eps, level, lambda a, om: om - a)


if __name__ == "__main__":
    # consistency with the first script (g-parametrised collinear)
    for g in (0.51, 0.5127051442, 0.6, 1.0):
        print(f"collinear g={g}: m(S=1/2) = {0.5 - delta('coll', g - 0.5):+.10f}")
    print("E/N, S=1/2:")
    print(f"  Neel g=0: {energy_half('neel', 0.0):.10f}")
    for g in (0.505, 0.51, 0.52, 0.53, 0.55, 0.6, 0.7, 0.8, 1.0, 2.0, 5.0):
        print(f"  coll g={g}: m = {0.5 - delta('coll', g - 0.5):+.9f}  E/N = {energy_half('coll', g):.10f}")

    print("zeros m = S - Delta for several S:")
    for S in (0.5, 1.0, 1.5, 2.0):
        en = optimize.brentq(lambda e: delta("neel", e) - S, 1e-14, 0.3, xtol=1e-15, rtol=1e-15)
        ec = optimize.brentq(lambda e: delta("coll", e) - S, 1e-14, 0.2, xtol=1e-15, rtol=1e-15)
        print(f"  S={S}: Neel g = {0.5 - en:.10f}, collinear g = {0.5 + ec:.10f}, window = {ec + en:.7f}")

    print("collinear divergence, L = ln(1/eps):")
    E = 10.0 ** -np.arange(2.0, 13.5, 0.5)
    L = np.log(1 / E)
    D = np.array([delta("coll", e, 9) for e in E])
    d1 = (D[2:] - D[:-2]) / (2 * (L[1] - L[0]))
    d2 = (D[2:] - 2 * D[1:-1] + D[:-2]) / (L[1] - L[0]) ** 2
    for l, a, b in zip(L[1:-1], d1, d2):
        print(f"  L={l:6.2f}  dDelta/dL = {a:.8f}  (1/2)d2Delta/dL2 = {b/2:.2e}")
    print(f"  1/(2pi) = {1/(2*np.pi):.10f}")
    print("residuals of closed-form guesses (record's conjecture, checked here):")
    for e in (1e-2, 1e-4, 1e-6, 1e-8, 1e-10, 1e-12):
        dn = delta("neel", e, 9)
        dc = delta("coll", e, 9)
        rn = dn - (np.log(4 / e) ** 2 / (2 * np.pi ** 2) - 0.25)
        rc = dc - (np.log(4 / e) / (2 * np.pi) - 0.5)
        print(f"  eps={e:.0e}: Neel resid = {rn:+.3e} ({rn/(e*np.log(1/e)**2):+.3f} eps L^2)   "
              f"coll resid = {rc:+.3e} ({rc/np.sqrt(e):+.3f} sqrt(eps))")
    print(f"2 ln2/pi^2 = {2*np.log(2)/np.pi**2:.7f}; 2 ln^2 2/pi^2 - 1/4 = {2*np.log(2)**2/np.pi**2-0.25:.7f}")
