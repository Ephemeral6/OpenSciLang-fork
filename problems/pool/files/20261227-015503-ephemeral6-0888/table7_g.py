"""Bonus: Table 7 interaction parameter g. Hypothesis: flat-face Robin coefficient = g/(2D) (i.e. a/b = 1).
Reuses ritz_lambda structure with separate curved/flat coefficients."""
import numpy as np
from scipy.optimize import brentq
# take only consts() from check_table5.py (header up to Part A), do not run the rest
src = open("check_table5.py", encoding="utf-8").read()
head = src[:src.index('say("\\n=== Part B')]
head = head[:head.index('say("=== Part A')] + src[src.index('# ---------------- Part B'):src.index('def ritz_radius')]
ns = {}
exec(head, ns)
St, D, Sa, B, lam = ns['consts']()
ns['D'] = D
# direct implementation: matrices for curved and flat separately
def mats(a, P):
    idx = [(i, j) for i in range(P // 2 + 1) for j in range(P + 1) if 2 * i + j <= P]
    xr, wr = np.polynomial.legendre.leggauss(48); xt, wt = np.polynomial.legendre.leggauss(64)
    r = 0.5 * (xr + 1) * a; wr = wr * 0.5 * a; th = 0.5 * (xt + 1) * np.pi / 2; wt = wt * np.pi / 4
    R, T = np.meshgrid(r, th, indexing='ij'); W = np.outer(wr, wt) * 2 * np.pi * R**2 * np.sin(T)
    rho, z = R * np.sin(T) / a, R * np.cos(T) / a
    F = np.array([rho**(2*i) * z**j for i, j in idx])
    Fr = np.array([(2*i*rho**(2*i-1)*z**j/a) if i else 0*rho for i, j in idx])
    Fz = np.array([(j*rho**(2*i)*z**(j-1)/a) if j else 0*rho for i, j in idx])
    M = np.einsum('aij,bij,ij->ab', F, F, W)
    K = D * (np.einsum('aij,bij,ij->ab', Fr, Fr, W) + np.einsum('aij,bij,ij->ab', Fz, Fz, W))
    Fs = np.array([np.sin(th)**(2*i) * np.cos(th)**j for i, j in idx])
    Sc = 0.5 * np.einsum('ai,bi,i->ab', Fs, Fs, wt * 2 * np.pi * a**2 * np.sin(th))
    xp, wp = np.polynomial.legendre.leggauss(64); rp = 0.5 * (xp + 1) * a; wp = wp * 0.5 * a
    Fp = np.array([(rp/a)**(2*i) * (1.0 if j == 0 else 0.0) for i, j in idx])
    Sf = 0.5 * np.einsum('ai,bi,i->ab', Fp, Fp, wp * 2 * np.pi * rp)
    return M, K, Sc, Sf
def lowest(a, P, g):
    M, K, Sc, Sf = mats(a, P)
    A = K + Sc + g * Sf
    mu, U = np.linalg.eigh(M); keep = mu > 1e-12 * mu.max(); T = U[:, keep] / np.sqrt(mu[keep])
    return np.linalg.eigvalsh(T.T @ A @ T)[0]
tab = {0: 6.50206, 0.1: 6.96796, 0.2: 7.3793148, 0.3: 7.7345081, 0.4: 8.0369619, 0.5: 8.2927704,
       0.6: 8.5088470, 0.7: 8.6918102, 0.8: 8.8474778, 0.9: 8.9807312, 1: 9.0955651}
print("g   Ritz(P=12)   Ritz(P=14)   Table7     diff(P=14)")
for g, ref in tab.items():
    a12 = brentq(lambda a: lowest(a, 12, g) - lam, 5, 12, xtol=1e-10)
    a14 = brentq(lambda a: lowest(a, 14, g) - lam, 5, 12, xtol=1e-10)
    print(f"{g:<3} {a12:.7f}  {a14:.7f}  {ref:.7f}  {a14-ref:+.2e}")
