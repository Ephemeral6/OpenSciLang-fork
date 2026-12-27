"""Independent recomputation of El-Ajou et al. (2023, Front. Phys. 11:1229142) Table 5 / Table 7
one-group Pu-239 critical radii (diffusion theory), plus a one-speed transport reference.
Usage: python check_table5.py  (numpy, scipy only; no inputs read from disk)
"""
import numpy as np
from scipy.optimize import brentq
from scipy.special import expn, spherical_jn
from scipy.linalg import eigh

OUT = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s); OUT.append(s)

def consts(nu=2.84, Sf=0.0816, Ss=0.225216, Sg=0.019584, bad_D=False):
    St = Sf + Ss + Sg
    D = 1.0 / St if bad_D else 1.0 / (3.0 * St)
    Sa = Sf + Sg
    B = np.sqrt((nu * Sf - Sa) / D)
    return St, D, Sa, B, nu * Sf - Sa

def verdict(name, got, ref, tol):
    ok = abs(got - ref) <= tol
    say(f"  {name:38s} got={got:.7f} ref={ref:.7f} diff={got-ref:+.2e} tol={tol:g} -> {'AGREE' if ok else 'DISAGREE'}")
    return ok

# zero of j1: tan x = x
X11 = brentq(lambda x: np.tan(x) - x, 4.4, 4.6)

def table5_checks(label, **kw):
    St, D, Sa, B, lam = consts(**kw)
    say(f"[{label}] Sigma_t={St:.6f} D={D:.9f} cm B={B:.9f} 1/cm x11={X11:.10f}")
    r = {}
    r['D'] = verdict('D (text 1.021241834)', D, 1.021241834, 1.1e-8)
    r['B'] = verdict('B (text 0.357553294)', B, 0.357553294, 1e-8)
    r['zs'] = verdict('ZFBC sphere pi/B (T5 8.7864)', np.pi / B, 8.7864, 2e-4)
    r['zh'] = verdict('ZFBC hemisphere x11/B (T5 12.5674)', X11 / B, 12.5674, 2e-4)
    r['es'] = verdict('EBC sphere pi/B-2D (T5 6.9138)', np.pi / B - 2 * D, 6.9138, 2e-4)
    r['eh'] = verdict('EBC hemisphere x11/B-2D (T5 10.5249)', X11 / B - 2 * D, 10.5249, 2e-4)
    # Marshak/RBC sphere: -phi'/phi = 1/(2D) at r=a, phi = sin(Br)/r
    f = lambda a: (B * a / np.tan(B * a) - 1.0) / a + 1.0 / (2 * D)
    a_rbc = brentq(f, 0.5 * np.pi / B, np.pi / B - 1e-9)
    r['rs'] = verdict('RBC sphere (T5 6.5021, T7 6.50206)', a_rbc, 6.50206, 1e-4)
    return D, B, lam, a_rbc, r

say("=== Part A: diffusion constants and Table 5 sphere/hemisphere (ZFBC, EBC, RBC sphere)")
D, B, lam, a_rbc, rA = table5_checks("paper inputs")
say(f"  extrapolation distance implied by T5 EBC sphere: pi/B-6.9138 = {np.pi/B-6.9138:.5f} cm = {(np.pi/B-6.9138)/D:.4f} D")
say(f"  extrapolation distance implied by T5 EBC hemi  : x11/B-10.5249 = {X11/B-10.5249:.5f} cm = {(X11/B-10.5249)/D:.4f} D")
for alt, d in [("0.7104*lambda_tr", 0.7104 * 3 * D), ("D", D), ("2/3 lambda_tr", 2 * D)]:
    say(f"  alt rule pi/B - {alt:16s} = {np.pi/B - d:.5f}")
say("  %Error column (relative to RBC values in T5):")
for nm, v, ref, p in [("ZFBC sph", 8.7864, 6.5021, 35.1), ("EBC sph", 6.9138, 6.5021, 6.3),
                      ("ZFBC hemi", 12.5674, 9.0956, 38.2), ("EBC hemi", 10.5249, 9.0956, 15.7)]:
    e = (v - ref) / ref * 100
    say(f"    {nm:9s} (v-ref)/ref = {e:6.2f}%  printed {p}  -> {'AGREE' if round(e,1)==p else 'DISAGREE'}")
e_ours = (np.pi / B - 2 * D - a_rbc) / a_rbc * 100
say(f"    EBC sphere with 2D rule: {(np.pi/B-2*D):.4f} -> %Error {e_ours:.2f}%")

say("\n=== Negative controls (error injection) for Part A")
_, _, _, _, rN1 = table5_checks("nu=3.24 (Pu-239 a)", nu=3.24)
_, _, _, _, rN2 = table5_checks("D=1/Sigma_t (missing 3)", bad_D=True)
say(f"  detector flags nu error: {not rN1['zs']}; flags D error: {not rN2['D']}")

# ---------------- Part B: Rayleigh-Ritz, axisymmetric, Robin on all faces --------------
def ritz_lambda(a, P, hemi=True, flat_robin=True, kappa=None):
    """Smallest eigenvalue of [D|grad phi|^2 + kappa*phi^2 on boundary]/phi^2 on sphere/hemisphere radius a.
    Basis rho^(2i) z^j (scaled by a), 2i+j<=P. kappa = 1/2 (Robin coefficient D*(1/2D))."""
    if kappa is None: kappa = 0.5
    idx = [(i, j) for i in range(P // 2 + 1) for j in range(P + 1) if 2 * i + j <= P]
    nr, nt = 48, 64
    xr, wr = np.polynomial.legendre.leggauss(nr)
    xt, wt = np.polynomial.legendre.leggauss(nt)
    th_hi = np.pi / 2 if hemi else np.pi
    r = 0.5 * (xr + 1) * a; wr = wr * 0.5 * a
    th = 0.5 * (xt + 1) * th_hi; wt = wt * 0.5 * th_hi
    R, T = np.meshgrid(r, th, indexing='ij')
    W = np.outer(wr, wt) * 2 * np.pi * R**2 * np.sin(T)
    rho, z = R * np.sin(T) / a, R * np.cos(T) / a
    F = []; Fr = []; Fz = []
    for i, j in idx:
        F.append(rho**(2 * i) * z**j)
        Fr.append((2 * i * rho**(2 * i - 1) * z**j / a) if i > 0 else 0 * rho)
        Fz.append((j * rho**(2 * i) * z**(j - 1) / a) if j > 0 else 0 * rho)
    F, Fr, Fz = map(np.array, (F, Fr, Fz))
    n = len(idx)
    M = np.einsum('aij,bij,ij->ab', F, F, W)
    K = D * (np.einsum('aij,bij,ij->ab', Fr, Fr, W) + np.einsum('aij,bij,ij->ab', Fz, Fz, W))
    # curved surface r=a
    rho_s, z_s = np.sin(th), np.cos(th)
    Fs = np.array([rho_s**(2 * i) * z_s**j for i, j in idx])
    S = kappa * np.einsum('ai,bi,i->ab', Fs, Fs, wt * 2 * np.pi * a**2 * np.sin(th))
    if hemi and flat_robin:
        xp, wp = np.polynomial.legendre.leggauss(64)
        rp = 0.5 * (xp + 1) * a; wp = wp * 0.5 * a
        Fp = np.array([(rp / a)**(2 * i) * (1.0 if j == 0 else 0.0) for i, j in idx])
        S += kappa * np.einsum('ai,bi,i->ab', Fp, Fp, wp * 2 * np.pi * rp)
    # normalise for conditioning
    s = 1 / np.sqrt(np.diag(M)); M = M * np.outer(s, s); A = (K + S) * np.outer(s, s)
    mu, U = np.linalg.eigh(M)
    keep = mu > 1e-12 * mu.max()          # drop near-dependent combinations (monomial basis)
    T = U[:, keep] / np.sqrt(mu[keep])
    return np.linalg.eigvalsh(T.T @ A @ T)[0]

def ritz_radius(P, **kw):
    return brentq(lambda a: ritz_lambda(a, P, **kw) - lam, 4.0, 14.0, xtol=1e-10)

say("\n=== Part B: Rayleigh-Ritz (independent of the paper's series/determinant method)")
say("  positive control: full sphere with Robin 1/(2D) must reproduce 1-D RBC sphere radius")
for P in (6, 10, 14):
    say(f"    sphere P={P:2d}: a_c = {ritz_radius(P, hemi=False):.7f}  (1-D root {a_rbc:.7f})")
hemi = {}
for P in (6, 8, 10, 12, 14, 16):
    hemi[P] = ritz_radius(P)
    say(f"    hemisphere (Robin curved+flat) P={P:2d}: a_c = {hemi[P]:.7f}")
verdict('RBC hemisphere Ritz P=16 (T6/T7 9.0955651)', hemi[16], 9.0955651, 1e-3)
say("  negative control: drop flat-face Robin term (flat face becomes reflecting) -> should equal sphere RBC")
ah_ref = ritz_radius(14, flat_robin=False)
verdict('hemisphere w/ reflecting flat face vs 9.0955651', ah_ref, 9.0955651, 1e-3)
verdict('hemisphere w/ reflecting flat face vs sphere RBC', ah_ref, a_rbc, 1e-4)
say("  check vacuum-limit: large Robin coefficient -> ZFBC hemisphere x11/B")
say(f"    kappa=1e3, P=14: {ritz_radius(14, kappa=1e3):.5f}  (x11/B={X11/B:.5f}; Ritz converges slowly here)")

# ---------------- Part C: one-speed transport, Peierls equation --------------
def G0(t): return -expn(2, t)                 # antiderivative of E1
def G1(t): return -t * expn(2, t) - expn(3, t)  # antiderivative of t*E1

def seg_int(xi, x0, x1, alpha, beta, sign):
    """int_{x0}^{x1} E1(|xi - s*x'|... ) for kernel argument t = |xi - x'| (sign=+1) or t = xi + x' (sign=-1)
    of (alpha + beta x') dx'."""
    if sign < 0:  # t = xi + x', x' = t - xi, t from xi+x0 to xi+x1
        ta, tb = xi + x0, xi + x1
        c0, c1 = alpha - beta * xi, beta
        return c0 * (G0(tb) - G0(ta)) + c1 * (G1(tb) - G1(ta))
    if x0 >= xi:  # t = x' - xi
        ta, tb = x0 - xi, x1 - xi
        c0, c1 = alpha + beta * xi, beta
        return c0 * (G0(tb) - G0(ta)) + c1 * (G1(tb) - G1(ta))
    else:         # x1 <= xi, t = xi - x'
        ta, tb = xi - x1, xi - x0
        c0, c1 = alpha + beta * xi, -beta
        return c0 * (G0(tb) - G0(ta)) + c1 * (G1(tb) - G1(ta))

def G0safe(t):
    return np.where(t > 0, -expn(2, np.maximum(t, 1e-300)), -1.0)

def kernel_matrix(R, N, parity):
    x = np.linspace(0, R, N + 1)
    xi = x[:, None]; x0 = x[None, :-1]; x1 = x[None, 1:]; h = x1 - x0
    def direct(alpha, beta):
        right = x0 >= xi - 1e-15
        ta = np.where(right, x0 - xi, xi - x1); tb = np.where(right, x1 - xi, xi - x0)
        ta = np.maximum(ta, 0); tb = np.maximum(tb, 0)
        c0 = alpha + beta * xi; c1 = np.where(right, beta, -beta)
        return c0 * (G0(tb) - G0(ta)) + c1 * (G1(tb) - G1(ta))
    def mirror(alpha, beta):
        ta, tb = xi + x0, xi + x1
        return (alpha - beta * xi) * (G0(tb) - G0(ta)) + beta * (G1(tb) - G1(ta))
    aL, bL = x1 / h, -1 / h
    aR, bR = -x0 / h, 1 / h
    L = direct(aL, bL) + parity * mirror(aL, bL)
    Rr = direct(aR, bR) + parity * mirror(aR, bR)
    A = np.zeros((N + 1, N + 1))
    A[:, :-1] += L; A[:, 1:] += Rr
    return x, A

# patch G0 at t=0 (E2(0)=1, E3(0)=1/2) via scipy which handles expn(2,0)=1, expn(3,0)=0.5
def crit_half(c, N, parity):
    def g(R):
        x, A = kernel_matrix(R, N, parity)
        if parity < 0:  # odd: phi(0)=0, drop node 0
            A = A[1:, 1:]
        ev = np.linalg.eigvals(0.5 * c * A)
        return np.max(ev.real) - 1.0
    return brentq(g, 0.2, 3.0, xtol=1e-12)

def richardson(c, parity, Ns=(100, 200, 400)):
    v = [crit_half(c, N, parity) for N in Ns]
    p = np.log(abs((v[0] - v[1]) / (v[1] - v[2]))) / np.log(2)
    ext = v[2] + (v[2] - v[1]) / (2**p - 1)
    return v, p, ext

say("\n=== Part C: one-speed isotropic transport (Peierls/E1 kernel, piecewise-linear Nystrom)")
for lab, c, par, ref in [("slab c=1.50 half-thickness (Sood T6 0.605055)", 1.5, +1, 0.605055),
                         ("slab c=1.40 half-thickness (Sood T7 0.73660355)", 1.4, +1, 0.73660355),
                         ("sphere c=1.40 radius = odd slab mode (Sood T7 1.9853434324)", 1.4, -1, 1.9853434324)]:
    v, p, ext = richardson(c, par)
    say(f"  {lab}: N=100,200,400 -> {', '.join(f'{q:.8f}' for q in v)}; order {p:.2f}; extrapolated {ext:.8f}")
    verdict(lab[:38], ext, ref, 1e-5)
    if par < 0:
        sph = ext
St = 0.3264
say(f"  sphere c=1.40 in cm: {sph/St:.6f} (Sood 6.082547)")
say("  negative control: sphere with c=1.50 must NOT give 1.98534 mfp")
v, p, ext15 = richardson(1.5, -1)
verdict('sphere c=1.50 vs 1.9853434324', ext15, 1.9853434324, 1e-5)
say(f"    (c=1.50 sphere radius {ext15:.6f} mfp = {ext15/St:.5f} cm)")
say("  diffusion radii vs transport sphere 6.082547 cm:")
for nm, v in [("ZFBC", np.pi / B), ("EBC 2D rule", np.pi / B - 2 * D), ("EBC printed", 6.9138), ("RBC", a_rbc)]:
    say(f"    {nm:12s} {v:.4f} cm  {(v/6.082547-1)*100:+.2f}%")

open('check_table5_output.txt', 'w', encoding='utf-8').write("\n".join(OUT) + "\n")
