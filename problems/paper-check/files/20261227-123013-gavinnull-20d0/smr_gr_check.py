"""Independent check of G_r in Tainosho et al., AIP Adv. 7, 055936 (2017), Eq. (2).
Solves r = A*G/(1 + k*(lam/sigma)*coth(t/lam)*G) for G, with
A = theta^2 * 2 lam^2/(sigma t) * tanh^2(t/(2 lam)).
k = 1: Eq. (2) as printed; k = 2: Chen et al. PRB 87, 144411 (2013), Eq. for Delta rho_1/rho.
Pure Python 3, no dependencies. Run: python -I smr_gr_check.py
"""
from math import tanh

theta, lam, t = 0.056, 3.4e-9, 7e-9           # paper p. 055936-3
ratios = {"Pt/CFO/MgO": 0.074e-2, "Pt/CFO/MAO": 0.073e-2}
reported = {"Pt/CFO/MgO": 20.8e14, "Pt/CFO/MAO": 21.1e14}
coth = lambda x: 1.0 / tanh(x)

def G_of(r, sigma, k):
    A = theta**2 * 2 * lam**2 / (sigma * t) * tanh(t / (2 * lam))**2
    B = k * lam / sigma * coth(t / lam)
    d = A - r * B
    return r / d if d > 0 else float("inf")

def r_of(G, sigma, k):
    A = theta**2 * 2 * lam**2 / (sigma * t) * tanh(t / (2 * lam))**2
    B = k * lam / sigma * coth(t / lam)
    return A * G / (1 + B * G)

def sigma_for(r, G, k, lo=1e5, hi=1e8):
    # r_of is decreasing in sigma; bisection on log scale
    f = lambda s: r_of(G, s, k) - r
    if f(lo) * f(hi) > 0:
        return None
    for _ in range(200):
        mid = (lo * hi) ** 0.5
        if f(lo) * f(mid) <= 0:
            hi = mid
        else:
            lo = mid
    return (lo * hi) ** 0.5

# sigma from Fig. 3 caption: R_L0 = 145.068 Ohm (Pt/CFO/MAO), l=1000 um, w=300 um, t=7 nm
rho_fig3 = 145.068 * t * 300e-6 / 1000e-6
sig_fig3 = 1 / rho_fig3
print(f"Fig.3 R_L0 -> rho = {rho_fig3:.4e} Ohm m, sigma = {sig_fig3:.4e} S/m")

sigmas = [2.8e6, 3.0e6, 3.2e6, sig_fig3]
for name, r in ratios.items():
    print(f"\n{name}: rho1/rho0 = {r:.3e}, reported G_r = {reported[name]/1e14:.1f}e14")
    for k, lab in ((1, "printed Eq.(2), lam/sigma"), (2, "Chen, 2*lam/sigma")):
        vals = ", ".join(f"sigma={s/1e6:.3f}e6: G={G_of(r, s, k)/1e14:8.2f}e14" for s in sigmas)
        sreq = sigma_for(r, reported[name], k)
        print(f"  k={k} ({lab}): {vals}")
        print(f"     sigma needed for reported G_r: {sreq/1e6 if sreq else float('nan'):.4f}e6 S/m")
# max ratio attainable for G -> inf (k=1 vs k=2) at sigma = 3.0e6
for k in (1, 2):
    s = 3.0e6
    A = theta**2 * 2 * lam**2 / (s * t) * tanh(t / (2 * lam))**2
    B = k * lam / s * coth(t / lam)
    print(f"\nk={k}: saturation ratio A/B at sigma=3.0e6 = {A/B:.4e}")
# sensitivity (k=2): rounding of the printed ratio (+-0.0005 %) and sigma within 2.8-3.2e6
print("\nSensitivity, k=2:")
for name, r in ratios.items():
    for s in (2.8e6, 3.2e6):
        lo, hi = G_of(r - 0.5e-5, s, 2), G_of(r + 0.5e-5, s, 2)
        print(f"  {name} sigma={s/1e6:.1f}e6: ratio +-0.0005% -> G in [{lo/1e14:.2f}, {hi/1e14:.2f}]e14")
# rescaling test: printed form with G' = 2G is not Chen's form (numerator also doubles)
s, r = 3.0e6, 0.074e-2
print(f"\nRescaling test at sigma=3.0e6, MgO: printed G={G_of(r,s,1)/1e14:.2f}e14, Chen G={G_of(r,s,2)/1e14:.2f}e14, ratio={G_of(r,s,2)/G_of(r,s,1):.3f} (not a constant 2)")

# external positive control: Isasa et al. arXiv:1307.1267v3 Table I (same theta, lambda; Eq. (3) with 2*lam/sigma)
# rows: (sample, t_Pt [nm], rho0 [uOhm cm], dR/R, G_r reported)
rows = [("(001)EX-1(7)", 7, 29.6, 2.7e-4, 2.4e14), ("(111)EX-1(7)", 7, 19.5, 0.2e-4, 1.4e13),
        ("(001)EX-2(7)", 7, 29.7, 1.2e-4, 7.4e13), ("(111)EX-2(7)", 7, 66.8, 0.9e-4, 2.4e13),
        ("(001)IN(7)", 6.5, 21.4, 2.5e-4, 2.4e14), ("(111)IN(7)", 6.5, 18.2, 1.8e-4, 1.9e14)]
print("\nIsasa Table I, t_Pt 6.5-7 nm rows (k=2 and k=1):")
for name, tp, rho0, r, Grep in rows:
    t = tp * 1e-9  # G_of reads the module-level t
    s = 1 / (rho0 * 1e-8)
    print(f"  {name}: k=2 G={G_of(r, s, 2)/1e14:.3f}e14, k=1 G={G_of(r, s, 1)/1e14:.3f}e14, table {Grep/1e14:.2f}e14")
    # k=2 range when dR/R (+-0.05e-4) and rho0 (+-0.05 uOhm cm) vary by half their last printed digit
    g = [G_of(r + dr, 1 / ((rho0 + dp) * 1e-8), 2) for dr in (-0.05e-4, 0.05e-4) for dp in (-0.05, 0.05)]
    print(f"      k=2 input-rounding range [{min(g)/1e14:.4f}, {max(g)/1e14:.4f}]e14")
    # also vary theta (+-0.0005) and lambda (+-0.05 nm); t_Pt kept fixed
    th0, lam0 = theta, lam
    g2 = []
    for theta in (th0 - 5e-4, th0 + 5e-4):
        for lam in (lam0 - 0.05e-9, lam0 + 0.05e-9):
            g2 += [G_of(r + dr, 1 / ((rho0 + dp) * 1e-8), 2) for dr in (-0.05e-4, 0.05e-4) for dp in (-0.05, 0.05)]
    theta, lam = th0, lam0
    print(f"      k=2 range with theta, lambda also varied [{min(g2)/1e14:.4f}, {max(g2)/1e14:.4f}]e14")
t = 7e-9  # restore
