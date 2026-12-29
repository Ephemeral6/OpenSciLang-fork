"""Size and accuracy of the quantities that cert.py / cert5.py protect only by fixed relative margins
(floating point check, not a proof).
1. fourier_corr (NumPy exp/sqrt/powers, margin 1 + 1e-9) against the same formula in mpmath (60 digits).
2. Total Poisson (Fourier) part of eps6, eps12 per atom at the 9R point (slice AB, P = 16 setup), and how much
   the box bound would move if that part had a relative error of 1e-6 (scale range of passing boxes).
3. lam_tilde-type fractional powers and math.exp (margins 1e-13) against mpmath.
"""
import numpy as np, math, mpmath
from cert import fourier_corr, G0_LO, G0_HI, S3_LO, PI_HI, AREA_LO
from cert5 import Setup, layers
from bb import family, SITE

mpmath.mp.dps = 60
M = mpmath.mpf

def fc_mp(z):
    t6 = t12 = M(0)
    for n in range(1, 41):
        glo = n * M(G0_LO) * M(S3_LO) / 2; ghi = n * M(G0_HI); x = glo * z
        kb = lambda nu: mpmath.sqrt(M(PI_HI) / (2 * x)) * mpmath.exp(-x + M(nu) ** 2 / (2 * x))
        t6 += 6 * n * M(PI_HI) * ghi ** 2 / (4 * z * z) * kb(2)
        t12 += 6 * n * M(PI_HI) * ghi ** 5 / (1920 * M(z) ** 5) * kb(5)
    return t6 / M(AREA_LO), t12 / M(AREA_LO)

print("1. fourier_corr: NumPy result / mpmath value of the same formula (without the 1e-9 factor)")
worst = 0.0
for z in (2.0, 2.5, 3.0, 4.0, 6.0, 8.0, 10.0):
    f6, f12 = fourier_corr(np.array([z]))
    m6, m12 = fc_mp(M(z))
    r6 = float(M(float(f6[0])) / (1 + M(1e-9)) / m6 - 1); r12 = float(M(float(f12[0])) / (1 + M(1e-9)) / m12 - 1)
    worst = max(worst, abs(r6), abs(r12))
    print(f"  z={z:5.1f}  f6={float(f6[0]):.3e} rel.err {r6:+.1e}   f12={float(f12[0]):.3e} rel.err {r12:+.1e}")
print(f"  largest relative deviation {worst:.1e} (margin 1e-9)")

print("2. Poisson part of eps at the 9R point (AB, u=(1/3,1/3), h=0.8164965809), P=16 setup")
st = Setup(P=16.0)
par = family(SITE["A"], SITE["B"])
qc = np.array([1 / 3, 1 / 3, 0.8164965809, 0.8164965809, 0.8164965809]); hw = np.zeros(5)
A, v0, zr, near, far, cz_lo = layers(st, par, qc, hw)
zl = np.maximum(np.abs(v0[far, 2]) - zr[far], st.Z0)
closeF = zl < st.ZF
f6, f12 = fourier_corr(zl[closeF]); nf = int(np.sum(~closeF))
e6 = (float(np.sum(f6)) + nf * st.fcF[0]) / 3; e12 = (float(np.sum(f12)) + nf * st.fcF[1]) / 3
print(f"  far layers {int(far.sum())} (|z|<{st.ZF}: {int(closeF.sum())});  Poisson part per atom: eps6 {e6:.3e}, eps12 {e12:.3e}")
lam_lo = 0.9158
shift = 1e-6 * (e6 * lam_lo ** -6 + 0.5 * e12 * lam_lo ** -12)
print(f"  bound shift for a 1e-6 relative error of this part (lam >= {lam_lo}): {shift:.1e}")

print("3. fractional powers and exp (margins 1e-13)")
worst = 0.0
rng = np.random.default_rng(0)
for x in rng.uniform(0.05, 50.0, 2000):
    r1 = float(M(float(x ** (1 / 6))) / (M(float(x)) ** (M(1) / 6)) - 1)
    r2 = float(M(math.exp(-x / 25)) / mpmath.exp(-M(float(x)) / 25) - 1) if True else 0.0
    worst = max(worst, abs(r1), abs(r2))
print(f"  x**(1/6) and math.exp: largest relative deviation over 2000 samples {worst:.1e}")
