"""Independent recomputation of selected numbers in Essig, McDermott, Yu & Zhong,
arXiv:1809.01144v2 (PRL 123, 121102). Standard library only. Prints a plain report."""
import math

# constants (CODATA / IAU nominal)
G_KPC = 4.30091727e-6          # G in kpc (km/s)^2 / Msun
KPC_KM = 3.0856775814913673e16  # km per kpc
KPC_CM = KPC_KM * 1e5
MSUN_G = 1.98840987e33
GYR_S = 3.15576e16              # Julian Gyr
C_KMS = 299792.458

CM2G_TO_KPC2_MSUN = MSUN_G / KPC_CM**2   # (cm^2/g) -> kpc^2/Msun


def tc_eq3(rs, rhos, sigm, beta):
    """Eq. (3): tc = 150/beta * 1/(rs rhos sigma/m) * 1/sqrt(4 pi G rhos); Gyr."""
    sig_hat = sigm * CM2G_TO_KPC2_MSUN * rs * rhos
    t0_s = 1.0 / math.sqrt(4 * math.pi * G_KPC * rhos) * KPC_KM  # (kpc / (km/s)) -> s
    return 150.0 / beta / sig_hat * t0_s / GYR_S, sig_hat, t0_s / GYR_S


def v0(rs, rhos):
    """Velocity unit (4 pi G rhos rs^2)^(1/2) in km/s."""
    return math.sqrt(4 * math.pi * G_KPC * rhos) * rs


print("== Eq. (3), LSB F583-1 (rs=6.5 kpc, rhos=1.28e7 Msun/kpc^3), sigma/m=3 cm^2/g ==")
rs, rhos = 6.5, 1.28e7
for beta in (0.60, 0.45, 0.75):
    tc, sh, t0 = tc_eq3(rs, rhos, 3.0, beta)
    print(f"beta={beta:.2f}: sigma_hat={sh:.5f}  t0={t0:.5f} Gyr  tc={tc:.1f} Gyr")
tcF, shF, _ = tc_eq3(rs, rhos, 3.0, 0.60)
print(f"sigma_hat=0.1 corresponds to sigma/m = {0.1/shF*3:.2f} cm^2/g (paper: 5.8)")
V0F = v0(rs, rhos)
print(f"v0(F583-1) = {V0F:.2f} km/s")
for nl in (13, 60, 135):
    print(f"  nu_loss={nl} km/s -> nu_hat={nl/V0F:.4f}")

print("\n== Pippin (rs=2.7 kpc, rhos=1.73e7), beta=0.60 and 0.45 ==")
for beta in (0.60, 0.45):
    for s in (10.0, 50.0):
        tc, sh, _ = tc_eq3(2.7, 1.73e7, s, beta)
        print(f"beta={beta:.2f} sigma/m={s:>4}: sigma_hat={sh:.4f} tc={tc:.1f} Gyr")

print("\n== Benchmarks t'c = xi * tc (xi values as printed in the paper text) ==")
for lab, xi in (("b", 0.049), ("c", 0.043), ("d", 0.035), ("e", 1e-3)):
    print(f"{lab}: xi={xi}  xi*tc(Eq3, {tcF:.1f})={xi*tcF:.3f}  xi*170={xi*170:.3f}  xi*173={xi*173:.3f} Gyr")
print("approx formula xi=exp(-nu_loss*sqrt(s'/(beta s))/(0.035 v0)) for nu_hat<0.2:")
print(f"  b (s'/s=1, 13 km/s): xi={math.exp(-13*math.sqrt(1/0.6)/(0.035*V0F)):.4f}")

print("\n== Atomic DM hyperfine threshold, ref [11] (Boddy et al. 2016) conventions ==")
# Eq.(3) of ref [11]: E0 = alpha^2 muH ; Eq.(9): Ehf/E0 = (2/3) ge gp alpha^2 / f(R), ge=gp=2;
# f = mH/muH.  => Ehf/mH = (Ehf/E0) * E0/mH = (Ehf/E0) * alpha^2 / f = (3/8) (Ehf/E0)^2  (exact).
for r in (1e-4, 1e-3, 1e-5):
    ehf_mh = 3.0 / 8.0 * r**2
    v_2 = math.sqrt(2 * ehf_mh) * C_KMS       # sqrt(2 Ehf/mH) = sqrt(3/4) r c
    v_1 = math.sqrt(ehf_mh) * C_KMS           # sqrt(Ehf/mH), the PRL's own nu_loss definition
    v_lit = math.sqrt(0.75 * r) * C_KMS       # literal reading sqrt(3/4 * Ehf/E0) * c
    print(f"Ehf/E0={r:g}: sqrt(2Ehf/mH)={v_2:.2f} km/s  sqrt(Ehf/mH)={v_1:.2f} km/s  "
          f"literal sqrt(0.75*Ehf/E0)*c={v_lit:.1f} km/s")
# negative control: if E0 were the binding energy B_H = alpha^2 muH/2 (Ehf/B_H = 1e-4)
print(f"control: Ehf/B_H=1e-4 (Ehf/E0=5e-5): sqrt(2Ehf/mH)={math.sqrt(0.75)*5e-5*C_KMS:.2f} km/s")
# negative control: SM-like proton g-factor gp=5.586 instead of 2
gp = 5.5857
k = 3.0 / (2 * 2 * gp)  # alpha^2/f = k * Ehf/E0
print(f"control: gp=5.586, Ehf/E0=1e-4: sqrt(2Ehf/mH)={math.sqrt(2*k)*1e-4*C_KMS:.2f} km/s")
# using mp instead of mH: mH/mp = f muH/mp = (R+2+1/R) / (R(1+1/R)) * ... ~ (R+1)/R for R>>1
for R in (10, 100, 1000, 1836):
    f = R + 2 + 1 / R
    mH_over_mp = f / (R + 1) * 1.0  # muH = mp/(1+R) -> mH = f mp/(1+R)
    print(f"  R={R}: sqrt(2Ehf/mp) = {math.sqrt(0.75*mH_over_mp)*1e-4*C_KMS:.2f} km/s")
print(f"sqrt(3/4)={math.sqrt(0.75):.5f}; 0.9e-4*c={0.9e-4*C_KMS:.2f}")

print("\n== c200 scaling: tc ∝ M200^(-1/3) c^(-7/2) m(c)^(3/2), m(c)=ln(1+c)-c/(1+c) ==")
def m(c):
    return math.log1p(c) - c / (1 + c)
for c in (5.4, 9.2, 13.9, 16.8):
    h = 1e-6
    dlnm = (math.log(m(c * (1 + h))) - math.log(m(c * (1 - h)))) / (2 * h)
    print(f"c={c}: d ln tc / d ln c = {-3.5 + 1.5*dlnm:.3f}  ; d ln nu0/d ln c = {0.5 - 0.5*dlnm:.3f}")
