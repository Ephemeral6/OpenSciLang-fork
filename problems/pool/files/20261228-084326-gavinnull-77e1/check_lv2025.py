# Independent recomputation for Lv et al., Coatings 2025, 15(6), 679, Sec. 2.2 and Sec. 4.
# Units: Seebeck in uV/K, slopes in mV/K, temperature in degC unless noted.
import itertools
import math
import sympy as sp

# 1) Eq. (5) and Eq. (8) from Eq. (3)-(4), symbolic.
S, Sp_, Sn_, dT, k = sp.symbols('S S_p S_n DeltaT k')
Up = -dT * (S - Sp_)            # Eq. (3), linearised form
Un = -dT * (S - Sn_)            # Eq. (4)
STC = Sp_ - Sn_
eq5 = -Un / (Up - Un) * STC + Sn_
eq8 = 1 / (1 - Up / Un) * STC + Sn_
print('Eq5 - S simplifies to', sp.simplify(eq5 - S))
print('Eq8 - S simplifies to', sp.simplify(eq8 - S))

# 2) Sp, Sn implied by Eq. (6)/(7) and the reported numbers.
S6, S7 = 128.64, 127.37         # uV/K, Sec. 4
m_p, m_n = -0.105, -0.145       # mV/K, Sec. 4
Sp = S6 + m_p * 1000            # Eq. (6): S = -dUp/dDT + Sp
Sn = S7 + m_n * 1000            # Eq. (7)
print(f'implied Sp = {Sp:.2f}, Sn = {Sn:.2f}, STC = Sp - Sn = {Sp - Sn:.2f} uV/K')
print(f'ratio of reported slopes dUp/dUn = {m_p / m_n:.5f}')

def eq8n(kv, stc, sn):
    return stc / (1 - kv) + sn

kr = 0.727
print(f'Eq8, k=0.727, STC={Sp - Sn:.2f}, Sn={Sn:.2f}: S = {eq8n(kr, Sp - Sn, Sn):.2f} (reported 132.35)')

# Rounding box: k, m_p, m_n to the last printed digit, S6, S7 to 0.005.
vals = []
for kv, mp, mn, s6, s7 in itertools.product(
        (0.7265, 0.7275), (-0.1055, -0.1045), (-0.1455, -0.1445),
        (S6 - 0.005, S6 + 0.005), (S7 - 0.005, S7 + 0.005)):
    sp_ = s6 + mp * 1000
    sn_ = s7 + mn * 1000
    vals.append(eq8n(kv, sp_ - sn_, sn_))
print(f'rounding box (corners, monotone in each input): {min(vals):.2f} .. {max(vals):.2f}')
# k needed to give 132.35 with STC, Sn implied by Eq. (6)/(7)
kneed = 1 - (Sp - Sn) / (132.35 - Sn)
print(f'k that gives 132.35 with implied STC, Sn: {kneed:.5f}')

three = (128.64, 127.37, 132.35)
mu = sum(three) / 3
ss = sum((v - mu) ** 2 for v in three)
print(f'three S values: mean {mu:.3f}, population sd {math.sqrt(ss / 3):.3f}, sample sd {math.sqrt(ss / 2):.3f} (paper 2.11)')

# 3) Paper's Sn(T) polynomial (Sec. 2.2, after Eq. 8).
c = [18.123, 1.6420e-2, -2.6611e-4, 1.1925e-6, -2.1104e-9, 1.6948e-12, -5.1597e-16]
snp = lambda T: sum(ci * T ** i for i, ci in enumerate(c))
print(f'Sn_poly(150) = {snp(150):.3f};  Sn_poly(423.15) = {snp(423.15):.3f};  Sn_poly(25) = {snp(25):.3f}')

# 4) ITS-90 type K reference function, 0..1372 degC (NIST SRD 60 coefficients), E in mV.
ck = [-0.176004136860e-01, 0.389212049750e-01, 0.185587700320e-04, -0.994575928740e-07,
      0.318409457190e-09, -0.560728448890e-12, 0.560750590590e-15, -0.320207200030e-18,
      0.971511471520e-22, -0.121047212750e-25]
a0, a1, a2 = 0.118597600000e+00, -0.118343200000e-03, 0.126968600000e+03
E = lambda t: sum(ci * t ** i for i, ci in enumerate(ck)) + a0 * math.exp(a1 * (t - a2) ** 2)
dE = lambda t: (sum(i * ci * t ** (i - 1) for i, ci in enumerate(ck) if i)
                + a0 * math.exp(a1 * (t - a2) ** 2) * 2 * a1 * (t - a2))
for t, ref in ((100, 4.096), (150, 6.138), (200, 8.138), (500, 20.644), (1000, 41.276)):
    print(f'control E({t}) = {E(t):.4f} mV (NIST table {ref})')
stc150 = dE(150) * 1000
print(f'STC(150 degC) = dE/dt = {stc150:.3f} uV/K; central difference {(E(150.001) - E(149.999)) / 0.002 * 1000:.3f}')
print(f'Eq8 k=0.727, STC={stc150:.3f}, Sn={Sn:.2f}: S = {eq8n(kr, stc150, Sn):.2f}')
print(f'Eq8 k=0.727, STC={stc150:.3f}, Sn=+Sn_poly(150): S = {eq8n(kr, stc150, snp(150)):.2f}')
print(f'Eq8 k=0.727, STC={stc150:.3f}, Sn=-Sn_poly(150): S = {eq8n(kr, stc150, -snp(150)):.2f}')
print(f'Eq6 with STC(150): Sp = STC + Sn = {stc150 + Sn:.2f}; Eq6 would give S = {105 + stc150 + Sn:.2f}')

# Negative control: inverted slope convention (k = dUn/dUp = 1/0.727) gives a negative S.
print(f'negative control, k=1/0.727: S = {eq8n(1 / kr, Sp - Sn, Sn):.2f}')

# 5) Table 1 values (all printed in Ohm*m), relative deviation and conductivity equivalent.
for name, got, lit in (('Ni', 7.57e-8, 6.99e-8), ('Cr20Ni80', 1.16e-6, 1.10e-6)):
    print(f'{name}: {got:.3g} vs {lit:.3g} Ohm*m, deviation {100 * (got / lit - 1):+.1f}%, '
          f'1/rho = {1 / got:.3g} S/m')
