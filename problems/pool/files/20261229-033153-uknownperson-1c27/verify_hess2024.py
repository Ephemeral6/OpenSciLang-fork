"""Independent numerical verification of Biran et al. (2024),
Hydrol. Earth Syst. Sci. 28, 4755-4770, https://doi.org/10.5194/hess-28-4755-2024
for OpenSciLang verification of legacy-e463023b61a1.
Standard library only; no external inputs or local paths.
"""
from fractions import Fraction
import math

LOW_PH = 7.3
HIGH_PH = 12.3
KW = 1e-14

print("=== 1. Eq. (8) (p. 4758) ===")
oh_l = 10.0 ** (-(14.0 - LOW_PH))
oh_h = 10.0 ** (-(14.0 - HIGH_PH))
h_l = 10.0 ** (-LOW_PH)
h_h = 10.0 ** (-HIGH_PH)
print(f"[OH-] low={oh_l:.6e} M, high={oh_h:.6e} M, ratio={oh_h/oh_l:.1f}")
for c in (0.0, 0.25, 0.5, 0.9, 0.9968477, 0.999994, 1.0):
    oh_m = c * oh_l + (1.0 - c) * oh_h
    eq8_lit = -(14.0 - math.log10(oh_m))
    ph_oh = 14.0 + math.log10(oh_m)
    ph_oh_no_outer_minus = 14.0 - math.log10(oh_m)
    ph_h = -math.log10(c * h_l + (1.0 - c) * h_h)
    net = c * (h_l - oh_l) + (1.0 - c) * (h_h - oh_h)
    h_ex = 0.5 * (net + math.sqrt(net * net + 4.0 * KW))
    ph_ex = -math.log10(h_ex)
    diff = ph_oh - eq8_lit
    print(
        f"C={c:9.7f}: lit={eq8_lit:8.4f}, no_outer={ph_oh_no_outer_minus:7.4f}, "
        f"OH_corr={ph_oh:7.4f}, exact_Kw={ph_ex:7.4f}, H_lin={ph_h:7.4f}, delta={diff:.6f}"
    )

c_oh_98 = (oh_h - 10.0 ** (-(14.0 - 9.8))) / (oh_h - oh_l)
c_h_98 = (10.0 ** (-9.8) - h_h) / (h_l - h_h)
print(f"pH=9.8 contour: C_OH={c_oh_98:.6f}, C_H={c_h_98:.6f}, sum={c_oh_98 + c_h_98:.12f}")


def bisect_x(fn, target=9.8, w=0.15):
    lo, hi = 0.0, 1.3
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        c = 0.5 * math.erfc((mid - 0.65) / w)
        if fn(c) < target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


x_oh = bisect_x(lambda c: 14.0 + math.log10(c * oh_l + (1.0 - c) * oh_h))
x_h = bisect_x(lambda c: -math.log10(c * h_l + (1.0 - c) * h_h))
print(f"erfc(w=0.15 mm) pH=9.8: x_OH={x_oh:.4f} mm, x_H={x_h:.4f} mm, sum={x_oh + x_h:.6f}")

ph_lin_2_12 = 14.0 + math.log10(0.5 * 1e-12 + 0.5 * 1e-2)
net_2_12 = 0.5 * (1e-2 - 1e-12) + 0.5 * (1e-12 - 1e-2)
ph_ex_2_12 = -math.log10(0.5 * (net_2_12 + math.sqrt(net_2_12 ** 2 + 4 * KW)))
print(f"50:50 pH2+pH12: OH_corr={ph_lin_2_12:.4f}, exact={ph_ex_2_12:.4f}, err={ph_lin_2_12 - ph_ex_2_12:+.4f}")

c_oh_75 = (oh_h - 10.0 ** (-6.5)) / (oh_h - oh_l)
print(f"pH_OH <= 7.5 requires C >= {c_oh_75:.8f}")
print(f"D_OH(T2)/D_R6G = {5.27e-5 / 0.4e-5:.3f}")

print("\n=== 2. Eq. (12) (p. 4764) ===")
R = 8.314462618
T = 298.15
F = 96485.33212
VT = R * T / F
D_OH = 5.3e-5
U_OH = 20e-4
DX = 0.0475
E = -2.5693
J_E_claimed = 2e-7
c_hi = oh_h * 1e-3
c_lo = oh_l * 1e-3
dc = c_hi - c_lo
j_d = D_OH * dc / DX
j_d_t2 = 5.27e-5 * dc / DX
j_e_hi = U_OH * c_hi * abs(E)
j_e_mid = U_OH * 0.5 * (c_hi + c_lo) * abs(E)
print(f"VT = RT/F = {VT:.7f} V; |E|/VT = {abs(E)/VT:.5f}; |E|*dx/VT = {abs(E)*DX/VT:.5f}")
print(f"C_hi={c_hi:.5e}, C_lo={c_lo:.5e}, dC={dc:.5e} mol cm^-3")
print(f"|J_D|={j_d:.5e} (T2 D: {j_d_t2:.5e}) mol cm^-2 s^-1")
print(f"|J_E(C_hi)|={j_e_hi:.5e} ({j_e_hi/j_d:.3f}x |J_D|)")
print(f"|J_E(C_mid)|={j_e_mid:.5e} ({j_e_mid/j_d:.3f}x |J_D|)")
print(f"Claimed J_E={J_E_claimed:.2e} -> J_E/|J_D|={J_E_claimed/j_d:.3f}x")
print(f"Inversion factor vs claimed 1e-2..1e-3: {J_E_claimed/j_d * 100:.1f}x .. {J_E_claimed/j_d * 1000:.1f}x")

print(f"Table 2 Einstein-Smoluchowski (F/RT = {1/VT:.4f} V^-1):")
for name, d, u in [("H+", 9.31e-5, 36.2e-4), ("OH-", 5.27e-5, 20.6e-4), ("Cl-", 2.01e-5, 7.91e-4), ("Na+", 1.33e-5, 5.2e-4)]:
    ratio = u / d
    err = (ratio * VT - 1.0) * 100.0
    print(f"  {name:3s}: u/D={ratio:.3f} V^-1 ({err:+.2f}%), |J_E|/|J_D|(C=dC)={ratio*abs(E)*DX:.4f}")

D_na, D_oh_t2 = 1.33e-5, 5.27e-5
D_naoh = 2 * D_na * D_oh_t2 / (D_na + D_oh_t2)
je_jd_amb = -(D_oh_t2 - D_na) / (D_oh_t2 + D_na)
print(f"Ambipolar NaOH: D_NaOH={D_naoh:.5e} cm^2/s ({D_oh_t2/D_naoh:.3f}x slower), J_E/J_D(OH-)={je_jd_amb:+.4f}")

print("\n=== 3. Velocities, Residence Time, Tables 1-3 ===")
A = 1.3 * 0.05
Q100 = 100.0 / 3600.0
q100 = Q100 / A
q200 = 2 * Q100 / A
print(f"A={A:.4f} mm^2; Q=100 uL/h -> q={q100:.4f} mm/s; Q=200 -> q={q200:.4f} mm/s; q200/0.60={q200/0.60:.4f} mm/s")
print(f"L/v_d = 4.5 / 0.142 = {4.5/0.142:.4f} s ({(4.5/0.142)/10:.3f}x 10 s)")

t1 = [(0.0, 0.68, 1.0, 1.47), (0.01, 0.64, 1.01, 1.58), (0.1, 0.64, 1.1, 1.72), (0.5, 0.62, 1.5, 2.42)]
print("Table 1 Pe_eff/Pe = T/phi:")
for s, phi, tau, pub in t1:
    val = tau / phi
    print(f"  s/R={s:4.2f}: T/phi={val:.5f}, pub={pub:.2f}, |diff|={abs(val-pub):.5f} (<=0.005: {abs(val-pub)<=0.005})")

R_cm = Fraction(5, 1000)
vd_nom = Fraction(142, 1000)
vd_lo, vd_hi = Fraction(1415, 10000), Fraction(1425, 10000)
vd10_lo, vd10_hi = Fraction(1415, 100000), Fraction(1425, 100000)
t2 = [
    ("H+",       Fraction(931, 10**7), Fraction(5, 10**8), Fraction(76, 10),  Fraction(5, 100), Fraction(76, 100), Fraction(5, 1000)),
    ("OH-",      Fraction(527, 10**7), Fraction(5, 10**8), Fraction(137, 10), Fraction(5, 100), Fraction(13, 10),  Fraction(5, 100)),
    ("Cl-",      Fraction(201, 10**7), Fraction(5, 10**8), Fraction(35, 1),   Fraction(5, 10),  Fraction(35, 10),  Fraction(5, 100)),
    ("Na+",      Fraction(133, 10**7), Fraction(5, 10**8), Fraction(53, 1),   Fraction(5, 10),  Fraction(53, 10),  Fraction(5, 100)),
    ("Pyranine", Fraction(15, 10**6),  Fraction(5, 10**7), Fraction(47, 1),   Fraction(5, 10),  Fraction(47, 10),  Fraction(5, 100)),
    ("R6G",      Fraction(4, 10**6),   Fraction(5, 10**7), Fraction(178, 1),  Fraction(5, 10),  Fraction(17, 1),   Fraction(5, 10)),
]
print("Table 2 half-ULP:")
for sp, d, hd, p100, hp100, p10, hp10 in t2:
    pe_n = float(vd_nom * R_cm / d)
    pe_lo = float(vd_lo * R_cm / (d + hd))
    pe_hi = float(vd_hi * R_cm / (d - hd))
    ok100 = (p100 - hp100 <= vd_hi * R_cm / (d - hd)) and (p100 + hp100 >= vd_lo * R_cm / (d + hd))
    ok10_dir = (p10 - hp10 <= vd10_hi * R_cm / (d - hd)) and (p10 + hp10 >= vd10_lo * R_cm / (d + hd))
    ok10 = (p100 - hp100 <= 10 * (p10 + hp10)) and (p100 + hp100 >= 10 * (p10 - hp10))
    print(
        f"  {sp:8s}: calc={pe_n:7.3f} [{pe_lo:7.3f},{pe_hi:7.3f}] pub={float(p100):5.1f}/{float(p10):4.2f} "
        f"ok100={ok100} ok10_dir={ok10_dir} ok_10to1={ok10}"
    )

t3 = [(0.0, 0.68, 1.00, 0.146, 0.20, 69, 0.297),
      (0.01, 0.64, 1.01, 0.155, 0.19, 40, 0.310),
      (0.1, 0.64, 1.10, 0.155, 0.19, 34, 0.336),
      (0.5, 0.62, 1.50, 0.162, 0.19, 13, 0.468)]
vphi = [v * phi for _, phi, _, v, _, _, _ in t3]
print("Table 3 v_d*phi:", [round(x, 5) for x in vphi], f"spread={(max(vphi)-min(vphi))/min(vphi)*100:.2f}%")
print(f"Table 3 v_d spread={(0.162-0.146)/0.146*100:.2f}%")
print(f"Table 3 transit times L/v_d: {[round(4.5/v, 2) for _, _, _, v, _, _, _ in t3]} s")
print(f"Table 3 transit times L/(v_d/phi): {[round(4.5/(v/p), 2) for _, p, _, v, _, _, _ in t3]} s")
print(f"Hele-Shaw k_max = h^2/12 = {0.05**2/12 * 1e6:.2f} x 10^-6 mm^2")
print("Table 3 MSD * (Pe_eff/Pe) arithmetic check vs Table 1:")
for (s, phi, tau, v, msd, k, prod), (_, _, _, r1) in zip(t3, t1):
    calc_t1 = msd * r1
    calc_exact = msd * (tau / phi)
    print(f"  s/R={s:4.2f}: msd*T1={calc_t1:.4f}, msd*(T/phi)={calc_exact:.4f}, pub={prod:.3f}")
d_oh_mm2 = 5.27e-3
print(f"OH- 1D RMSD(10 s)={math.sqrt(2*d_oh_mm2*10):.4f} mm; MSD_1D={2*d_oh_mm2*10:.4f} mm^2; MSD_2D={4*d_oh_mm2*10:.4f} mm^2")
print(f"OH- 1D RMSD(4.5/0.146={4.5/0.146:.2f} s)={math.sqrt(2*d_oh_mm2*(4.5/0.146)):.4f} mm")
print(f"OH- 1D RMSD(4.5/0.142={4.5/0.142:.2f} s)={math.sqrt(2*d_oh_mm2*(4.5/0.142)):.4f} mm")

print("\n=== 4. Fixed-porosity pair (s/R = 0.01 vs 0.1 at phi = 0.64) ===")
print(f"T: 1.01 -> 1.10 ({(1.10/1.01 - 1)*100:+.2f}%)")
print(f"Pe_eff/Pe (exact): {1.01/0.64:.4f} -> {1.10/0.64:.4f} ({(1.10/1.01 - 1)*100:+.2f}%)")
print(f"Pe_eff/Pe (Table 1 rounded): 1.58 -> 1.72 ({(1.72/1.58 - 1)*100:+.2f}%)")
print(f"D_eff/D = phi/T: {0.64/1.01:.5f} -> {0.64/1.10:.5f} ({(1.01/1.10 - 1)*100:+.2f}%)")
print(f"k: 40 -> 34 ({(34/40 - 1)*100:+.2f}%)")
d_bulk_a = 527 * 0.64 / 1.01
d_bulk_b = 527 * 0.64 / 1.10
pe_d = 99 * 50 / (10 * 527)
pe_p = 100 * 99 * 50 / (640 * 527)
print(f"Worked example: v_p={99/0.64:.3f} um/s, Pe_Darcy={pe_d:.5f}, Pe_pore={pe_p:.5f}")
print(f"  Geom A: Pe_eff={pe_p*1.01:.5f}, D_bulk={d_bulk_a:.2f}e-11")
print(f"  Geom B: Pe_eff={pe_p*1.10:.5f}, D_bulk={d_bulk_b:.2f}e-11")

print("\n=== 5. Eq. (9) zero crossing & Pyranine Na+ ===")
print(f"Eq. (9) y = -exp(0.4977*x) + 935.7 = 0 at pH = {math.log(935.7)/0.4977:.4f}")
print(f"0.347 mM pyranine trisodium salt -> ~{3*0.347:.3f} mM Na+")
