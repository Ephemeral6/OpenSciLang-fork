# Independent check of three claims about Newton's cooling law (1701, "Scala graduum caloris").
# Pure numpy/scipy; no inputs. Lumped iron plate: rho*c(T)*L dT/dt = -[h (T-Ta) + eps*sigma*(T^4-Ta^4)].
import numpy as np
from scipy.integrate import quad

SIG = 5.670374419e-8
K0 = 273.15

# C1: three equally spaced samples of the excess temperature
for seq in ([4, 2, 1], [4, 2, 0]):
    a, b, c = seq
    geo = (b * b == a * c)          # theta_n = theta_0 r^n  <=>  b^2 = a c
    lin = (b - a == c - b)          # theta_n = theta_0 - n d  <=>  equal decrements
    print(f"C1 {seq}: geometric fits={geo}, linear fits={lin}")

def ratio_rad(Tc, Tac):
    T, Ta = Tc + K0, Tac + K0
    return (T * T + Ta * Ta) * (T + Ta) / (4 * Ta ** 3)

print("\nC2 h_rad(T)/h_rad(dT->0) = (T^2+Ta^2)(T+Ta)/(4 Ta^3)")
for Tac in (0, 10, 15, 20, 25):
    print(f"  Ta={Tac:2d} C: 631 C -> {ratio_rad(631, Tac):6.2f}   1000 C -> {ratio_rad(1000, Tac):6.2f}")

print("\nC3 (h + h_rad(1000 C)) / (h + h_rad,0)")
for eps in (0.6, 0.7, 0.8, 0.9, 1.0):
    for Tac in (10, 20):
        Ta = Tac + K0
        h0 = 4 * eps * SIG * Ta ** 3
        h1 = eps * SIG * ratio_rad(1000, Tac) * 4 * Ta ** 3
        r = [(h + h1) / (h + h0) for h in (10, 100)]
        print(f"  eps={eps:.1f} Ta={Tac} C: h_rad0={h0:5.2f} h_rad(1000)={h1:6.1f} W/m2K; "
              f"ratio h=10: {r[0]:5.2f}, h=100: {r[1]:5.2f}")

# cp of alpha iron from NIST WebBook Shomate coefficients (Chase 1998), J/mol K, t = T/1000
SHO = {(298, 700): (18.42868, 24.64301, -8.913720, 9.664706, -0.012643),
       (700, 1042): (-57767.65, 137919.7, -122773.2, 38682.42, 3993.080)}

def cp_shomate(TK):
    for (lo, hi), (A, B, C, D, E) in SHO.items():
        if lo <= TK <= hi or (TK < 298 and lo == 298):
            t = TK / 1000
            return A + B * t + C * t * t + D * t ** 3 + E / (t * t)
    raise ValueError(TK)

CP_REF = cp_shomate(298.15)
print("\nNIST Shomate cp(alpha-Fe), J/kg K:",
      {Tc: round(cp_shomate(Tc + K0) / 0.055845, 0) for Tc in (25, 232, 400, 631)})

def cp(TK, var):
    return 1.0 if var == "const" else cp_shomate(TK) / CP_REF

def t_between(T_hi, T_lo, h, eps, Ta, var):
    """time (arbitrary units, rho*L*cp300 = 1) to cool from T_hi to T_lo (K)"""
    f = lambda T: cp(T, var) / (h * (T - Ta) + eps * SIG * (T ** 4 - Ta ** 4))
    return quad(f, T_lo, T_hi, limit=200)[0]

T_SB, T_SN, T_BOIL, T_BODY = 630.6, 231.9, 100.0, 36.0

def newton_sb(h, eps, Tac, cal_lo, var):
    """Newton's procedure: excess over air decays geometrically with time.
    k calibrated between tin (232 C) and a lower thermometer point; Sb temperature
    inferred from the time the plate takes to go from Sb freezing to tin freezing."""
    Ta = Tac + K0
    th_sn, th_lo = T_SN - Tac, cal_lo - Tac
    k = np.log(th_sn / th_lo) / t_between(T_SN + K0, cal_lo + K0, h, eps, Ta, var)
    dt = t_between(T_SB + K0, T_SN + K0, h, eps, Ta, var)
    return Tac + th_sn * np.exp(k * dt)

print("\nC4 Sb freezing point inferred by Newton's equal-ratio method (true 630.6 C)")
for var in ("const", "cp(T)"):
    for cal, name in ((T_BODY, "tin+body 36C"), (T_BOIL, "tin+boil 100C")):
        for eps in (0.6, 0.8, 0.9):
            for Tac in (10, 20):
                vals = [newton_sb(h, eps, Tac, cal, var) for h in (10, 25, 50, 100)]
                print(f"  cp={var:5s} cal={name:13s} eps={eps} Ta={Tac}: " +
                      "  ".join(f"h={h} {v:6.1f}" for h, v in zip((10, 25, 50, 100), vals)) + " C")

# controls: pure convection (eps=0, const cp) must return 630.6 exactly; strong radiation lowers it
print("\ncontrol eps->0, h=10, const cp:", round(newton_sb(10, 1e-12, 10, T_BODY, "const"), 3))
print("control h->0 (radiation only), eps=0.8:", round(newton_sb(1e-9, 0.8, 10, T_BODY, "const"), 1))
print("control eps->0, h=10, cp(T) (heat capacity effect alone):",
      round(newton_sb(10, 1e-12, 10, T_BODY, "cp(T)"), 1))
