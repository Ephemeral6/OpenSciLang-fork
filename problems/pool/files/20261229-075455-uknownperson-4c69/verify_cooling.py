"""Independent verification of pool/legacy-200c5c91c2ac (Newton cooling counterexamples)."""
from fractions import Fraction
import math


def main():
    print("=== A. Rational 3-sample discrimination ===")
    geo = [Fraction(4)]
    lin = [Fraction(4)]
    for _ in range(3):
        geo.append(geo[-1] / 2)
        lin.append(lin[-1] - 2)
    is_geo = lambda s: s[1] ** 2 == s[0] * s[2]
    is_ari = lambda s: s[0] + s[2] == 2 * s[1]
    print("  geo:", [str(x) for x in geo], "geom?", is_geo(geo), "arith?", is_ari(geo))
    print("  lin:", [str(x) for x in lin], "geom?", is_geo(lin), "arith?", is_ari(lin))

    print("\n=== B. Omitting ambient temperature ===")
    Ta, T0, q = 20.0, 100.0, 0.5
    corr = [Ta + (T0 - Ta) * q**n for n in range(4)]
    wrong_c = [T0 * q**n for n in range(4)]
    wrong_k = [round((T0 + 273.15) * q**n - 273.15, 5) for n in range(4)]
    print("  correct:", corr)
    print("  wrong_C:", wrong_c)
    print("  wrong_K:", wrong_k)

    print("\n=== C. Explicit Euler stability (k=1, dT0=80) ===")
    for dt in (0.5, 1.0, 1.5, 2.0, 2.5):
        fac = 1.0 - dt
        print(f"  dt={dt:3.1f}: factor={fac:+.1f}, step4={80.0 * fac**4:+.4f}, exact={80.0 * math.exp(-4*dt):.6f}")

    print("\n=== D. Radiative equivalent coefficient h_rad (eps=0.8, Ta=10C, sigma=5.67e-8) ===")
    sigma, eps, K = 5.67e-8, 0.8, 273.15
    TaK = 10.0 + K
    h0 = 4.0 * eps * sigma * TaK**3
    hrad = lambda TK: eps * sigma * (TK * TK + TaK * TaK) * (TK + TaK)
    print(f"  h0 = {h0:.6f} W/(m^2 K)")
    for tC in (20, 50, 232, 327, 631, 1000):
        hr = hrad(tC + K)
        print(f"  T={tC:4d} C: h_rad={hr:.4f} ({hr/h0:.4f}x h0)")
    print(f"  Pure-convection check at h=100, T=1000 C: limit h0/h={h0/100:.4f}, actual h_rad/h={hrad(1000+K)/100:.4f}")

    print("\n=== E. Iron plate (V/A=0.005 m, rho=7870, c=450) Euler + independent midpoint integral ===")
    mcA = 7870.0 * 450.0 * 0.005

    def euler_run(h, dt):
        T = 1000.0 + K
        t = 0.0
        cr = {}
        marks = [631, 327, 232, 36]
        while marks:
            Tn = T - dt * (h * (T - TaK) + eps * sigma * (T**4 - TaK**4)) / mcA
            while marks and Tn <= marks[0] + K < T:
                m = marks.pop(0)
                cr[m] = t + dt * (T - (m + K)) / (T - Tn)
            T = Tn
            t += dt
        k = math.log((232.0 - 10.0) / (36.0 - 10.0)) / (cr[36] - cr[232])
        inv = lambda m: 10.0 + 222.0 * math.exp(k * (cr[232] - cr[m]))
        hot = math.log(2.0) * mcA / (h + hrad(1000.0 + K))
        cold = math.log(2.0) * mcA / (h + h0)
        return inv(631), inv(327), hot, cold, (h + hrad(1000.0 + K)) / (h + h0)

    def midpoint_integral_time(h, T_hi, T_lo, n=10000):
        a, b = T_lo + K, T_hi + K
        dT = (b - a) / n
        s = 0.0
        for i in range(n):
            Tm = a + (i + 0.5) * dT
            s += 1.0 / ((h + hrad(Tm)) * (Tm - TaK))
        return s * dT

    for h in (10, 25, 50, 100):
        e01 = euler_run(h, 0.01)
        e001 = euler_run(h, 0.001)
        # Independent exact ODE separation-of-variables midpoint integral
        t_cal = midpoint_integral_time(h, 232.0, 36.0)
        k_mid = math.log((232.0 - 10.0) / (36.0 - 10.0)) / t_cal
        sb_mid = 10.0 + 222.0 * math.exp(k_mid * midpoint_integral_time(h, 631.0, 232.0))
        pb_mid = 10.0 + 222.0 * math.exp(k_mid * midpoint_integral_time(h, 327.0, 232.0))
        print(
            f"  h={h:3d}: Euler(.01) Sb={e01[0]:.1f} Pb={e01[1]:.1f} hot={e01[2]:.1f}s cold={e01[3]:.1f}s ratio={e01[4]:.2f} | "
            f"Euler(.001) Sb={e001[0]:.1f} Pb={e001[1]:.1f} | Midpt Sb={sb_mid:.2f} Pb={pb_mid:.2f}"
        )

    print("\n=== F. Historical scale conversions (12=36C or 33=100C) ===")
    for p in (72, 96, 97, 145, 146):
        print(f"  {p:3d} parts: (12=36C) {p*3.0:.1f} C, (33=100C) {p*100.0/33.0:.1f} C")


if __name__ == "__main__":
    main()
