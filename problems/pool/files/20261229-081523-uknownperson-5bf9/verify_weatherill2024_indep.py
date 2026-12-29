"""Independent mathematical verification of Weatherill et al. (2024),
NHESS 24, 1795-1834 (doi:10.5194/nhess-24-1795-2024).

Uses published OpenQuake (gem/oq-engine@c4a2e812) coefficient values for
AbrahamsonEtAl2015 (BCHydro) and KothaEtAl2020 (SlopeGeology / quadratic site).
Pure Python 3.12 stdlib, zero external dependencies, zero bare asserts.
"""
import math


def check(cond, msg):
    if not cond:
        raise SystemExit(f"CHECK FAILED: {msg}")


def s_func(x, a=-100.0, b=100.0):
    if x <= a:
        return 0.0
    if x <= 0.5 * (a + b):
        return 2.0 * ((x - a) / (b - a)) ** 2
    if x < b:
        return 1.0 - 2.0 * ((x - b) / (b - a)) ** 2
    return 1.0


def main():
    print("=== 1. Logic-tree combinatorics & Fig. 6 legend ===")
    actual = (15 ** 4) * (15 + 4)
    printed = (15 ** 4) * 21
    check(actual == 961_875 and printed == 1_063_125 and printed - actual == 101_250, "tree product")
    check(9 ** 6 == 531_441 and 9 ** 6 - 531_331 == 110, "9^6 typo")
    w3 = (0.167, 0.666, 0.167)
    m_bad = w3[0] * 1.732051 + w3[1] * 1.732051 - w3[2] * 1.732051
    m2_bad = sum(w * 1.732051 ** 2 for w in w3)
    check(abs(m_bad - 1.1535) < 1e-3 and abs(m2_bad - 3.0) < 1e-3, "Fig. 6 broken moments")
    print(f"15^4*19={actual:,} vs 15^4*21={printed:,} (+101,250, +10.53%); 9^6={9**6:,} vs 531,331; Fig.6 mean={m_bad:+.4f}, E[eps^2]={m2_bad:.4f}")

    print("\n=== 2. Eq. (12) forearc/backarc taper complement & OpenQuake BCHydro ratios ===")
    for x in (-150, -100, -50, 0, 50, 100, 150):
        check(abs(s_func(x) + s_func(-x) - 1.0) < 1e-15, f"complement at {x}")
    f_si_300 = 1.3042 + (-1.36) * math.log(300.0 / 40.0)
    f_ss_300 = 1.3997 + (-1.8) * math.log(300.0 / 40.0)
    f_ss_120 = 1.3997 + (-1.8) * math.log(120.0 / 40.0)
    dtaper = s_func(60.0) - s_func(-60.0)
    check(abs(dtaper - 0.84) < 1e-12, "taper diff at xvf=+60")
    si_back, si_fore = math.exp(-f_si_300), math.exp(f_si_300)
    ss_back, ss_trans = math.exp(-f_ss_300), math.exp(dtaper * f_ss_120)
    check(abs(si_back - 4.2041) < 1e-3 and abs(ss_back - 9.2732) < 1e-3, "BCHydro backarc ratios")
    print(f"SInter backarc={si_back:.4f}x, forearc={si_fore:.4f}x; SSlab backarc={ss_back:.4f}x, xvf=+60={ss_trans:.4f}x")

    print("\n=== 3. Eq. (6) omitted ln() bias (OpenQuake kotha_2020.py g2) ===")
    g2_45 = 0.2474533712720740
    g2_02s = -0.02203326475372750
    ref800 = math.exp(g2_45)
    v150 = math.exp(g2_45 * ((150.0 / 800.0) ** 2 - math.log(150.0 / 800.0) ** 2))
    v1500 = math.exp(g2_45 * ((1500.0 / 800.0) ** 2 - math.log(1500.0 / 800.0) ** 2))
    s001 = math.exp(g2_02s * ((0.001 / 0.1) ** 2 - math.log(0.001 / 0.1) ** 2))
    check(abs(ref800 - 1.2808) < 1e-3 and abs(v150 - 0.5042) < 1e-3 and abs(v1500 - 2.1645) < 1e-3, "Eq. 6 vs30 ratios")
    print(f"T=4.5 s: Vs30=800 -> {ref800:.4f}x, 150 -> {v150:.4f}x, 1500 -> {v1500:.4f}x; T=0.2 s slope=0.001 -> {s001:.4f}x")

    print("\n=== 4. Eq. (7) slope cut-off x_c=0.1 vs OpenQuake [0.0005, 0.3] ===")
    v2s = {
        "pga": -0.07866419 - 0.00317088,
        "1.0": -0.12131011 - 0.03943641,
        "2.0": -0.12617452 - 0.06746935,
        "3.0": -0.11745721 - 0.06637460,
    }
    ratios = {k: 3.0 ** (-v) for k, v in v2s.items()}
    flat = (5e-4 / 1e-5) ** (-v2s["2.0"])
    check(abs(ratios["pga"] - 1.0941) < 1e-3 and abs(ratios["2.0"] - 1.2371) < 1e-3 and abs(flat - 2.1330) < 1e-3, "Eq. 7 ratios")
    print(f"HOLOCENE slope=0.3: {', '.join(f'{k}={v:.4f}x' for k,v in ratios.items())}; flat 1e-5 at 2.0 s={flat:.4f}x")

    print("\n=== 5. Eqs. (9)-(10) PGA_1100 vs PGA_1000 & Eq. (1) units ===")
    pga_r = math.exp((0.98 + (-1.186) * 1.18) * math.log(1100.0 / 1000.0))
    check(abs(pga_r - 0.96081) < 1e-4, "PGA_1100/PGA_1000")
    conv = 100.0 * 9.80665
    print(f"PGA_1100/PGA_1000={pga_r:.5f} ({(pga_r-1)*100:+.2f}%); -ln(100*g)={-math.log(conv):.5f} ({conv:.3f}x)")
    print("ALL INDEPENDENT NHESS CHECKS PASSED")


if __name__ == "__main__":
    main()
