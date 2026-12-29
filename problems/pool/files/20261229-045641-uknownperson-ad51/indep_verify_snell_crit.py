"""Independent verification of legacy-cd116c321af1 (Snell-Descartes u8^4 quantization, dispersion, paraxial bounds).

Portable stdlib-only script. Does NOT import or execute any repository/author script.
Sellmeier coefficients are copied verbatim from the pinned CC0 refractiveindex.info-database
commit e6d15e364f70de1cad8a96a20f75689f2fba8b21 (Malitson.yml and SCHOTT N-BK7.yml).
Runs identically under normal Python 3 and python -O (uses explicit check(), no assert).
"""

from fractions import Fraction as F
import math


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


# Exact predicate matching kernel/snell/src/lib.rt (read-only audit at commit 75eea08)
def snell_tx(n1, n2, h1, R):
    if n1 == 0 or n2 == 0 or R == 0 or h1 > R:
        return False
    return n1 * h1 <= n2 * R


def snell_tir(n1, n2, h1, R):
    if n1 == 0 or n2 == 0 or R == 0 or h1 > R:
        return False
    return n1 * h1 > n2 * R


def snell_refract(n1, n2, h1, R):
    return (n1 * h1, n2) if snell_tx(n1, n2, h1, R) else None


def best_u8_pair(ratio):
    best = None
    for q in range(1, 256):
        p = round(ratio * q)
        if 1 <= p <= 255:
            err = abs(p / q - ratio)
            key = (err, p + q, p, q)
            if best is None or key < best:
                best = key
    err, _, p, q = best
    g = math.gcd(p, q)
    return p // g, q // g, err


def three_way(n1, n2, h1, R, n1_rounded=False, n2_rounded=False):
    h_lo = max(F(0), F(2 * h1 - 1, 2))
    h_hi = min(F(R), F(2 * h1 + 1, 2))
    n1_lo, n1_hi = (F(2 * n1 - 1, 2), F(2 * n1 + 1, 2)) if n1_rounded else (F(n1), F(n1))
    n2_lo, n2_hi = (F(2 * n2 - 1, 2), F(2 * n2 + 1, 2)) if n2_rounded else (F(n2), F(n2))
    may_tx = n1_lo * h_lo <= n2_hi * R
    may_tir = n1_hi * h_hi > n2_lo * R
    if may_tx and not may_tir:
        return "settled_transmits"
    if may_tir and not may_tx:
        return "settled_tir"
    return "undecided"


def n_malitson_sio2(lam_um):
    l2 = lam_um * lam_um
    return math.sqrt(
        1.0
        + 0.6961663 * l2 / (l2 - 0.0684043 ** 2)
        + 0.4079426 * l2 / (l2 - 0.1162414 ** 2)
        + 0.8974794 * l2 / (l2 - 9.896161 ** 2)
    )


def n_schott_nbk7(lam_um):
    l2 = lam_um * lam_um
    return math.sqrt(
        1.0
        + 1.03961212 * l2 / (l2 - 0.00600069867)
        + 0.231792344 * l2 / (l2 - 0.0200179144)
        + 1.01046945 * l2 / (l2 - 103.560653)
    )


def bisect(fn, target, lo, hi, tol=1e-13):
    f_lo, f_hi = fn(lo) - target, fn(hi) - target
    check(f_lo * f_hi <= 0, f"Root not bracketed: {f_lo}, {f_hi}")
    for _ in range(120):
        mid = 0.5 * (lo + hi)
        if abs(hi - lo) < tol:
            return mid
        f_mid = fn(mid) - target
        if f_lo * f_mid <= 0:
            hi, f_hi = mid, f_mid
        else:
            lo, f_lo = mid, f_mid
    return 0.5 * (lo + hi)


def main():
    # Positive & negative controls on integer kernel predicate
    check(snell_tx(13, 11, 11, 13) and not snell_tir(13, 11, 11, 13), "exact grazing 13:11")
    check(snell_tx(25, 7, 7, 25) and not snell_tir(25, 7, 7, 25), "exact grazing 25:7")
    check(not snell_tx(3, 2, 67, 100) and snell_tir(3, 2, 67, 100), "TIR witness (3,2,67,100)")
    check(not snell_tx(1, 0, 0, 1) and not snell_tir(1, 0, 0, 1), "zero n2 invalid")
    check(snell_refract(3, 4, 87, 100) == (261, 4), "exact rational output")
    print("OK controls on snell integer predicate")

    print("\n=== 1. u8 quantization flips (13 witnesses) ===")
    for x, exp in ((1.5168, (226, 149)), (1.333, (4, 3)), (2.419, (254, 105)), (2.417, (29, 12))):
        check(best_u8_pair(x)[:2] == exp, f"best_u8_pair({x})")
    cases = [
        ("Descartes 3:2 glass->air", 1.5, 1.0, (3, 2), 100, 41.75, True, False),
        ("Descartes 3:2 glass->air", 1.5, 1.0, (3, 2), 255, 41.90, False, True),
        ("OpenStax crown 1.52->vac", 1.52, 1.0, (152, 100), 100, 41.00, True, False),
        ("OpenStax crown 1.52->vac", 1.52, 1.0, (152, 100), 255, 41.10, True, False),
        ("SCHOTT N-BK7 1.5168->air (naive)", 1.5168, 1.0, (152, 100), 100, 41.10, True, False),
        ("SCHOTT N-BK7 1.5168->air (naive)", 1.5168, 1.0, (152, 100), 255, 41.15, True, False),
        ("SCHOTT N-BK7 1.5168->air (best u8)", 1.5168, 1.0, (226, 149), 255, 41.30, False, True),
        ("OpenStax water 1.333->vac (naive)", 1.333, 1.0, (133, 100), 100, 48.80, False, True),
        ("OpenStax water 1.333->vac (naive)", 1.333, 1.0, (133, 100), 255, 48.64, False, True),
        ("OpenStax water 1.333->vac (best u8)", 1.333, 1.0, (4, 3), 255, 48.64, False, True),
        ("OpenStax diamond 2.419->vac (naive)", 2.419, 1.0, (242, 100), 100, 24.47, False, True),
        ("OpenStax diamond 2.419->vac (best u8)", 2.419, 1.0, (254, 105), 255, 24.43, False, True),
        ("OpenStax diamond 580nm 2.417->vac", 2.417, 1.0, (242, 100), 100, 24.48, False, True),
    ]
    for label, n1_r, n2_r, (n1, n2), R, th_deg, exp_true, exp_k in cases:
        tc = math.degrees(math.asin(n2_r / n1_r))
        h_max = (R * n2) // n1
        t_cut = math.degrees(math.asin(min(1.0, (h_max + 0.5) / R)))
        s1 = math.sin(math.radians(th_deg))
        sin2 = (n1_r / n2_r) * s1
        true_tx = sin2 <= 1.0
        h1 = round(R * s1)
        k_tx = snell_tx(n1, n2, h1, R)
        check(true_tx is exp_true and k_tx is exp_k and k_tx != snell_tir(n1, n2, h1, R), label)
        check((snell_refract(n1, n2, h1, R) is not None) == k_tx, label)
        tag = "FALSE_TIR" if (true_tx and not k_tx) else "FALSE_TX "
        print(f"  {label:38s} ({n1:3d},{n2:3d}) R={R:3d} tc={tc:.4f} cut={t_cut:.4f} band={abs(t_cut-tc):.4f} "
              f"th={th_deg:.2f}->h1={h1:3d} sin2={sin2:.6f} {tag} "
              f"3w(h1)={three_way(n1,n2,h1,R)} 3w(n1+h1)={three_way(n1,n2,h1,R,True)}")

    check(133 * 191.5 == 25469.5 and 133.5 * 191.5 == 25565.25, "water naive moment values")
    check(three_way(133, 100, 191, 255) == "settled_transmits", "h1-only fooled")
    check(three_way(133, 100, 191, 255, True) == "undecided", "n1+h1 catches")
    tc32 = math.degrees(math.asin(2 / 3))
    b100 = tc32 - math.degrees(math.asin(66.5 / 100))
    b255 = math.degrees(math.asin(170.5 / 255)) - tc32
    print(f"  3:2 non-monotonicity: R=100 band={b100:.6f} (FALSE_TIR), R=255 band={b255:.6f} (FALSE_TX), +{(b255/b100-1)*100:.2f}%")

    print("\n=== 2. Exhaustive parity theorem (coprime u8 x R=1..255) ===")
    odd_zeros = even_zeros = coprime_pairs = 0
    for n1 in range(2, 256):
        for n2 in range(1, n1):
            if math.gcd(n1, n2) != 1:
                continue
            coprime_pairs += 1
            for R in range(1, 256):
                h_max = (R * n2) // n1
                is_zero = (2 * R * n2 == (2 * h_max + 1) * n1)
                law = (n1 % 2 == 0) and (R % (n1 // 2) == 0) and ((R // (n1 // 2)) % 2 == 1)
                check(is_zero == law, f"parity violation at ({n1},{n2},{R})")
                if is_zero:
                    odd_zeros += (n1 % 2 == 1)
                    even_zeros += (n1 % 2 == 0)
    check(odd_zeros == 0 and even_zeros == 12820, f"counts {odd_zeros}, {even_zeros}")
    print(f"  coprime_pairs={coprime_pairs}, odd_n1_zeros={odd_zeros}, even_n1_zeros={even_zeros}")
    for n1, n2, R, exp_hc in ((4, 3, 254, F(381, 2)), (38, 25, 247, F(325, 2)), (226, 149, 113, F(149, 2))):
        check(F(R * n2, n1) == exp_hc, f"alignment {(n1, n2, R)}")
        print(f"  exact half-int: ({n1},{n2}) R={R} -> h_c={float(exp_hc):.1f}")

    print("\n=== 3. Undecided bins ===")
    for label, n1, n2, R, rounded in (
        ("3:2", 3, 2, 100, False), ("3:2", 3, 2, 255, False),
        ("152:100", 152, 100, 100, True), ("152:100", 152, 100, 255, True),
        ("133:100", 133, 100, 255, True), ("242:100", 242, 100, 255, True),
    ):
        u1 = [h for h in range(R + 1) if three_way(n1, n2, h, R) == "undecided"]
        if rounded:
            u2 = [h for h in range(R + 1) if three_way(n1, n2, h, R, True, False) == "undecided"]
            u3 = [h for h in range(R + 1) if three_way(n1, n2, h, R, True, True) == "undecided"]
            print(f"  {label:8s} R={R:3d}: h1={u1}, n1+h1={u2}, all3={u3}")
        else:
            print(f"  {label:8s} R={R:3d}: h1={u1}")

    print("\n=== 4. Exact max angular widths (all u8 pairs, R=100 vs R=255) ===")
    res = {}
    for R in (100, 255):
        max_ftx = max_ftir = max_bin = (0.0, None)
        for n1 in range(2, 256):
            for n2 in range(1, n1):
                tc = math.degrees(math.asin(n2 / n1))
                h_max = (R * n2) // n1
                t_cut = math.degrees(math.asin(min(1.0, (h_max + 0.5) / R)))
                lhs, rhs = (2 * h_max + 1) * n1, 2 * R * n2
                if lhs > rhs and (t_cut - tc) > max_ftx[0]:
                    max_ftx = (t_cut - tc, (n1, n2, tc, t_cut))
                elif lhs < rhs and (tc - t_cut) > max_ftir[0]:
                    max_ftir = (tc - t_cut, (n1, n2, tc, t_cut))
                for h in (h_max, h_max + 1):
                    if h > R:
                        continue
                    lo_ok = (2 * h - 1) * n1 < 2 * R * n2
                    hi_ok = (2 * R * n2 < 2 * R * n1) if h == R else (2 * R * n2 < (2 * h + 1) * n1)
                    if lo_ok and hi_ok:
                        lo_d = math.degrees(math.asin(max(0.0, (h - 0.5) / R)))
                        hi_d = math.degrees(math.asin(min(1.0, (h + 0.5) / R)))
                        if (hi_d - lo_d) > max_bin[0]:
                            max_bin = (hi_d - lo_d, (n1, n2, h, lo_d, hi_d))
        top_lo = math.degrees(math.asin((R - 0.5) / R))
        top_w = 90.0 - top_lo
        res[R] = (max_bin[0], top_w, max_ftx[0], max_ftir[0])
        print(f"  R={R:3d}: max_u8_bin={max_bin[0]:.6f} at {max_bin[1][:3]} [{max_bin[1][3]:.4f},{max_bin[1][4]:.4f}] | "
              f"top={top_w:.6f} | FALSE_TX={max_ftx[0]:.6f} at {max_ftx[1][:2]} | FALSE_TIR={max_ftir[0]:.6f} at {max_ftir[1][:2]}")
    print(f"  u8 critical-angle ceiling: asin(254/255) = {math.degrees(math.asin(254/255)):.6f} deg (min contrast {1/254:.4%})")
    print(f"  factors: bin={res[100][0]/res[255][0]:.2f}x, top={res[100][1]/res[255][1]:.2f}x, "
          f"ftx={res[100][2]/res[255][2]:.2f}x, ftir={res[100][3]/res[255][3]:.2f}x")

    print("\n=== 5. Chromatic dispersion dichroic TIR windows ===")
    check(abs(n_schott_nbk7(0.5875618) - 1.5168) < 1e-5, "N-BK7 d-line")
    print(f"  Malitson SiO2: n(660nm)={n_malitson_sio2(0.660):.6f}, n(410nm)={n_malitson_sio2(0.410):.6f}")
    print(f"  SCHOTT N-BK7 : n(587.6nm)={n_schott_nbk7(0.5875618):.6f}, n(660nm)={n_schott_nbk7(0.660):.6f}, n(410nm)={n_schott_nbk7(0.410):.6f}")
    for label, nr, nv, ne, th, fn in (
        ("Malitson 1965 SiO2->air", n_malitson_sio2(0.660), n_malitson_sio2(0.410), 1.0, 43.15, n_malitson_sio2),
        ("SCHOTT N-BK7->air", n_schott_nbk7(0.660), n_schott_nbk7(0.410), 1.0, 41.10, n_schott_nbk7),
        ("OpenStax crown->vac", 1.512, 1.530, 1.0, 41.10, None),
        ("OpenStax flint->vac", 1.662, 1.698, 1.0, 36.50, None),
        ("OpenStax flint->air(1.000293)", 1.662, 1.698, 1.000293, 36.50, None),
        ("OpenStax water->vac", 1.331, 1.342, 1.0, 48.44, None),
        ("OpenStax diamond->vac", 2.410, 2.458, 1.0, 24.26, None),
    ):
        tcv, tcr = math.degrees(math.asin(ne / nv)), math.degrees(math.asin(ne / nr))
        s1 = math.sin(math.radians(th))
        s2r, s2v = (nr / ne) * s1, (nv / ne) * s1
        check(s2r < 1.0 < s2v, label)
        lam_s = f", lambda_c={bisect(fn, ne / s1, 0.40, 0.70)*1000:.2f} nm" if fn else ""
        print(f"  {label:30s}: ({tcv:.4f}, {tcr:.4f}] w={tcr-tcv:.4f} deg | th={th:.2f}: "
              f"red={s2r:.6f} ({math.degrees(math.asin(s2r)):.2f} deg), vio={s2v:.6f}{lam_s}")

    print("\n=== 6. Paraxial breakdown bounds ===")
    for label, n1, n2 in (("Air->Water (3:4)", 3, 4), ("Air->Glass (2:3)", 2, 3),
                          ("Water->Air (4:3)", 4, 3), ("Glass->Air (3:2)", 3, 2)):
        r = n1 / n2
        tmax = math.pi / 2 if r <= 1 else math.asin(1 / r)
        t_re = bisect(lambda t: abs(r * t - math.asin(r * math.sin(t))) / math.asin(r * math.sin(t)), 0.01, 1e-9, tmax - 1e-12)
        t_rp = bisect(lambda t: abs(r * t - math.asin(r * math.sin(t))) / (r * t), 0.01, 1e-9, tmax - 1e-12)
        t_05 = bisect(lambda t: abs(math.degrees(r * t - math.asin(r * math.sin(t)))), 0.5, 1e-9, tmax - 1e-12)
        e1, p1 = math.degrees(math.asin(r * math.sin(t_re))), math.degrees(r * t_re)
        e5, p5 = math.degrees(math.asin(r * math.sin(t_05))), math.degrees(r * t_05)
        check((p1 > e1) if r < 1 else (p1 < e1), label)
        print(f"  {label:16s}: 1% rel(ex)={math.degrees(t_re):.4f} (t2_ex={e1:.4f}, t2_px={p1:.4f}, rel(px)={math.degrees(t_rp):.4f}) | "
              f"0.5 deg={math.degrees(t_05):.4f} (t2_ex={e5:.4f}, t2_px={p5:.4f}, rel={abs(p5-e5)/e5:.2%})")
    tc_deg = math.degrees(math.asin(2 / 3))
    print(f"  3:2 at theta_c={tc_deg:.2f} deg: parax={1.5*tc_deg:.2f} deg vs exact=90 deg (err={1.5*tc_deg-90:.2f} deg)")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
