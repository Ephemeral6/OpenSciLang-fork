"""Independent exact Fraction verification of Coulomb (1785/1789) torsion-balance
inverse-square law, 5% tolerance bounds, chord/cos correction, u32/u64 integer bounds,
and exhaustive [0..10]^4 cube & mutant mismatch counts for pool/legacy-6bdb1ee8edbb.

Pure Python standard library (fractions, itertools, math). Safe under -I -B and -I -B -O.
"""

from fractions import Fraction
import itertools
import math


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


def main():
    # 1. Coulomb 1785 (1789 offprint, pp. 573-574) three trials
    # Degree units: (36, 36) & (144, 18); half-degree integer units: (72, 72), (288, 36), (1151, 17), (1152, 17), (1152, 18)
    check(36 * 36**2 == 144 * 18**2 == 46_656, "deg trials 1-2 = 46,656")
    check(72 * 72**2 == 288 * 36**2 == 373_248, "half-deg trials 1-2 = 373,248")
    check(1152 * 18**2 == 373_248, "ideal 9 deg / 576 deg = 373,248")

    # Trial 3 raw (575.5 deg at 8.5 deg = half-deg (1151, 17)) & rounded (576 deg at 8.5 deg = (1152, 17))
    p_raw = 1151 * 17**2
    p_rnd = 1152 * 17**2
    check(p_raw == 332_639 and p_rnd == 332_928, "trial 3 products")
    check(Fraction(p_raw, 8) == Fraction(41579875, 1000), "deg product 41,579.875")
    t3_pred_deg = Fraction(72 * 72**2, 2 * 17**2)
    check(t3_pred_deg == Fraction(186_624, 289), "pred 186,624/289 deg")
    def_raw = 1.0 - p_raw / 373_248
    def_rnd = 1.0 - p_rnd / 373_248
    check(abs(def_raw - 0.1088) < 1e-4 and abs(def_rnd - 0.1080) < 1e-4, "deficits 10.88%, 10.80%")

    # 5% tolerance cleared-denominator check: 19*P1 <= 20*P2 <= 21*P1
    check(not (19 * 373_248 <= 20 * p_raw), "raw trial 3 rejected at 5%")
    check(not (19 * 373_248 <= 20 * p_rnd), "rounded trial 3 rejected at 5%")

    # Chord / cos lever-arm correction on trials 1-2: cos(18 deg) / cos^3(9 deg)
    chord_ratio = math.cos(math.radians(18)) / (math.cos(math.radians(9)) ** 3)
    chord_dev = 1.0 - chord_ratio
    check(abs(chord_ratio - 0.9871) < 1e-4 and abs(chord_dev - 0.0129) < 1e-4, "chord correction ~1.29%")
    print(
        f"[TRIALS] T1-2 deg=46656, halfdeg=373248, ideal(1152,18)=373248; "
        f"T3_raw=332639 (ratio={p_raw/373248:.4f}, deficit={def_raw*100:.2f}%, pred={float(t3_pred_deg):.4f} deg); "
        f"T3_576=332928 (deficit={def_rnd*100:.2f}%); chord_ratio={chord_ratio:.4f} (dev={chord_dev*100:.2f}%)"
    )

    # 2. Integer bounds u32 / u64
    u32_box = 4000 * 1000**2
    u32_ovf = 5000 * 1000**2
    u64_scaled = 21 * 65535**3
    check(u32_box == 4_000_000_000 < 2**32, "u32 box fits")
    check(u32_ovf == 5_000_000_000 > 2**32 - 1, "u32 overflow witness")
    check(u64_scaled == 5_910_703_932_112_875 < 2**64 - 1, "u64 scaled max fits")
    print(f"[BOUNDS] u32_box={u32_box}, u32_ovf={u32_ovf}, u64_scaled={u64_scaled}")

    # 3. Exhaustive [0..10]^4 cube & mutant mismatch counts
    total = valid = exact_c = tol_c = closer_c = 0
    m_zero = m_lin = m_tol = m_inv = 0
    for t1, d1, t2, d2 in itertools.product(range(11), repeat=4):
        total += 1
        v = t1 > 0 and d1 > 0 and t2 > 0 and d2 > 0
        if v:
            valid += 1
        p1, p2 = t1 * d1 * d1, t2 * d2 * d2
        ex = v and (p1 == p2)
        tl = v and (19 * p1 <= 20 * p2 <= 21 * p1)
        cl = ex and (d2 < d1)
        if ex:
            exact_c += 1
        if tl:
            tol_c += 1
        if cl:
            closer_c += 1
        # Mutants
        if (t1 > 0 and t2 > 0 and (p1 == p2)) != ex:
            m_zero += 1
        if v and ((t1 * d1 == t2 * d2) != (p1 == p2)):
            m_lin += 1
        if (v and (19 * p1 <= 20 * p2 <= 22 * p1)) != tl:
            m_tol += 1
        if (ex and (d1 < d2)) != cl:
            m_inv += 1

    check(total == 14641 and valid == 10000 and exact_c == 132 and tol_c == 258 and closer_c == 16, "cube counts")
    check((m_zero, m_lin, m_tol, m_inv) == (100, 210, 44, 32), f"mutants: {(m_zero, m_lin, m_tol, m_inv)}")
    print(
        f"[CUBE] total={total}, valid={valid}, exact={exact_c}, tol_5pct={tol_c}, closer_higher={closer_c}; "
        f"mutants: zero={m_zero}, linear={m_lin}, relax_tol={m_tol}, invert_mono={m_inv}"
    )

    # 4. Mutant witnesses
    check(36 * 0**2 == 144 * 0**2, "allow_zero witness")
    check(36 * 36 == 1296 and 144 * 18 == 2592 and 1296 != 2592, "linear witness")
    check(19 * 20 <= 20 * 22 <= 22 * 20 and not (20 * 22 <= 21 * 20), "relax_tol witness (20,1,22,1)")
    print("[WITNESS] all mutant witnesses verified")
    print("ALL INDEPENDENT CHECKS PASSED")


if __name__ == "__main__":
    main()
