"""Independent exact Fraction verifier for Boyle's law kernel bounds (legacy-5a16ffda5e73)."""

from fractions import Fraction as F


def main():
    assert 65535 ** 2 == 4294836225 < (1 << 32)
    assert 81 * 65535 ** 2 == 347881734225 < (1 << 64)
    k0 = 466 * 48
    assert k0 == 22368
    for lbl, p, v, ok in [
        ("A=15", 1490, 15, True),
        ("A=34", 666, 34, True),
        ("A=34 bad", 667, 34, False),
        ("A=12", 1881, 12, True),
    ]:
        dev = F(p * v - k0, k0)
        assert (abs(dev) <= F(1, 80)) == ok
        print(f"{lbl}: dev={dev} ({float(dev) * 100:+.6f}%) pass_1/80={ok}")
    assert F(k0, 42) == F(3728, 7) and k0 // 42 == 532

    val4 = ex4 = wt4 = mm_zvol = mm_relax = 0
    for p1 in range(13):
        for v1 in range(13):
            for p2 in range(13):
                for v2 in range(13):
                    if p1 > 0 and v1 > 0 and p2 > 0 and v2 > 0:
                        val4 += 1
                        k1, k2 = p1 * v1, p2 * v2
                        if k1 == k2:
                            ex4 += 1
                        wt = 79 * k1 <= 80 * k2 <= 81 * k1
                        if wt:
                            wt4 += 1
                        if (79 * k1 <= 80 * k2 <= 82 * k1) != wt:
                            mm_relax += 1
                    elif p1 > 0 and p2 > 0 and (79 * p1 * v1 <= 80 * p2 * v2 <= 81 * p1 * v1):
                        mm_zvol += 1
    mm_inv = sum(1 for p1 in range(1, 17) for v1 in range(1, 17) for v2 in range(1, 17) if (v2 < v1) != (v1 < v2))
    mm_tr = sum(1 for p1 in range(1, 17) for v1 in range(1, 17) for v2 in range(1, 17) if (p1 * v1) % v2 != 0)
    print(f"CUBE12: valid={val4} exact={ex4} within={wt4} mm_zvol={mm_zvol} mm_relax={mm_relax}")
    print(f"CUBE16: mm_inv={mm_inv} mm_trunc={mm_tr}")


if __name__ == "__main__":
    main()
