"""Independent exact Fraction verifier for Kepler third-law kernel bounds (legacy-2fa7afddf5d1)."""

from fractions import Fraction as F


def main():
    assert 27 ** 2 * 4 ** 3 == 8 ** 2 * 9 ** 3 == 46656
    cross_max = 3300 ** 2 * 1900 ** 3
    scaled_max = 201 * cross_max
    assert cross_max == 74694510000000000 < (1 << 57)
    assert scaled_max == 15013596510000000000 < (1 << 64) - 1
    assert 201 * 3700 ** 2 * 1900 ** 3 == 18873841710000000000 > (1 << 64) - 1

    c1 = 60190 ** 2 * 19189 ** 3
    c2 = 30687 ** 2 * 30070 ** 3
    assert c1 == 25597981167156455710900 and c1 % (1 << 64) == 12347136921307619508
    assert c2 == 25604078554299674367000 and c2 % (1 << 64) == 18444524064526275608
    print("ITEM_XI_AND_U64_BOUNDS_OK", c1.bit_length(), c2.bit_length())

    systems = {
        "inner": [(352, 387), (899, 723), (1461, 1000), (2748, 1524)],
        "outer": [(237, 260), (589, 477), (1680, 959), (3296, 1503)],
        "galilean": [(177, 422), (355, 671), (715, 1070), (1669, 1883)],
    }
    for name, bodies in systems.items():
        passed = 0
        max_dev = 0.0
        for i in range(len(bodies)):
            for j in range(i + 1, len(bodies)):
                t1, a1 = bodies[i]
                t2, a2 = bodies[j]
                k1, k2 = F(t1 ** 2, a1 ** 3), F(t2 ** 2, a2 ** 3)
                d12, d21 = abs(k2 - k1) / k1, abs(k1 - k2) / k2
                max_dev = max(max_dev, float(d12), float(d21))
                if d12 <= F(1, 200) and d21 <= F(1, 200):
                    passed += 1
        print(f"SYSTEM {name}: {passed}/6 pass, max_dev={max_dev * 100:.4f}%")

    k_emb, k_moon = F(1461 ** 2, 1000 ** 3), F(109 ** 2, 3 ** 3)
    print(f"CROSS_BODY K_moon/K_emb={float(k_moon / k_emb):.3e}")

    valid = exact = within = mm_pos = mm_relax = 0
    for t1 in range(11):
        for a1 in range(11):
            for t2 in range(11):
                for a2 in range(11):
                    if t1 > 0 and a1 > 0 and t2 > 0 and a2 > 0:
                        valid += 1
                        lhs, rhs = t1 ** 2 * a2 ** 3, t2 ** 2 * a1 ** 3
                        if lhs == rhs:
                            exact += 1
                        wt = 199 * lhs <= 200 * rhs <= 201 * lhs
                        if wt:
                            within += 1
                        if (199 * lhs <= 200 * rhs <= 202 * lhs) != wt:
                            mm_relax += 1
                    elif t1 ** 2 * a2 ** 3 == t2 ** 2 * a1 ** 3:
                        mm_pos += 1
    mm_swap = sum(
        1
        for t1 in range(1, 11)
        for a1 in range(1, 11)
        for t2 in range(1, 11)
        for a2 in range(1, 11)
        if (t1 ** 2 * a2 ** 3 == t2 ** 2 * a1 ** 3) != (t1 ** 3 * a2 ** 2 == t2 ** 3 * a1 ** 2)
    )
    print(f"CUBE: valid={valid} exact={exact} within={within} mm_pos={mm_pos} mm_swap={mm_swap} mm_relax={mm_relax}")
    print(f"WITNESS relax (2000,1,2007,1)={2007 ** 2}/{2000 ** 2}={2007 ** 2 / 2000 ** 2:.8f}")


if __name__ == "__main__":
    main()
