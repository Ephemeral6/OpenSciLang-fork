"""Independent exact Fraction verifier for Galileo kinematics kernel bounds (legacy-9e21a34b312b)."""

from fractions import Fraction as F


def s_rat(v0, a, t):
    return F(v0) * t + F(1, 2) * a * t * t


def step_rat(v0, a, dt, k):
    return s_rat(v0, a, (k + 1) * dt) - s_rat(v0, a, k * dt)


def main():
    for v0 in range(5):
        for a in range(5):
            for dt in range(1, 5):
                for k in range(5):
                    sr = step_rat(v0, a, dt, k)
                    s2 = (2 * v0 * (k + 1) * dt + a * ((k + 1) * dt) ** 2) - (2 * v0 * k * dt + a * (k * dt) ** 2)
                    assert 2 * sr == s2
                    if v0 == 0:
                        assert sr == (2 * k + 1) * step_rat(0, a, dt, 0)
                    assert sr + 2 * k * v0 * dt == (2 * k + 1) * step_rat(v0, a, dt, 0)
                    if k > 0 and a > 0:
                        assert (sr == (2 * k + 1) * step_rat(v0, a, dt, 0)) == (v0 == 0)
                    v_k = v0 + a * k * dt
                    v_k1 = v_k + a * dt
                    assert (v_k + v_k1) * dt == s2
                    assert 2 * v_k * dt == s2 - a * dt * dt
                    assert 2 * v_k1 * dt == s2 + a * dt * dt

    assert (s_rat(0, 1, 3) - s_rat(0, 1, 1)) / s_rat(0, 1, 1) == 8
    for dt in range(1, 5):
        for a1 in range(1, 5):
            assert s_rat(0, a1, dt) < s_rat(a1 * dt, 0, dt)
    assert [2 * (k + 1) // 2 for k in range(4)] == [1, 2, 3, 4]
    max_odd = 511 * (255 ** 3)
    assert max_odd == 8473082625 > (1 << 32) - 1
    print("GALILEO_KERNEL_ORACLE_OK", max_odd)


if __name__ == "__main__":
    main()
