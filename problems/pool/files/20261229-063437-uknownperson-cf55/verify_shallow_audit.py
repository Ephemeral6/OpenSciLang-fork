"""Independent pure-stdlib Fraction verification for legacy-017d7c5b42e0.

Independently implements the textbook 1D first-order Rusanov shallow-water
scheme (global wave-speed bound a = max_i(|u_i| + sqrt(g*h_i)), zero-gradient
boundaries, optional naive centered bed-slope source) and checks:
  - T1: flat lake at rest
  - T2: wet-dry dam break at lam*a in {1/2, 1, 2}
  - T3: bumped bed lake at rest with naive centered source
  - T4: isolated wet cell at lam*a in {1/2, 2}
  - Maintainer counterexample: naive bed-slope source creates (h=0, q=-1) at lam*a=1
  - Dry-cell precondition counterexample: result = -1/2 when h=0, q_im1=-1
  - Algebraic positivity identity, coefficient sum, rational wave-speed check
    (a*h - |q|)^2 >= g*h^3, and 20,000 seeded random rational cases (fresh seed).
Does not execute any upstream/author scripts.
"""

from fractions import Fraction
from math import isqrt
import random


def exact_sqrt(q: Fraction) -> Fraction:
    if q < 0:
        raise ValueError("negative argument to sqrt")
    rn, rd = isqrt(q.numerator), isqrt(q.denominator)
    if rn * rn != q.numerator or rd * rd != q.denominator:
        raise ValueError(f"irrational sqrt({q})")
    return Fraction(rn, rd)


def phys_flux(h: Fraction, q: Fraction, g: Fraction) -> tuple[Fraction, Fraction]:
    if h == 0:
        return (Fraction(0), Fraction(0))
    return (q, (q * q) / h + g * h * h / 2)


def wave_speed(h: Fraction, q: Fraction, g: Fraction) -> Fraction:
    if h == 0:
        return Fraction(0)
    return abs(q / h) + exact_sqrt(g * h)


def rusanov_step(
    h: list[Fraction],
    q: list[Fraction],
    z: list[Fraction],
    g: Fraction,
    dx: Fraction,
    dt: Fraction,
    naive_source: bool = False,
) -> tuple[list[Fraction], list[Fraction], Fraction]:
    n = len(h)
    a = max(wave_speed(h[i], q[i], g) for i in range(n))
    hp = [h[0]] + list(h) + [h[-1]]
    qp = [q[0]] + list(q) + [q[-1]]
    zp = [z[0]] + list(z) + [z[-1]]
    fl = []
    for i in range(n + 1):
        fL = phys_flux(hp[i], qp[i], g)
        fR = phys_flux(hp[i + 1], qp[i + 1], g)
        fh = (fL[0] + fR[0]) / 2 - (a / 2) * (hp[i + 1] - hp[i])
        fq = (fL[1] + fR[1]) / 2 - (a / 2) * (qp[i + 1] - qp[i])
        fl.append((fh, fq))
    lam = dt / dx
    hn, qn = [], []
    for i in range(n):
        hn.append(h[i] - lam * (fl[i + 1][0] - fl[i][0]))
        s = -g * h[i] * (zp[i + 2] - zp[i]) / (2 * dx) if naive_source else Fraction(0)
        qn.append(q[i] - lam * (fl[i + 1][1] - fl[i][1]) + dt * s)
    return hn, qn, a


def depth_upd(
    hm: Fraction,
    hi: Fraction,
    hp: Fraction,
    qm: Fraction,
    qp: Fraction,
    lam: Fraction,
    a: Fraction,
) -> Fraction:
    return hi - (lam / 2) * (qp - qm) + (lam * a / 2) * (hp - 2 * hi + hm)


def main() -> None:
    g = Fraction(4)
    dx = Fraction(1)
    z0 = [Fraction(0)] * 5

    print("== 1. T1: Flat lake at rest ==")
    h0, q0 = [Fraction(1)] * 5, [Fraction(0)] * 5
    h1, q1, a = rusanov_step(h0, q0, z0, g, dx, Fraction(1, 4))
    assert h1 == h0 and q1 == q0 and a == 2
    print(f"  a={a}, lam*a={Fraction(1,4)*a}, unchanged={h1==h0 and q1==q0}")

    print("\n== 2. T2: Wet-dry interface h=[1,1,0,0,0], q=0 ==")
    hw, qw = [Fraction(1), Fraction(1), Fraction(0), Fraction(0), Fraction(0)], [Fraction(0)] * 5
    for dt in (Fraction(1, 4), Fraction(1, 2), Fraction(1)):
        h1, q1, a = rusanov_step(hw, qw, z0, g, dx, dt)
        dry_nz = [i for i in range(5) if h1[i] == 0 and q1[i] != 0]
        print(
            f"  dt={dt}, a={a}, lam*a={dt*a}: h={[str(x) for x in h1]}, "
            f"q={[str(x) for x in q1]}, dry_with_nz_q={dry_nz}"
        )
        if dt == Fraction(1):
            assert dry_nz == [1] and q1[1] == 1

    print("\n== 3. T3: Bump lake at rest, naive centered source ==")
    zb = [Fraction(0), Fraction(7, 16), Fraction(3, 4), Fraction(7, 16), Fraction(0)]
    hb = [Fraction(1) - zz for zz in zb]
    qb = [Fraction(0)] * 5
    h1, q1, a = rusanov_step(hb, qb, zb, g, dx, Fraction(1, 8), naive_source=True)
    eta = [h1[i] + zb[i] for i in range(5)]
    print(f"  a={a}, lam*a={Fraction(1,8)*a}")
    print(f"  h={[str(x) for x in h1]}")
    print(f"  q={[str(x) for x in q1]}")
    print(f"  eta={[str(x) for x in eta]}, still_at_rest={all(x==0 for x in q1) and all(e==1 for e in eta)}")
    assert h1 == [Fraction(121, 128), Fraction(37, 64), Fraction(21, 64), Fraction(37, 64), Fraction(121, 128)]
    assert q1 == [Fraction(-49, 2048), Fraction(3, 256), Fraction(0), Fraction(-3, 256), Fraction(49, 2048)]
    assert eta == [Fraction(121, 128), Fraction(65, 64), Fraction(69, 64), Fraction(65, 64), Fraction(121, 128)]

    print("\n== 4. T4: Isolated wet cell h=[0,0,1,0,0], q=0 ==")
    hi, qi = [Fraction(0), Fraction(0), Fraction(1), Fraction(0), Fraction(0)], [Fraction(0)] * 5
    for dt in (Fraction(1, 4), Fraction(1)):
        h1, q1, a = rusanov_step(hi, qi, z0, g, dx, dt)
        print(f"  dt={dt}, a={a}, lam*a={dt*a}: h={[str(x) for x in h1]}, q={[str(x) for x in q1]}, min_h={min(h1)}")
        if dt == Fraction(1):
            assert min(h1) == -1 and h1[2] == -1

    print("\n== 5. Naive-source dry-cell closure counterexample at lam*a = 1 ==")
    hc = [Fraction(0), Fraction(1), Fraction(0)]
    qc = [Fraction(0), Fraction(0), Fraction(0)]
    zc = [Fraction(0), Fraction(0), Fraction(1)]
    h1, q1, a = rusanov_step(hc, qc, zc, g, dx, Fraction(1, 2), naive_source=True)
    print(f"  h0=[0,1,0], q0=[0,0,0], z=[0,0,1], g=4, dx=1, dt=1/2 -> a={a}, lam*a={Fraction(1,2)*a}")
    print(f"  h1={[str(x) for x in h1]}, q1={[str(x) for x in q1]}")
    assert h1[1] == 0 and q1[1] == -1

    print("\n== 6. Missing dry-cell precondition counterexample & random checks ==")
    ce = depth_upd(Fraction(0), Fraction(0), Fraction(0), Fraction(-1), Fraction(0), Fraction(1), Fraction(1))
    print(f"  h=(0,0,0), q_im1=-1, q_ip1=0, lam=1, a=1 -> result={ce} (< 0)")
    assert ce == Fraction(-1, 2)

    # Check rational wave-speed equivalence: (a*h - |q|)^2 >= g*h^3 for a*h >= |q| and h > 0
    for h_t, q_t, a_t in [(Fraction(1), Fraction(0), Fraction(2)), (Fraction(1), Fraction(1), Fraction(3))]:
        assert a_t * h_t >= abs(q_t) and (a_t * h_t - abs(q_t)) ** 2 >= g * (h_t**3)
    assert not ((Fraction(1) * Fraction(1) - Fraction(0)) ** 2 >= g * Fraction(1) ** 3)
    print("  Rational wave-speed check (a*h - |q|)^2 >= g*h^3 passed positive & negative controls")

    rng = random.Random(20261229)

    def rq(lo: int, hi: int, den: int = 12) -> Fraction:
        return Fraction(rng.randint(lo * den, hi * den), den)

    n_cases = 20000
    neg_violations = 0
    id_mismatches = 0
    sum_mismatches = 0
    for _ in range(n_cases):
        hm, hi_, hp = rq(0, 5), rq(0, 5), rq(0, 5)
        qm = Fraction(0) if hm == 0 else rq(-5, 5)
        qp = Fraction(0) if hp == 0 else rq(-5, 5)
        um = Fraction(0) if hm == 0 else qm / hm
        up = Fraction(0) if hp == 0 else qp / hp
        a_val = max(abs(um), abs(up)) + rq(0, 3)
        if a_val == 0:
            a_val = Fraction(1)
        lam = rq(1, 12) / a_val
        if lam * a_val > 1:
            lam = Fraction(1) / a_val
        res = depth_upd(hm, hi_, hp, qm, qp, lam, a_val)
        rhs = hi_ * (1 - lam * a_val) + (lam / 2) * ((a_val + um) * hm + (a_val - up) * hp)
        coeff_sum = (1 - lam * a_val) + (lam / 2) * (a_val + um) + (lam / 2) * (a_val - up)
        if res != rhs:
            id_mismatches += 1
        if coeff_sum != 1 + lam * (um - up) / 2:
            sum_mismatches += 1
        if res < 0:
            neg_violations += 1
    assert neg_violations == 0 and id_mismatches == 0 and sum_mismatches == 0
    print(
        f"  Random rational cases (seed=20261229): n={n_cases}, "
        f"neg_violations={neg_violations}, id_mismatches={id_mismatches}, sum_mismatches={sum_mismatches}"
    )
    print("  ALL INDEPENDENT CHECKS PASSED")


if __name__ == "__main__":
    main()
