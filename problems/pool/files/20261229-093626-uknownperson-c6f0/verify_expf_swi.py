"""Independent exact-rational and float verification of ExpF & SWI contract.

Reference: Tian et al., HESS 24, 4659-4674 (2020), doi:10.5194/hess-24-4659-2020.
Target record: legacy-1fc986f87dd5.
Uses Python standard library only (fractions, math, random).
"""

from fractions import Fraction
import math
import random


def swi(seq, clip_bounds=None):
    if len(seq) < 2:
        raise ValueError("sequence length < 2")
    if clip_bounds is not None:
        lo_c, hi_c = clip_bounds
        seq = [min(max(x, lo_c), hi_c) for x in seq]
    lo, hi = min(seq), max(seq)
    if hi == lo:
        raise ValueError("theta_max == theta_min")
    return [(x - lo) / (hi - lo) for x in seq]


def expf_generic(ms, times, q_fn):
    if not ms or len(ms) != len(times):
        raise ValueError("empty or mismatched lengths")
    out = [ms[0]]
    k = Fraction(1) if isinstance(ms[0], Fraction) else 1.0
    ks = [k]
    for n in range(1, len(ms)):
        dt = times[n] - times[n - 1]
        if dt <= 0:
            raise ValueError("non-increasing time")
        q = q_fn(dt)
        if not (0 < q < 1):
            raise ValueError("decay factor outside (0,1)")
        k = k / (k + q)
        out.append(out[-1] + k * (ms[n] - out[-1]))
        ks.append(k)
    return out, ks


def main():
    print("=== 1. Eq. (1) profile weighting (0-70 cm) ===")
    weights = (10, 10, 10, 20, 20)
    assert sum(weights) == 70
    layers = [Fraction(v, 100) for v in (30, 28, 26, 22, 20)]
    sm0_70 = sum(w * x for w, x in zip(weights, layers)) / 70
    print(f"weights sum = {sum(weights)}; SM0-70 = {sm0_70} = {float(sm0_70):.6f} cm3 cm-3")
    assert sm0_70 == Fraction(6, 25)
    assert sum(w * Fraction(1, 4) for w in weights) / 70 == Fraction(1, 4)

    print("\n=== 2. Eqs. (2)-(3) L4 profile weighting ===")
    sm0_5, sm0_100 = Fraction(1, 5), Fraction(3, 10)
    sm5_100 = (100 * sm0_100 - 5 * sm0_5) / 95
    l4_70 = (5 * sm0_5 + 65 * sm5_100) / 70
    print(f"sm0-5=0.20, sm0-100=0.30 -> sm5-100={sm5_100}, sm0-70={l4_70} = {float(l4_70):.9f}")
    assert l4_70 == Fraction(198, 665)
    bad_sm5_100 = (100 * Fraction(0) - 5 * Fraction(1)) / 95
    print(f"Negative control (sm0-5=1, sm0-100=0): sm5-100={bad_sm5_100} < 0 (rejected)")
    assert bad_sm5_100 < 0

    print("\n=== 3. Eq. (4) SWI positive affine invariance (exact rational) ===")
    theta = [Fraction(v, 100) for v in (25, 31, 22, 28, 35, 27, 24)]
    s0 = swi(theta)
    s_bias = swi([x - Fraction(21, 1000) for x in theta])
    s_aff = swi([Fraction(4, 5) * x + Fraction(3, 100) for x in theta])
    print("SWI:", [str(v) for v in s0])
    print(f"theta - 0.021 identical: {s0 == s_bias}")
    print(f"0.8*theta + 0.03 identical: {s0 == s_aff}")
    assert s0 == s_bias == s_aff

    # 100 random exact-rational trials (unclipped, positive affine)
    rng = random.Random(20261229)
    ok_100 = True
    for _ in range(100):
        n_pts = rng.randint(5, 20)
        seq = [Fraction(rng.randint(50, 450), 1000) for _ in range(n_pts)]
        if max(seq) == min(seq):
            continue
        a = Fraction(rng.randint(1, 200), 100)
        b = Fraction(rng.randint(-50, 50), 100)
        if swi([a * x + b for x in seq]) != swi(seq):
            ok_100 = False
    print(f"100 random exact-rational positive affine trials identical: {ok_100}")
    assert ok_100

    # Negative controls
    s_neg = swi([1 - x for x in theta])
    print(f"Negative control (a=-1, 1-theta): equal={s_neg == s0}, equals 1-SWI={s_neg == [1 - v for v in s0]}")
    assert s_neg != s0 and s_neg == [1 - v for v in s0]

    seq_50 = [Fraction(rng.randint(100, 400), 1000) for _ in range(50)]
    sm_50 = [Fraction(9, 10) * x + Fraction(1, 50) for x in seq_50]
    assert swi(sm_50) == swi(seq_50)
    sm_out = sm_50[:]
    sm_out[3] = Fraction(1, 2)
    print(f"Negative control (single outlier): equal={swi(sm_out) == swi(seq_50)}")
    assert swi(sm_out) != swi(seq_50)

    s_clip = swi([x + Fraction(7, 10) for x in theta], clip_bounds=(Fraction(0), Fraction(1)))
    print(f"Negative control (shift +0.7 clipped to [0,1]): equal={s_clip == s0}")
    assert s_clip != s0

    # ExpF composed with SWI under positive affine map
    q_half = Fraction(1, 2)
    times = list(range(len(theta)))
    o0, _ = expf_generic(s0, times, lambda dt: q_half ** dt)
    o_aff, _ = expf_generic(s_aff, times, lambda dt: q_half ** dt)
    assert o0 == o_aff
    print(f"SWI + ExpF positive affine invariant: {o0 == o_aff}")

    print("\n=== 4. Eqs. (5)-(6) ExpF closed-form gain & EWM equivalence ===")
    out_u, ks_u = expf_generic(s0, times, lambda dt: q_half ** dt)
    closed_u = [(1 - q_half) / (1 - q_half ** (n + 1)) for n in range(len(s0))]
    ewm_ok = all(
        out_u[n]
        == sum(q_half ** (n - j) * s0[j] for j in range(n + 1))
        / sum(q_half ** (n - j) for j in range(n + 1))
        for n in range(len(s0))
    )
    print("uniform K_n:", [str(k) for k in ks_u])
    print(f"K == (1-q)/(1-q^(n+1)): {ks_u == closed_u}; SWI_m == EWM: {ewm_ok}")
    assert ks_u == closed_u and ewm_ok

    # Irregular spacing
    t_irr = [0, 1, 2, 5, 6, 7, 8]
    out_i, ks_i = expf_generic(s0, t_irr, lambda dt: q_half ** dt)
    ewm_i_ok = all(
        out_i[n]
        == sum(q_half ** (t_irr[n] - t_irr[j]) * s0[j] for j in range(n + 1))
        / sum(q_half ** (t_irr[n] - t_irr[j]) for j in range(n + 1))
        for n in range(len(s0))
    )
    print("irregular K_n:", [str(k) for k in ks_i])
    print(f"irregular SWI_m == EWM(q^(t_n-t_j)): {ewm_i_ok}")
    assert ewm_i_ok

    # Raw ExpF equivariance & fixed point
    oc, _ = expf_generic([Fraction(2, 5)] * 6, list(range(6)), lambda dt: q_half ** dt)
    assert set(oc) == {Fraction(2, 5)}
    oa, _ = expf_generic(theta, times, lambda dt: q_half ** dt)
    ob, _ = expf_generic([Fraction(4, 5) * x + Fraction(3, 100) for x in theta], times, lambda dt: q_half ** dt)
    eqv_ok = all(b == Fraction(4, 5) * a + Fraction(3, 100) for a, b in zip(oa, ob))
    print(f"constant fixed point ok: True; raw ExpF affine equivariance: {eqv_ok}")
    assert eqv_ok

    print("\n=== 5. Float check: T = 3.5 d, dt = 1 d ===")
    sf = [float(v) for v in s0]
    qf = math.exp(-1.0 / 3.5)
    of, kf = expf_generic(sf, times, lambda dt: math.exp(-dt / 3.5))
    print(f"q = {qf:.15f}, K_inf = {1 - qf:.15f}")
    print("K_n:", [round(k, 6) for k in kf])
    print("SWI_m:", [round(v, 6) for v in of])
    for t_val in (1.5, 3.5, 12.5, 20.0):
        o_t, _ = expf_generic(sf, times, lambda dt, tv=t_val: math.exp(-dt / tv))
        tv_sum = sum(abs(o_t[i] - o_t[i - 1]) for i in range(1, len(o_t)))
        print(f"T={t_val:4.1f} d: total variation = {tv_sum:.6f}")

    print("\n=== 6. Domain rejection checks ===")
    for label, fn in [
        ("constant_swi", lambda: swi([Fraction(1, 4)] * 4)),
        ("dt=0", lambda: expf_generic([Fraction(0), Fraction(1)], [0, 0], lambda dt: q_half ** dt)),
        ("dt<0", lambda: expf_generic([Fraction(0), Fraction(1)], [1, 0], lambda dt: q_half ** dt)),
        ("empty", lambda: expf_generic([], [], lambda dt: q_half ** dt)),
    ]:
        try:
            fn()
            raise AssertionError(label)
        except ValueError as exc:
            print(f"{label} rejected: {exc}")

    print("\nALL CHECKS PASSED")


if __name__ == "__main__":
    main()
