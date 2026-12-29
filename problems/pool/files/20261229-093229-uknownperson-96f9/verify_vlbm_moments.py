"""Independent exact-rational verification of VLBM BGK collision moment contract.

Reference: Bukreev, Kummerlaender & Krause, MNRAS 553, 1-13 (2026),
           doi:10.1093/mnras/stag1979.
Target record: legacy-d063c0b564b2.
Uses Python standard library only (fractions, math).
"""

from fractions import Fraction
import math


D2Q5 = (
    [(0, 0), (1, 0), (-1, 0), (0, 1), (0, -1)],
    [Fraction(1, 3)] + [Fraction(1, 6)] * 4,
    Fraction(1, 3),
)
D3Q7 = (
    [(0, 0, 0), (1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)],
    [Fraction(1, 4)] + [Fraction(1, 8)] * 6,
    Fraction(1, 4),
)


def m0(f):
    return sum(f, Fraction(0))


def m1(c, f):
    dim = len(c[0])
    return tuple(sum((fi * ci[a] for fi, ci in zip(f, c)), Fraction(0)) for a in range(dim))


def feq(lat, q_target, phi_target, cs2_override=None):
    c, w, cs2 = lat
    cs2_use = cs2 if cs2_override is None else cs2_override
    return [
        wi * (q_target + sum(ci[a] * phi_target[a] for a in range(len(ci))) / cs2_use)
        for wi, ci in zip(w, c)
    ]


def bgk_collide(lat, f, q_target, phi_target, tau, cs2_override=None):
    if tau == 0:
        raise ZeroDivisionError("tau = 0 is undefined in Eq. (3)")
    eq = feq(lat, q_target, phi_target, cs2_override=cs2_override)
    return [fi - (fi - ei) / tau for fi, ei in zip(f, eq)]


def check_lattice(name, lat):
    c, w, cs2 = lat
    dim = len(c[0])
    s0 = sum(w, Fraction(0))
    s1 = tuple(sum((wi * ci[a] for wi, ci in zip(w, c)), Fraction(0)) for a in range(dim))
    s2 = [
        [sum((wi * ci[a] * ci[b] for wi, ci in zip(w, c)), Fraction(0)) for b in range(dim)]
        for a in range(dim)
    ]
    ok = (
        s0 == 1
        and all(x == 0 for x in s1)
        and all(s2[a][b] == (cs2 if a == b else 0) for a in range(dim) for b in range(dim))
    )
    print(f"[{name}] sum_w={s0}  sum_wc={s1}  cs2={cs2}  isotropy_ok={ok}")
    assert ok


def main():
    print("=== 1. Lattice identities (Table 1, Eq. 5) ===")
    check_lattice("D2Q5", D2Q5)
    check_lattice("D3Q7", D3Q7)
    for name, lat, phi in [
        ("D2Q5", D2Q5, (Fraction(3, 20), Fraction(1, 25))),
        ("D3Q7", D3Q7, (Fraction(3, 20), Fraction(1, 25), Fraction(-1, 50))),
    ]:
        eq = feq(lat, Fraction(1), phi)
        assert m0(eq) == 1 and m1(lat[0], eq) == phi
        print(f"[{name}] m0(feq)={m0(eq)}  m1(feq)={m1(lat[0], eq)} == Phi: True")

    print("\n=== 2. Single-cell BGK collision with Q_k = m0(pre) (Eqs. 3, 5) ===")
    c, w, _ = D2Q5
    f_rho = [Fraction(2, 5), Fraction(3, 20), Fraction(1, 10), Fraction(1, 5), Fraction(3, 20)]
    f_mx = [Fraction(1, 30), Fraction(1, 20), Fraction(1, 60), Fraction(1, 40), Fraction(1, 40)]
    f_my = [Fraction(0), Fraction(1, 50), Fraction(1, 50), Fraction(1, 100), Fraction(-1, 100)]
    rho, mx, my = m0(f_rho), m0(f_mx), m0(f_my)
    phi_rho = (mx, my)
    pre1 = m1(c, f_rho)
    print(f"pre: rho={rho}, (rho u)=({mx}, {my}), m1(f_rho)={pre1}")
    for tau in (Fraction(1, 2), Fraction(1), Fraction(3, 5), Fraction(2)):
        g = bgk_collide(D2Q5, f_rho, rho, phi_rho, tau)
        post1 = m1(c, g)
        factor = 1 - 1 / tau
        pred = tuple(phi_rho[a] + factor * (pre1[a] - phi_rho[a]) for a in range(2))
        assert m0(g) == rho and post1 == pred
        matched = post1 == phi_rho
        assert matched == (tau == 1 or pre1 == phi_rho)
        print(
            f"tau={str(tau):>3s}: m0={m0(g)}  m1={post1}  factor={factor}  "
            f"exact_match_law={post1==pred}  post_eq_phi={matched}"
        )

    print("\n=== 3. Iff test: non-eq moment-matched, fixed point, partial match ===")
    eq_rho = feq(D2Q5, Fraction(1), phi_rho)
    print(f"feq*600 = {[int(x*600) for x in eq_rho]}")
    assert [int(x * 600) for x in eq_rho] == [200, 145, 55, 112, 88]
    # Fixed-point positive control
    g_fp = bgk_collide(D2Q5, eq_rho, Fraction(1), phi_rho, Fraction(3, 5))
    assert g_fp == eq_rho
    print(f"Positive control (equilibrium fixed point): g == feq -> {g_fp == eq_rho}")
    # Non-equilibrium distribution with identical m0 and m1
    f_alt = [Fraction(v, 600) for v in (198, 146, 56, 112, 88)]
    assert f_alt != eq_rho and m0(f_alt) == 1 and m1(c, f_alt) == phi_rho
    g_alt = bgk_collide(D2Q5, f_alt, Fraction(1), phi_rho, Fraction(3, 5))
    assert g_alt != f_alt and m0(g_alt) == 1 and m1(c, g_alt) == phi_rho
    print(
        f"Non-eq matched input at tau=3/5: f!=feq ({f_alt!=eq_rho}), "
        f"dist_changed ({g_alt!=f_alt}), m1_preserved ({m1(c,g_alt)==phi_rho})"
    )
    # Partial match: only x-component matches Phi_x
    phi_part = (pre1[0], my)
    g_part = bgk_collide(D2Q5, f_rho, rho, phi_part, Fraction(3, 5))
    assert m1(c, g_part)[0] == phi_part[0] and m1(c, g_part)[1] != phi_part[1]
    print(f"Partial match (x only) at tau=3/5: m1_x==Phi_x ({m1(c,g_part)[0]==phi_part[0]}), m1_y==Phi_y ({m1(c,g_part)[1]==phi_part[1]})")

    print("\n=== 4. Negative control: wrong c_s^2 breaks equilibrium flux and law ===")
    eq_bad = feq(D2Q5, Fraction(1), phi_rho, cs2_override=Fraction(1, 4))
    g_bad = bgk_collide(D2Q5, f_rho, Fraction(1), phi_rho, Fraction(3, 5), cs2_override=Fraction(1, 4))
    print(f"Wrong cs2=1/4 on D2Q5: m1(feq_bad)={m1(c,eq_bad)} != Phi ({m1(c,eq_bad)!=phi_rho}); m1(post)={m1(c,g_bad)}")

    print("\n=== 5. Powell source (Eqs. 4, 14) and HLBM counterexample (Eq. 15) ===")
    s_pow = -Fraction(1, 10) * Fraction(3, 4)
    g_src = [fi + Fraction(1) * wi * s_pow for fi, wi in zip(f_mx, w)]
    print(f"Powell S={s_pow}: m0 {m0(f_mx)} -> {m0(g_src)} (delta={m0(g_src)-m0(f_mx)}), m1_delta={tuple(a-b for a,b in zip(m1(c,g_src),m1(c,f_mx)))}")
    assert m0(g_src) == Fraction(3, 40)

    d, u_b, tau_h = Fraction(1, 2), Fraction(0), Fraction(3, 5)
    q_hat = rho * (d * (mx / rho) + (1 - d) * u_b)
    g_hlbm = bgk_collide(D2Q5, f_mx, q_hat, (Fraction(0), Fraction(0)), tau_h)
    pred_m0 = (1 - 1 / tau_h) * mx + q_hat / tau_h
    print(f"HLBM Q_hat={q_hat}, tau={tau_h}: m0 {mx} -> {m0(g_hlbm)} (pred={pred_m0}, match={m0(g_hlbm)==pred_m0})")
    assert m0(g_hlbm) == Fraction(1, 40) and m0(g_hlbm) == pred_m0

    print("\n=== 6. Periodic 3x3 D2Q5 streaming ===")
    n_grid = 3
    grid = {(x, y): [Fraction(1 + x + 2 * y + i, 10 * (1 + i)) for i in range(5)] for x in range(n_grid) for y in range(n_grid)}
    after = {k: [Fraction(0)] * 5 for k in grid}
    for (x, y), f in grid.items():
        for i, ci in enumerate(c):
            after[((x + ci[0]) % n_grid, (y + ci[1]) % n_grid)][i] = f[i]
    gm0_pre = sum((m0(f) for f in grid.values()), Fraction(0))
    gm0_post = sum((m0(f) for f in after.values()), Fraction(0))
    gm1_pre = tuple(sum((m1(c, f)[a] for f in grid.values()), Fraction(0)) for a in range(2))
    gm1_post = tuple(sum((m1(c, f)[a] for f in after.values()), Fraction(0)) for a in range(2))
    print(f"cell (1,1) m0: {m0(grid[(1,1)])} -> {m0(after[(1,1)])} (changed={m0(grid[(1,1)])!=m0(after[(1,1)])})")
    print(f"global m0: {gm0_pre} -> {gm0_post} (same={gm0_pre==gm0_post})")
    print(f"global m1: {gm1_pre} -> {gm1_post} (same={gm1_pre==gm1_post})")
    assert gm0_pre == gm0_post and gm1_pre == gm1_post

    print("\n=== 7. tau=0 exclusion, diffusivity sign (Eq. 7), CFL ceilings ===")
    try:
        bgk_collide(D2Q5, f_rho, rho, phi_rho, Fraction(0))
        raise AssertionError("tau=0 should raise")
    except ZeroDivisionError as exc:
        print(f"tau=0 excluded: {exc}")
    for tau in (Fraction(0), Fraction(2, 5), Fraction(1, 2), Fraction(3, 5), Fraction(1), Fraction(2)):
        print(f"tau={str(tau):>3s}: D/(cs2*dt) = tau - 1/2 = {tau - Fraction(1,2)}")
    print(f"D2Q5 CFL ceiling = {math.sqrt(1/3):.6f}; CFL=0.30 ok={Fraction(3,10)**2 <= Fraction(1,3)}; CFL=0.60 ok={Fraction(3,5)**2 <= Fraction(1,3)}")
    print(f"D3Q7 CFL ceiling = {math.sqrt(1/4):.6f}")

    print("\nALL EXACT CHECKS PASSED")


if __name__ == "__main__":
    main()
