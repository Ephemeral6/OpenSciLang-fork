import math
import time
from fractions import Fraction as F
import sympy as sp

C_SI = 299792458


def einstein_vec(v_x, w_x, w_y):
    # Independent Lorentz 4-velocity boost check (c=1):
    # In frame k: dt_k = 1, dx_k = w_x, dy_k = w_y
    gam = 1 / sp.sqrt(1 - v_x**2)
    dt = gam * (1 + v_x * w_x)
    dx = gam * (w_x + v_x)
    dy = w_y
    return sp.simplify(dx / dt), sp.simplify(dy / dt)


def main():
    t0 = time.perf_counter()
    print("=== General SymPy Lorentz derivation of §5 general formula ===")
    v_s, w_s, a_s = sp.symbols("v w alpha", real=True)
    ux_s, uy_s = einstein_vec(v_s, w_s * sp.cos(a_s), w_s * sp.sin(a_s))
    u2_vec = sp.simplify(ux_s**2 + uy_s**2)
    u2_gen = (v_s**2 + w_s**2 + 2 * v_s * w_s * sp.cos(a_s) - v_s**2 * w_s**2 * sp.sin(a_s) ** 2) / (1 + v_s * w_s * sp.cos(a_s)) ** 2
    assert sp.simplify(u2_vec - u2_gen) == 0
    print(f"  4-velocity boost U^2 - §5 general formula = 0")

    print("\n=== N1: Perpendicular (3/5,0) & (0,4/5) ===")
    v, wx, wy = F(3, 5), F(0), F(4, 5)
    ux = (wx + v) / (1 + v * wx)
    uy2 = (1 - v * v) * wy * wy / (1 + v * wx) ** 2
    u2 = ux * ux + uy2
    g2 = (v + wx) ** 2 + wy**2
    assert (ux, uy2, u2, g2, g2 - u2) == (F(3, 5), F(256, 625), F(481, 625), 1, F(144, 625))
    print(f"  Galilean |U|^2={g2}; Einstein U_x={ux}, U_y^2={uy2}, |U|^2={u2}; diff={g2-u2}")

    print("\n=== N2: Non-commutativity ===")
    a, b = F(3, 5), F(4, 5)
    ga_inv, gb_inv = F(4, 5), F(3, 5)
    assert ga_inv**2 == 1 - a**2 and gb_inv**2 == 1 - b**2
    u1 = (a, b * ga_inv)
    u2 = (a * gb_inv, b)
    assert u1 == (F(3, 5), F(16, 25)) and u2 == (F(9, 25), F(4, 5))
    assert u1[0] ** 2 + u1[1] ** 2 == u2[0] ** 2 + u2[1] ** 2 == F(481, 625)
    print(f"  (3/5 x) then (4/5 y) = {u1}; (4/5 y) then (3/5 x) = {u2}; both |U|^2 = 481/625")

    print("\n=== N3: de.wikisource sin(alpha) denominator typo (alpha=90 deg) ===")
    num = v**2 + wy**2 - (v * wy) ** 2
    d_bad = num / (1 + v * wy) ** 2
    assert d_bad == F(13, 37)
    print(f"  scan (cos) U^2 = {num} | de.wikisource (sin) U^2 = {d_bad}")

    print("\n=== N4: 1920 print alpha=arctan(w/w_xi) ===")
    wx4, wy4 = F(3, 10), F(2, 5)
    wn2 = wx4**2 + wy4**2
    cos_ok = wx4 / F(1, 2)
    den4 = 1 + v * wx4
    ux4, uy4_2 = (wx4 + v) / den4, (1 - v**2) * wy4**2 / den4**2
    u4_ok = ux4**2 + uy4_2
    assert u4_ok == F(2281, 3481)
    cos_bad = 3.0 / math.sqrt(34.0)
    sin2_bad = 1.0 - cos_bad**2
    u4_bad = (0.36 + 0.25 + 2 * 0.6 * 0.5 * cos_bad - 0.36 * 0.25 * sin2_bad) / (1 + 0.6 * 0.5 * cos_bad) ** 2
    print(f"  correct U^2 = {u4_ok} ({float(u4_ok):.12f}) | 1920 misprint U^2 = {u4_bad:.12f} (rel={abs(u4_bad-float(u4_ok))/float(u4_ok)*100:.2f}%)")

    print("\n=== N5: 1920 print chi*lam/c^2 vs 1905 chi*lam/V ===")
    c = F(C_SI)
    chi = lam = c - F(3, 5) * c
    u_1905 = c * (2 * c - chi - lam) / (2 * c - chi - lam + chi * lam / c)
    u_1920 = c * (2 * c - chi - lam) / (2 * c - chi - lam + chi * lam / c**2)
    assert u_1905 / c == F(15, 17) and u_1920 / c == F(2248443435, 2248443436)
    print(f"  1905 U/c = {u_1905/c} | 1920 U/c = {u_1920/c} ({float(u_1920/c):.12f}) | c=1 identical: True")

    print("\n=== N6: Collinear G - E = abE & cancellation boundary ===")
    for p1, p2 in [(F(3, 5), F(3, 5)), (F(1, 10), F(1, 10)), (F(30000, C_SI), F(30000, C_SI)),
                   (F(4, 5), F(-1, 2)), (F(1, 2), F(-1, 2)), (F(0), F(0))]:
        G = p1 + p2
        E = G / (1 + p1 * p2)
        assert G - E == p1 * p2 * E
        rel = (G - E) / E if E != 0 else None
        if E != 0:
            assert rel == p1 * p2
        print(f"  a={p1} b={p2}: G={G} E={E} rel={rel} ({float(rel):.6e})" if rel is not None else f"  a={p1} b={p2}: G={G} E={E} rel=None (den={1+p1*p2})")

    print("\n=== N7: Out-of-domain denominators ===")
    for p1, p2 in [(F(2), F(-1, 2)), (F(1), F(-1)), (F(1), F(1, 2))]:
        den = 1 + p1 * p2
        if den == 0:
            print(f"  a={p1} b={p2}: den=0 (singular), Galilean={p1+p2}")
        else:
            print(f"  a={p1} b={p2}: den={den}, E={(p1+p2)/den}")

    print("\n=== N8: Unit mismatch km/s vs m/s (v=w=0.6c) ===")
    vk = F(3, 5) * c / 1000
    u_bad = (vk + vk) / (1 + vk * vk / c**2)
    print(f"  bad output = {float(u_bad):.2f} km/s ({float(u_bad*1000/c):.12f} c) vs correct 15/17 = {float(F(15,17)):.12f} c")

    print("\n=== N9: Acceleration in k (tau in [0,1] w=0, [1,2] w=4/5, v=3/5) ===")
    gam = F(5, 4)
    dxi, dtau = F(4, 5), F(2)
    dx = gam * (dxi + v * dtau)
    dt = gam * (dtau + v * dxi)
    u_ev = dx / dt
    u1, u2 = v, (v + F(4, 5)) / (1 + v * F(4, 5))
    t1, t2 = gam * (1 + v * 0), gam * (1 + v * F(4, 5))
    u_k = (u1 + u2) / 2
    u_K = (u1 * t1 + u2 * t2) / (t1 + t2)
    assert u_ev == u_K == F(25, 31) and u_k == F(143, 185)
    print(f"  event dx/dt = {u_ev} | K-time mean = {u_K} | k-time mean = {u_k} | Galilean = {v + dxi/dtau}")

    print("\n=== N10: Rotating frame (omega=1 rad/s, r=(2,0) m) ===")
    om = sp.Matrix([0, 0, 1])
    rr = sp.Matrix([2, 0, 0])
    v_in = om.cross(rr)
    assert tuple(v_in) == (0, 2, 0)
    print(f"  naive sum = (0, 0, 0) vs inertial omega x r = {tuple(v_in)}")

    print(f"\nElapsed: {time.perf_counter() - t0:.2f} s")


if __name__ == "__main__":
    main()
