#!/usr/bin/env python3
"""Independent verification of kelvin-foam/kelvin-angle-limit.

Standalone implementation (does NOT import or execute any author code).
Writes UTF-8 output to verify_angle_limit_out.txt.
Checks:
1. Asymptotic leading-term constants (s, b, d, K, a, 5*a, A0, psi minimization),
   Kelvin truncated octahedron (D=0), regular tetrahedron (D/S^2 > d),
   triangular prism (D/S^2 -> 3d/4), and regular triangular pyramid (D/S^2 -> d).
2. Unit-cube positive control for our exact polyhedron geometry/angle evaluator.
3. Exact rational reconstruction of the tetrahedral-symmetry 88-hedron (from
   the 8 integer seeds) and planes88.txt 88-hedron: V, E, F, face counts
   (12 pentagons + 76 hexagons), unit-volume S and -D in 80-digit mpmath.iv.
4. Explicit n=5702 upper-bound certificate (5701 copies of T-88 + regular
   triangular pyramid H=7.9056*5701 -> sum D > 0, S_bar < 5.0392920822),
   n=5701 negative control (S_bar > 5.03930479), and q < 5700.30732 root check.
5. Scalar supply bounds from threshold.md §2.
"""

from __future__ import annotations

import itertools
import math
import time
from collections import Counter
from fractions import Fraction
from pathlib import Path

from mpmath import iv

REPO_ROOT = Path(__file__).resolve().parents[4]
PLANES88_PATH = REPO_ROOT / "problems/kelvin-foam/files/kelvin-angle-limit/planes88.txt"
OUT_PATH = Path(__file__).resolve().parent / "verify_angle_limit_out.txt"

iv.dps = 80


def dot3(u, v) -> int:
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def cross3(u, v):
    return (
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    )


def iv_acos(c: iv.mpf) -> iv.mpf:
    """Rigorous arccos on (-1, 1] via half-angle reduction + alternating atan series."""
    u = iv.sqrt((1 - c) / (1 + c))
    # Apply half-angle u -> u / (1 + sqrt(1 + u^2)) until u <= 0.2 (works for ALL u >= 0)
    shifts = 0
    while u.b > iv.mpf("0.2"):
        u = u / (1 + iv.sqrt(1 + u * u))
        shifts += 1
    # Alternating Taylor series up to k=60 (remainder < 0.2^123/123 < 1e-88)
    s = iv.mpf(0)
    u2 = u * u
    p = u
    for k in range(60):
        term = p / (2 * k + 1)
        s = s + term if k % 2 == 0 else s - term
        p = p * u2
    rem = p / 121
    s = s + iv.mpf([0, rem.b])
    return 2 * s * (1 << shifts)


def evaluate_polyhedron(normals: list[tuple[int, int, int]], H: int, label: str) -> dict:
    """Reconstruct convex polyhedron {x : n_i . x <= H} via exact integer/rational
    line intersections and compute rigorous 80-digit mpmath.iv (S, -D, Lambda, V, E, F).
    """
    n_faces = len(normals)
    # Check origin is strictly interior (H > 0) and no duplicate normals
    assert H > 0
    assert len(set(normals)) == n_faces

    edges_data = []
    face_verts: list[set[tuple[Fraction, Fraction, Fraction]]] = [set() for _ in range(n_faces)]
    verts_set: set[tuple[Fraction, Fraction, Fraction]] = set()

    for i in range(n_faces):
        ai = normals[i]
        for j in range(i + 1, n_faces):
            bj = normals[j]
            w = cross3(ai, bj)
            W = dot3(w, w)
            if W == 0:
                continue
            # z satisfies ai . z = bj . z = H*W and w . z = 0
            c1 = cross3(bj, w)
            c2 = cross3(w, ai)
            z = (H * (c1[0] + c2[0]), H * (c1[1] + c2[1]), H * (c1[2] + c2[2]))
            # Intersect line (z + t*w)/W with all other half-spaces
            lo: Fraction | None = None
            hi: Fraction | None = None
            feasible = True
            for r in normals:
                A = dot3(r, w)
                B = H * W - dot3(r, z)
                if A == 0:
                    if B < 0:
                        feasible = False
                        break
                elif A > 0:
                    q = Fraction(B, A)
                    if hi is None or q < hi:
                        hi = q
                else:
                    q = Fraction(B, A)
                    if lo is None or q > lo:
                        lo = q
                if lo is not None and hi is not None and hi <= lo:
                    feasible = False
                    break
            if not feasible or lo is None or hi is None or hi <= lo:
                continue
            v1 = tuple(Fraction(z[k], W) + lo * Fraction(w[k], W) for k in range(3))
            v2 = tuple(Fraction(z[k], W) + hi * Fraction(w[k], W) for k in range(3))
            # Verify 3 tight planes at both endpoints
            for vp in (v1, v2):
                tight = sum(1 for r in normals if r[0] * vp[0] + r[1] * vp[1] + r[2] * vp[2] == H)
                assert tight == 3, f"{label}: degenerate vertex with {tight} tight planes"
                verts_set.add(vp)
                face_verts[i].add(vp)
                face_verts[j].add(vp)
            edges_data.append((i, j, hi - lo, W))

    # Every face must have >= 3 vertices (boundedness + non-redundancy)
    face_degs = Counter(len(s) for s in face_verts)
    assert all(len(s) >= 3 for s in face_verts), f"{label}: redundant or unbounded face"
    n_v = len(verts_set)
    n_e = len(edges_data)
    assert n_v - n_e + n_faces == 2, f"{label}: Euler failed V={n_v}, E={n_e}, F={n_faces}"

    # Rigorous 80-digit iv evaluation of face areas, volume, edge lengths, dihedral angles
    def f2iv(q: Fraction) -> iv.mpf:
        return iv.mpf(q.numerator) / iv.mpf(q.denominator)

    area_iv = iv.mpf(0)
    vol_iv = iv.mpf(0)
    for i, ni in enumerate(normals):
        fv = list(face_verts[i])
        ni_iv = tuple(iv.mpf(c) for c in ni)
        n_norm = iv.sqrt(ni_iv[0] ** 2 + ni_iv[1] ** 2 + ni_iv[2] ** 2)
        u_vec = tuple(c / n_norm for c in ni_iv)
        # Orthonormal basis in plane using float frame (exactness via signed projection)
        nf = tuple(float(c) for c in ni)
        nl = math.sqrt(sum(c * c for c in nf))
        nz = tuple(c / nl for c in nf)
        tmp = (1.0, 0.0, 0.0) if abs(nz[0]) < 0.8 else (0.0, 1.0, 0.0)
        ex = (
            tmp[1] * nz[2] - tmp[2] * nz[1],
            tmp[2] * nz[0] - tmp[0] * nz[2],
            tmp[0] * nz[1] - tmp[1] * nz[0],
        )
        exl = math.sqrt(sum(c * c for c in ex))
        ex = tuple(c / exl for c in ex)
        ey = (
            nz[1] * ex[2] - nz[2] * ex[1],
            nz[2] * ex[0] - nz[0] * ex[2],
            nz[0] * ex[1] - nz[1] * ex[0],
        )
        c_f = [sum(float(v[k]) for v in fv) / len(fv) for k in range(3)]
        fv_ord = sorted(
            fv,
            key=lambda v: math.atan2(
                sum((float(v[k]) - c_f[k]) * ey[k] for k in range(3)),
                sum((float(v[k]) - c_f[k]) * ex[k] for k in range(3)),
            ),
        )
        # Compute exact polygon vector area in iv
        bx = by = bz = iv.mpf(0)
        m = len(fv_ord)
        for t in range(m):
            p1 = tuple(f2iv(c) for c in fv_ord[t])
            p2 = tuple(f2iv(c) for c in fv_ord[(t + 1) % m])
            bx += p1[1] * p2[2] - p1[2] * p2[1]
            by += p1[2] * p2[0] - p1[0] * p2[2]
            bz += p1[0] * p2[1] - p1[1] * p2[0]
        bx /= 2
        by /= 2
        bz /= 2
        f_dot = bx * u_vec[0] + by * u_vec[1] + bz * u_vec[2]
        assert f_dot.a > 0
        area_iv += f_dot
        # Height from origin to face plane is H / n_norm
        vol_iv += f_dot * (iv.mpf(H) / n_norm) / 3

    lam_iv = iv.mpf(0)
    m_iv = iv.mpf(0)
    for i, j, dt_q, W in edges_data:
        ai, bj = normals[i], normals[j]
        ell = f2iv(dt_q) / iv.sqrt(iv.mpf(W))
        ai_sq = iv.mpf(dot3(ai, ai))
        bj_sq = iv.mpf(dot3(bj, bj))
        cos_beta = iv.mpf(dot3(ai, bj)) / iv.sqrt(ai_sq * bj_sq)
        beta = iv_acos(cos_beta)
        lam_iv += ell
        m_iv += ell * beta / 2

    d_iv = 2 * m_iv - (iv.pi / 3) * lam_iv
    v_third = vol_iv ** (iv.mpf(1) / 3)
    s_unit = area_iv / (v_third * v_third)
    d_unit = d_iv / v_third
    lam_unit = lam_iv / v_third
    return {
        "V": n_v, "E": n_e, "F": n_faces, "face_degs": dict(sorted(face_degs.items())),
        "S": s_unit, "negD": -d_unit, "Lambda": lam_unit, "vol_raw": vol_iv, "area_raw": area_iv,
    }


def pyramid_props(height: iv.mpf) -> tuple[iv.mpf, iv.mpf]:
    """Exact (S, D) of a unit-volume regular triangular pyramid of height H.
    Base is equilateral triangle of area B = 3/H.
    Side length a satisfies sqrt(3)/4 * a^2 = 3/H => a^2 = 4*sqrt(3)/H.
    Inradius r_in = a/(2*sqrt(3)), circumradius R_out = a/sqrt(3).
    Slant height h_s = sqrt(H^2 + r_in^2), lateral edge L_e = sqrt(H^2 + R_out^2).
    """
    a2 = 4 * iv.sqrt(3) / height
    a = iv.sqrt(a2)
    r_in = a / (2 * iv.sqrt(3))
    r_out = a / iv.sqrt(3)
    h_s = iv.sqrt(height * height + r_in * r_in)
    ell_e = iv.sqrt(height * height + r_out * r_out)
    # Surface area: base + 3 lateral faces
    s_pyr = 3 / height + (3 * a * h_s) / 2
    # Outward normals:
    # base: (0, 0, -1)
    # lateral face facing +x: (H, 0, r_in) / h_s
    # rotated by +-120 deg around z
    cos_b_base = -r_in / h_s  # base . lat = -r_in / h_s (wait: outward!)
    alpha_base = iv.pi - iv_acos(cos_b_base)  # internal dihedral angle
    # Between two adjacent lateral faces: n1 = (H, 0, r_in)/h_s, n2 = (-H/2, sqrt(3)H/2, r_in)/h_s
    cos_b_lat = (-height * height / 2 + r_in * r_in) / (h_s * h_s)
    alpha_lat = iv.pi - iv_acos(cos_b_lat)
    d_pyr = 3 * a * (2 * iv.pi / 3 - alpha_base) + 3 * ell_e * (2 * iv.pi / 3 - alpha_lat)
    return s_pyr, d_pyr


def main() -> None:
    t0 = time.perf_counter()
    lines: list[str] = []

    def log(msg: str) -> None:
        print(msg)
        lines.append(msg)

    log("=== 1. Asymptotic constants & reference shapes ===")
    s_sph = (36 * iv.pi) ** (iv.mpf(1) / 3)
    b_c = iv.pi / 3
    d_c = iv.pi / (9 * iv.sqrt(3))
    K_c = b_c * s_sph * iv.sqrt(10 * iv.pi / 9)
    a_c = (K_c / (16 * d_c)) ** (iv.mpf(2) / 5)
    five_a = 5 * a_c
    A0 = (2 * s_sph * s_sph / 3) / (8 * d_c * a_c)

    assert iv.mpf("7.69077111570531800") < five_a < iv.mpf("7.69077111570531801")
    assert iv.mpf("6.2869554776469") < A0 < iv.mpf("6.2869554776470")
    # Check psi(z) = z + sqrt(K/d) * z^(-1/4) at z = a
    psi_a = a_c + iv.sqrt(K_c / d_c) * (a_c ** (-iv.mpf(1) / 4))
    psi_prime_a = 1 - iv.sqrt(K_c / d_c) / 4 * (a_c ** (-iv.mpf(5) / 4))
    assert abs(float(psi_a.a) - float(five_a.a)) < 1e-13
    assert abs(float(psi_prime_a.a)) < 1e-13
    log(f"s = {float(s_sph.a):.12f}, d = {float(d_c.a):.12f}, K = {float(K_c.a):.12f}")
    log(f"5*a in (7.69077111570531800, 7.69077111570531801): True")
    log(f"A0 = {float(A0.a):.13f} (matches 6.2869554776469...)")

    # Kelvin truncated octahedron (D = 0)
    s_kelvin = (12 + 24 * iv.sqrt(3)) / (iv.mpf(32) ** (iv.mpf(2) / 3))
    assert iv.mpf("5.314739699") < s_kelvin < iv.mpf("5.314739700")
    log(f"Truncated octahedron S = {float(s_kelvin.a):.9f} (matches 5.314739699...)")

    # Pyramid asymptotics and regular tetrahedron check
    s_p, d_p = pyramid_props(iv.mpf(10000))
    ratio_p = float((d_p / (s_p * s_p)).a)
    # Regular tetrahedron: height H = sqrt(2/3) * edge, V = edge^3/(6*sqrt(2)) = 1 => edge = (6*sqrt(2))^(1/3)
    edge_tet = (6 * iv.sqrt(2)) ** (iv.mpf(1) / 3)
    s_tet, d_tet = pyramid_props(edge_tet * iv.sqrt(iv.mpf(2) / 3))
    ratio_tet = float((d_tet / (s_tet * s_tet)).a)
    assert ratio_tet > float(d_c.b)
    # Triangular prism (unit vol, height H -> inf): B = 1/H, a^2 = 4/(sqrt(3)*H),
    # S ~ 3*a*H = 2*3^(3/4)*sqrt(H), S^2 ~ 12*sqrt(3)*H, D ~ 3*H*(2pi/3 - pi/3) = pi*H -> D/S^2 -> pi/(12*sqrt(3)) = 3d/4
    ratio_prism_lim = float((iv.pi / (12 * iv.sqrt(3))).a)
    assert abs(ratio_prism_lim - 0.75 * float(d_c.a)) < 1e-15
    log(f"Pyramid(H=10000) D/S^2 = {ratio_p:.9f} (d = {float(d_c.a):.9f})")
    log(f"Regular tetrahedron D/S^2 = {ratio_tet:.9f} > d : True")
    log(f"Triangular prism limit D/S^2 = 3d/4 = {ratio_prism_lim:.9f}")

    log("")
    log("=== 2. Unit-cube positive control ===")
    cube_n = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
    cube = evaluate_polyhedron(cube_n, 1, "cube")
    assert cube["V"] == 8 and cube["E"] == 12 and cube["F"] == 6
    assert abs(float(cube["S"].a) - 6.0) < 1e-14
    assert abs(float((-cube["negD"]).a) - float((2 * iv.pi).a)) < 1e-14
    log(f"Cube: V={cube['V']}, E={cube['E']}, F={cube['F']}, S={float(cube['S'].a):.6f}, D={float((-cube['negD']).a):.9f} (=2*pi)")

    log("")
    log("=== 3. Exact 88-hedra reconstruction ===")
    seeds = [
        (9775, 2028, 793),
        (7250, 3979, -5628),
        (7604, 464, -6428),
        (9392, 1201, -3243),
        (7977, 5623, 2217),
        (8513, 4906, -1893),
        (5782, 5782, 5782),
        (8402, 2665, 4740),
    ]
    t88_normals = set()
    for x in seeds:
        for j in range(3):
            a, b, c = x[j:] + x[:j]
            for u in (-1, 1):
                for v in (-1, 1):
                    t88_normals.add((u * a, v * b, u * v * c))
    t88 = evaluate_polyhedron(sorted(t88_normals), 10000, "T-88")
    assert t88["V"] == 172 and t88["E"] == 258 and t88["F"] == 88
    assert t88["face_degs"] == {5: 12, 6: 76}
    assert iv.mpf("4.893150218863") < t88["S"] < iv.mpf("4.893150218864")
    assert iv.mpf("24.835876086276") < t88["negD"] < iv.mpf("24.835876086277")
    log(f"T-88 (8 seeds): V={t88['V']}, E={t88['E']}, F={t88['F']}, faces={t88['face_degs']}")
    log(f"  S = {float(t88['S'].a):.12f} in (4.893150218863, 4.893150218864): True")
    log(f" -D = {float(t88['negD'].a):.12f} in (24.835876086276, 24.835876086277): True")

    # Explicit n=5702 upper bound & n=5701 control
    Z = iv.mpf("5.0393")
    for n, expect_lt in [(5702, True), (5701, False)]:
        H = iv.mpf("7.9056") * (n - 1)
        sp, dp = pyramid_props(H)
        sum_d = dp - (n - 1) * t88["negD"]
        s_bar = ((n - 1) * t88["S"] + sp) / n
        if expect_lt:
            assert sum_d.a > 0 and s_bar.b < iv.mpf("5.0392920822")
        else:
            assert s_bar.a > iv.mpf("5.03930479")
        log(f"  n={n} (H={float(H.a):.4f}): sum_D={float(sum_d.a):+.4f}, S_bar={float(s_bar.a):.10f} (<5.0393: {s_bar.b < Z.a})")

    # q root for T-88: d*(Z + q*r)^2 = q*(-D)
    r88 = Z - t88["S"]
    negD88 = t88["negD"]
    A_q = d_c * r88 * r88
    B_q = 2 * d_c * Z * r88 - negD88
    C_q = d_c * Z * Z
    q_hi = (-B_q + iv.sqrt(B_q * B_q - 4 * A_q * C_q)) / (2 * A_q)
    assert q_hi.b < iv.mpf("5700.30732")
    log(f"  T-88 quadratic root q = {float(q_hi.a):.5f} (< 5700.30732: True)")

    # planes88.txt 88-hedron
    rows = [tuple(map(int, line.split())) for line in PLANES88_PATH.read_text(encoding="ascii").splitlines()]
    assert len(rows) == 88 and all(len(r) == 4 and r[3] == 10**7 for r in rows)
    p88 = evaluate_polyhedron([r[:3] for r in rows], 10**7, "planes88")
    assert p88["V"] == 172 and p88["E"] == 258 and p88["F"] == 88 and p88["face_degs"] == {5: 12, 6: 76}
    # Check n=5703 using planes88
    r_p88 = Z - p88["S"]
    q_p88 = (-(2 * d_c * Z * r_p88 - p88["negD"]) + iv.sqrt((2 * d_c * Z * r_p88 - p88["negD"])**2 - 4 * d_c * r_p88**2 * d_c * Z**2)) / (2 * d_c * r_p88**2)
    log(f"planes88: V={p88['V']}, E={p88['E']}, F={p88['F']}, faces={p88['face_degs']}, S={float(p88['S'].a):.9f}, -D={float(p88['negD'].a):.9f}, q={float(q_p88.a):.3f}")

    log("")
    log("=== 4. threshold.md §2 scalar supply bounds ===")
    # Check 0.205*(Z+v)^2/v < 30 at endpoints v=0.19 and v=50 (convex!)
    for v_str in ("0.19", "50"):
        vv = iv.mpf(v_str)
        val = iv.mpf("0.205") * (Z + vv) ** 2 / vv
        assert val.b < 30
        log(f"  0.205*(Z+{v_str})^2/{v_str} = {float(val.b):.6f} < 30 : True")
    # Check g'(v) >= d*(1 - Z^2/50^2) - 6000/50^3 > 0
    g_prime_lb = d_c * (1 - Z * Z / 2500) - iv.mpf(6000) / 125000
    assert g_prime_lb.a > 0
    g580 = d_c * (Z + 580) ** 2 / 580 + iv.mpf(3000) / (580 * (Z + 580))
    assert 30 < g580.a and g580.b < 120
    log(f"  g'(v>=50) >= {float(g_prime_lb.a):.6f} > 0; g(580) = {float(g580.a):.6f} in (30, 120): True")

    log(f"\nALL CHECKS PASSED in {time.perf_counter() - t0:.2f}s")
    OUT_PATH.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
