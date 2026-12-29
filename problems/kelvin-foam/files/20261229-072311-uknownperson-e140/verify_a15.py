#!/usr/bin/env python3
"""Independent verification of kelvin-foam/kelvin-a15-local.

Standalone implementation (does NOT import or execute any author code).
Writes UTF-8 output to verify_a15_out.txt.
Checks:
1. Exact algebraic reconstruction of flat equal-volume A15 Laguerre tiling in Q(2^(1/3))
   (cube side 4, sites, weights, cells D and T, counts, volumes, vertex power gap,
   inactive tail bound, exact surface area S0, and unweighted Voronoi control).
2. Exact affine shear F''(0) on the 8-cell period (x -> x + t*y, volume-preserving).
3. Theorem arithmetic identities: scaling, exception-cell bound, dispersion endpoint
   constants and ||k||_inf^2/68 conversion, ring-sum constants sigma_5/sigma_6,
   vertex-count bound, and rank count consistency.
"""

from __future__ import annotations

import itertools
import math
import time
from fractions import Fraction
from pathlib import Path

from mpmath import iv

OUT_PATH = Path(__file__).resolve().parent / "verify_a15_out.txt"
iv.dps = 100
C_IV = iv.mpf(2) ** (iv.mpf(1) / 3)


class QC:
    """Exact element a + b*c + d*c^2 of Q(c), c^3 = 2."""

    __slots__ = ("a", "b", "d")

    def __init__(self, a: Fraction | int, b: Fraction | int = 0, d: Fraction | int = 0):
        self.a = Fraction(a)
        self.b = Fraction(b)
        self.d = Fraction(d)

    def __add__(self, o: QC | Fraction | int) -> QC:
        if not isinstance(o, QC):
            return QC(self.a + o, self.b, self.d)
        return QC(self.a + o.a, self.b + o.b, self.d + o.d)

    def __sub__(self, o: QC | Fraction | int) -> QC:
        if not isinstance(o, QC):
            return QC(self.a - o, self.b, self.d)
        return QC(self.a - o.a, self.b - o.b, self.d - o.d)

    def __neg__(self) -> QC:
        return QC(-self.a, -self.b, -self.d)

    def __mul__(self, o: QC | Fraction | int) -> QC:
        if not isinstance(o, QC):
            return QC(self.a * o, self.b * o, self.d * o)
        a, b, d = self.a, self.b, self.d
        x, y, z = o.a, o.b, o.d
        return QC(
            a * x + 2 * (b * z + d * y),
            a * y + b * x + 2 * d * z,
            a * z + b * y + d * x,
        )

    def __truediv__(self, o: QC | Fraction | int) -> QC:
        if not isinstance(o, QC):
            return QC(self.a / o, self.b / o, self.d / o)
        x, y, z = o.a, o.b, o.d
        # Norm(x + yc + zc^2) = x^3 + 2y^3 + 4z^3 - 6xyz
        # Inverse cofactor: (x^2 - 2yz) + (2z^2 - xy)c + (y^2 - xz)c^2
        nm = x**3 + 2 * y**3 + 4 * z**3 - 6 * x * y * z
        assert nm != 0, "division by zero in Q(c)"
        inv = QC((x * x - 2 * y * z) / nm, (2 * z * z - x * y) / nm, (y * y - x * z) / nm)
        return self * inv

    def __eq__(self, o: object) -> bool:
        if isinstance(o, QC):
            return self.a == o.a and self.b == o.b and self.d == o.d
        if isinstance(o, (int, Fraction)):
            return self.a == o and self.b == 0 and self.d == 0
        return False

    def is_zero(self) -> bool:
        return self.a == 0 and self.b == 0 and self.d == 0

    def to_iv(self) -> iv.mpf:
        def f2iv(q: Fraction) -> iv.mpf:
            return iv.mpf(q.numerator) / iv.mpf(q.denominator)
        return f2iv(self.a) + f2iv(self.b) * C_IV + f2iv(self.d) * (C_IV * C_IV)

    def sign(self) -> int:
        if self.is_zero():
            return 0
        val = self.to_iv()
        if val.a > 0:
            return 1
        if val.b < 0:
            return -1
        raise RuntimeError(f"Ambiguous sign at dps={iv.dps}: {self}")

    def __str__(self) -> str:
        return f"({self.a} + {self.b}*c + {self.d}*c^2)"


def dot3(u, v) -> QC:
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def cross3(u, v):
    return (
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    )


def det3(m) -> QC:
    return (
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    )


def solve3(rows, rhs):
    d = det3(rows)
    if d.is_zero():
        return None
    out = []
    for col in range(3):
        m = [list(r) for r in rows]
        for row in range(3):
            m[row][col] = rhs[row]
        out.append(det3(m) / d)
    return tuple(out)


def build_a15_sites(w_d: QC) -> list[tuple[tuple[int, int, int], str, QC]]:
    """All A15 sites in fundamental cube [0, 4)^3."""
    base_d = [(0, 0, 0), (2, 2, 2)]
    base_t = []
    for sgn in (-1, 1):
        for p in ((sgn, 0, 2), (2, sgn, 0), (0, 2, sgn)):
            base_t.append((p[0] % 4, p[1] % 4, p[2] % 4))
    sites = [(p, "D", w_d) for p in base_d] + [(p, "T", QC(0)) for p in base_t]
    assert len(sites) == 8
    return sites


def reconstruct_cell(origin: tuple[int, int, int], kind: str, w_self: QC,
                     base_sites: list, r2_max: int = 6) -> dict:
    # Enumerate neighbor vectors r = q - origin with 0 < |r|^2 <= r2_max
    planes = []
    cand_check = []
    lim = int(math.isqrt(12)) + 1
    for bp, bkind, bw in base_sites:
        for sx in range(-2, 3):
            for sy in range(-2, 3):
                for sz in range(-2, 3):
                    r = (bp[0] + 4 * sx - origin[0],
                         bp[1] + 4 * sy - origin[1],
                         bp[2] + 4 * sz - origin[2])
                    r2 = r[0] * r[0] + r[1] * r[1] + r[2] * r[2]
                    if r2 == 0 or r2 > 12:
                        continue
                    h = (QC(r2) + w_self - bw) / 2
                    cand_check.append((r, r2, bkind, h))
                    if r2 <= r2_max:
                        planes.append((r, r2, bkind, h))
    planes.sort(key=lambda item: item[0])

    # Intersect all triples of planes
    verts = []
    vert_planes = []
    v_map: dict[tuple, int] = {}
    n = len(planes)
    for i in range(n):
        ri, _, _, hi = planes[i]
        for j in range(i + 1, n):
            rj, _, _, hj = planes[j]
            for k in range(j + 1, n):
                rk, _, _, hk = planes[k]
                rows = [
                    (QC(ri[0]), QC(ri[1]), QC(ri[2])),
                    (QC(rj[0]), QC(rj[1]), QC(rj[2])),
                    (QC(rk[0]), QC(rk[1]), QC(rk[2])),
                ]
                pt = solve3(rows, (hi, hj, hk))
                if pt is None:
                    continue
                ok = True
                active = []
                for idx, (rp, _, _, hp) in enumerate(planes):
                    lhs = QC(rp[0]) * pt[0] + QC(rp[1]) * pt[1] + QC(rp[2]) * pt[2]
                    sg = (hp - lhs).sign()
                    if sg < 0:
                        ok = False
                        break
                    if sg == 0:
                        active.append(idx)
                if not ok:
                    continue
                assert len(active) == 3, f"degenerate vertex with {len(active)} active planes"
                key = tuple((x.a, x.b, x.d) for x in pt)
                if key not in v_map:
                    v_map[key] = len(verts)
                    verts.append(pt)
                    vert_planes.append(frozenset(active))

    # Check all planes up to r2 <= 12 at every vertex and record min power gap
    min_gap: QC | None = None
    max_norm2: QC | None = None
    for pt, act in zip(verts, vert_planes):
        n2 = dot3(pt, pt)
        if max_norm2 is None or (n2 - max_norm2).sign() > 0:
            max_norm2 = n2
        n_tight = 0
        for rp, _, _, hp in cand_check:
            lhs = QC(rp[0]) * pt[0] + QC(rp[1]) * pt[1] + QC(rp[2]) * pt[2]
            gap = (hp - lhs) * 2
            sg = gap.sign()
            assert sg >= 0, f"missed constraint r={rp} at vertex!"
            if sg == 0:
                n_tight += 1
            else:
                if min_gap is None or (gap - min_gap).sign() < 0:
                    min_gap = gap
        assert n_tight == 3, f"expected 3 tight planes up to r2=12, got {n_tight}"

    # Build faces (order vertices CCW around outward normal r)
    faces = []
    edges = set()
    for p_idx, (rp, r2, bkind, hp) in enumerate(planes):
        fv = [vi for vi, act in enumerate(vert_planes) if p_idx in act]
        if len(fv) < 3:
            continue
        # Center of face
        m = len(fv)
        cx = sum((verts[vi][0] for vi in fv), QC(0)) / m
        cy = sum((verts[vi][1] for vi in fv), QC(0)) / m
        cz = sum((verts[vi][2] for vi in fv), QC(0)) / m
        # Sort by angle in tangent plane using iv float
        rn = tuple(float(c) for c in rp)
        rn_len = math.sqrt(sum(x * x for x in rn))
        nz = tuple(x / rn_len for x in rn)
        tmp = (1.0, 0.0, 0.0) if abs(nz[0]) < 0.8 else (0.0, 1.0, 0.0)
        ex = (
            tmp[1] * nz[2] - tmp[2] * nz[1],
            tmp[2] * nz[0] - tmp[0] * nz[2],
            tmp[0] * nz[1] - tmp[1] * nz[0],
        )
        ex_l = math.sqrt(sum(x * x for x in ex))
        ex = tuple(x / ex_l for x in ex)
        ey = (
            nz[1] * ex[2] - nz[2] * ex[1],
            nz[2] * ex[0] - nz[0] * ex[2],
            nz[0] * ex[1] - nz[1] * ex[0],
        )
        c_f = (float(cx.to_iv().a), float(cy.to_iv().a), float(cz.to_iv().a))
        def ang(vi: int) -> float:
            d = (
                float(verts[vi][0].to_iv().a) - c_f[0],
                float(verts[vi][1].to_iv().a) - c_f[1],
                float(verts[vi][2].to_iv().a) - c_f[2],
            )
            return math.atan2(sum(d[t] * ey[t] for t in range(3)), sum(d[t] * ex[t] for t in range(3)))
        fv_ord = sorted(fv, key=ang)
        # Verify exact coplanarity and outward cyclic area vector
        B = (QC(0), QC(0), QC(0))
        for t in range(m):
            u_pt = verts[fv_ord[t]]
            v_pt = verts[fv_ord[(t + 1) % m]]
            cr = cross3(u_pt, v_pt)
            B = (B[0] + cr[0], B[1] + cr[1], B[2] + cr[2])
            e = (min(fv_ord[t], fv_ord[(t + 1) % m]), max(fv_ord[t], fv_ord[(t + 1) % m]))
            edges.add(e)
        B = (B[0] / 2, B[1] / 2, B[2] / 2)
        rq = (QC(rp[0]), QC(rp[1]), QC(rp[2]))
        b_dot_r = dot3(B, rq)
        assert b_dot_r.sign() > 0
        # Verify B is exactly parallel to r: B x r = 0
        br_cross = cross3(B, rq)
        assert all(c.is_zero() for c in br_cross)
        area_coeff = b_dot_r / r2  # B = area_coeff * r
        faces.append({
            "r": rp, "r2": r2, "neighbor_kind": bkind,
            "m": m, "verts": fv_ord, "B": B, "area_coeff": area_coeff,
        })

    # Exact volume = (1/3) sum_f B_f . X_{j(f)}
    vol = QC(0)
    for f in faces:
        vol = vol + dot3(f["B"], verts[f["verts"][0]]) / 3

    return {
        "kind": kind, "verts": verts, "edges": edges, "faces": faces,
        "vol": vol, "min_gap": min_gap, "max_norm2": max_norm2,
    }


def main() -> None:
    t0 = time.perf_counter()
    lines: list[str] = []

    def log(msg: str) -> None:
        print(msg)
        lines.append(msg)

    log("=== 1. Exact flat equal-volume A15 Laguerre geometry in Q(2^(1/3)) ===")
    w_d = QC(-5, 4, 0)  # 4*c - 5
    sites = build_a15_sites(w_d)
    cell_d = reconstruct_cell((0, 0, 0), "D", w_d, sites)
    cell_t = reconstruct_cell((1, 0, 2), "T", QC(0), sites)

    log(f"D cell: V={len(cell_d['verts'])}, E={len(cell_d['edges'])}, F={len(cell_d['faces'])}, vol={cell_d['vol']}")
    log(f"T cell: V={len(cell_t['verts'])}, E={len(cell_t['edges'])}, F={len(cell_t['faces'])}, vol={cell_t['vol']}")
    assert len(cell_d["verts"]) == 20 and len(cell_d["edges"]) == 30 and len(cell_d["faces"]) == 12
    assert len(cell_t["verts"]) == 24 and len(cell_t["edges"]) == 36 and len(cell_t["faces"]) == 14
    assert cell_d["vol"] == 8 and cell_t["vol"] == 8

    # Global periodic counts: 2*D + 6*T
    total_v = (2 * 20 + 6 * 24) // 4
    total_e = (2 * 30 + 6 * 36) // 3
    total_f = (2 * 12 + 6 * 14) // 2
    assert (total_v, total_e, total_f) == (46, 92, 54)
    log(f"Periodic counts (2D + 6T, quotient): V={total_v}, E={total_e}, F={total_f} (exact Euler: {total_v - total_e + total_f - 8 == 0})")

    # Face types & exact area vector coefficients
    d_types = sorted({(f["r2"], f["m"], f["neighbor_kind"], str(f["area_coeff"])) for f in cell_d["faces"]})
    t_types = sorted({(f["r2"], f["m"], f["neighbor_kind"], str(f["area_coeff"])) for f in cell_t["faces"]})
    log(f"D face types: {d_types}")
    log(f"T face types: {t_types}")
    assert d_types == [(5, 5, "T", "(0 + 0*c + 1/2*c^2)")]
    # Verify T has 4 A (r2=5, c^2/2), 8 B (r2=6, 1 - c^2/3), 2 H (r2=4, (4-c^2)/2)
    t_counts = {
        "A": sum(1 for f in cell_t["faces"] if f["r2"] == 5 and f["m"] == 5),
        "B": sum(1 for f in cell_t["faces"] if f["r2"] == 6 and f["m"] == 5),
        "H": sum(1 for f in cell_t["faces"] if f["r2"] == 4 and f["m"] == 6),
    }
    assert t_counts == {"A": 4, "B": 8, "H": 2}
    log(f"T face counts: {t_counts}")

    # Power gap check: exact 12 - 8*c (side 4) and 3 - 2*c (side 2)
    expected_gap = QC(12, -8, 0)
    assert cell_d["min_gap"] == expected_gap and cell_t["min_gap"] == expected_gap
    log(f"Min vertex power gap (D and T): {cell_d['min_gap']} = 12 - 8c (side 4) = {expected_gap/4} (side 2)")

    # Max vertex radius check: |X| < 1.46
    r_bound = iv.mpf(146) / 100
    d_max_r = iv.sqrt(cell_d["max_norm2"].to_iv())
    t_max_r = iv.sqrt(cell_t["max_norm2"].to_iv())
    assert d_max_r.b < r_bound.a and t_max_r.b < r_bound.a
    log(f"Max |X|: D={float(d_max_r.b):.8f}, T={float(t_max_r.b):.8f} (both < 1.46: True)")

    # Tail check for |r|^2 >= 13: r^2 - 2.92*r - 0.04 > 12 - 8*c
    r13 = iv.sqrt(13)
    tail_lb = 13 - iv.mpf(292) / 100 * r13 - iv.mpf(4) / 100
    gap_iv = expected_gap.to_iv()
    assert tail_lb.a > gap_iv.b
    log(f"Tail bound |r|^2>=13: lb={float(tail_lb.a):.6f} > min_gap={float(gap_iv.b):.6f}: True")

    # Exact surface area S0
    s0_iv = (
        24 * iv.sqrt(5) * (C_IV * C_IV) / 2
        + 24 * iv.sqrt(6) * (1 - (C_IV * C_IV) / 3)
        + 6 * (4 - C_IV * C_IV)
    ) / 16
    lo_s0 = iv.mpf("5.29695041726370448224")
    hi_s0 = iv.mpf("5.29695041726370448225")
    assert lo_s0.b < s0_iv.a and s0_iv.b < hi_s0.a
    log(f"Exact S0 = {float(s0_iv.a):.20f} in (5.29695041726370448224, 5.29695041726370448225): True")

    # Positive & negative control: unweighted Voronoi (w_D = 0)
    sites_u = build_a15_sites(QC(0))
    ud = reconstruct_cell((0, 0, 0), "D", QC(0), sites_u)
    ut = reconstruct_cell((1, 0, 2), "T", QC(0), sites_u)
    assert ud["vol"] == QC(Fraction(125, 16)) and ut["vol"] == QC(Fraction(129, 16))
    log(f"Control (unweighted Voronoi w=0): Vol(D)={ud['vol'].a}, Vol(T)={ut['vol'].a} (equal: False, expected 125/16 and 129/16)")

    log("")
    log("=== 2. Exact affine shear F''(0) on 8-cell period (x -> x + t*y) ===")
    # Under x' = M x with det M = 1, oriented area vector transforms by B' = M^{-T} B.
    # For M = [[1, t, 0], [0, 1, 0], [0, 0, 1]], M^{-T} = [[1, 0, 0], [-t, 1, 0], [0, 0, 1]].
    # So |B'(t)| = sqrt(Bx^2 + (By - t Bx)^2 + Bz^2).
    # d^2/dt^2 |B'(t)|_{t=0} = Bx^2 * (Bx^2 + Bz^2) / |B|^3.
    # Sum over the 54 unique faces per cube: 12 D-faces (each shared by D,T -> weight 1)
    # plus 6 * (8/2 B-faces + 2/2 H-faces) = 24 B-faces + 6 H-faces.
    # Wait: verify total D-faces = 2 * 12 = 24 (all A), B-faces = 6 * 8 / 2 = 24, H-faces = 6 * 2 / 2 = 6.
    def shear_f2(faces_list) -> iv.mpf:
        tot = iv.mpf(0)
        for f in faces_list:
            bx, by, bz = (c.to_iv() for c in f["B"])
            b2 = bx * bx + by * by + bz * bz
            b_norm = iv.sqrt(b2)
            tot += (bx * bx * (bx * bx + bz * bz)) / (b2 * b_norm)
        return tot

    # Collect all 54 unique faces per 8-cell period using exact signed-permutation symmetry
    # Actually D has 2 copies in cube; each D has 12 A faces, and A only connects D and T!
    # So 2 * shear_f2(D.faces) sums all 24 A faces exactly!
    # For T: 6 copies in cube (3 cyclic pairs: (1,0,2),(3,0,2); (2,1,0),(2,3,0); (0,2,1),(0,2,3)).
    # Each B/H face is shared by 2 T cells, so sum over all 6 T orientations * (1/2) gives exact B+H sum!
    # Compute exact B and H face contributions directly from T's faces rotated by cyclic perms:
    f2_A = 2 * shear_f2(cell_d["faces"])
    f2_BH = iv.mpf(0)
    # Cyclic permutations of (x,y,z) preserve T's lattice; check the 3 cyclic axes!
    for f in cell_t["faces"]:
        if f["r2"] == 5:
            continue
        bx, by, bz = (c.to_iv() for c in f["B"])
        b2 = bx * bx + by * by + bz * bz
        b_norm = iv.sqrt(b2)
        # Averaging over 3 cyclic permutations sums all 3 orientations (2 T cells per orientation * 1/2 = 3)
        for px, py, pz in ((bx, by, bz), (by, bz, bx), (bz, bx, by)):
            f2_BH += (px * px * (px * px + pz * pz)) / (b2 * b_norm)
    f2_tot = f2_A + f2_BH
    assert iv.mpf("23.67193434058") < f2_tot < iv.mpf("23.67193434059")
    log(f"Affine shear F''(0) (exact on 54 faces): {float(f2_tot.a):.12f} (matches 23.67193434058...)")

    log("")
    log("=== 3. Theorem constants & dispersion inequalities ===")
    # Exception-cell lower bound
    gap_exc = s0_iv - iv.mpf("4.913042")
    inv_gap = 1 / gap_exc
    assert inv_gap.a > iv.mpf(13) / 5
    eta_5288 = s0_iv - iv.mpf("5.288339")
    pct = (iv.mpf(13) / 5) * eta_5288
    assert pct.a > iv.mpf("0.0223")
    log(f"Exception-cell: 1/(S0 - 4.913042) = {float(inv_gap.a):.6f} > 13/5; (13/5)*(S0-5.288339) = {float(pct.a)*100:.4f}% > 2.23%")

    # Ring-sum constants sigma_5 and sigma_6
    sig5 = iv.sqrt(10 + 2 * iv.sqrt(5)) / 4
    sig6 = iv.sqrt(3) / 2
    assert sig5.b < (iv.mpf(119) / 125).a and sig6.b < (iv.mpf(87) / 100).a
    log(f"Ring constants: sigma_5={float(sig5.b):.6f} < 119/125, sigma_6={float(sig6.b):.6f} < 87/100")

    # Dispersion endpoint constants (dispersion.md)
    u0 = 16 / (iv.mpf("1.307") * iv.mpf("0.037"))
    u30 = 16 / (iv.mpf("1.307") * iv.mpf("0.0268"))
    a0 = 16 / (7 * iv.mpf("0.0219"))
    a30 = 16 / (7 * iv.mpf("0.0116"))
    assert u0.b < 331 and u30.b < 457
    assert a0.b < 105 and a30.b < 198
    assert (457 - 331) / 30 <= 4.2 + 1e-12
    assert (198 - 105) / 30 <= 3.1 + 1e-12
    den68 = iv.mpf("52.5") + iv.mpf("1.55") * (iv.pi ** 2)
    assert den68.b < 68
    log(
        f"Dispersion endpoints: U0={float(u0.b):.3f}<331, U30={float(u30.b):.3f}<457 (slope=4.2); "
        f"A0={float(a0.b):.3f}<105, A30={float(a30.b):.3f}<198 (slope=3.1); "
        f"52.5+1.55*pi^2={float(den68.b):.4f}<68 -> ||k||_inf^2/68 verified"
    )

    # Local-to-global scaling & vertex displacement check
    assert math.sqrt(24) * 0.01 < 0.05
    assert Fraction(3, 1000) / 2 == Fraction(3, 2000)
    assert Fraction(3, 250) / 2 == Fraction(3, 500)
    assert 3 * 8 + 7 == 31 and 363 - 326 - 6 == 31 and 147 - 110 - 6 == 31
    log(f"Scaling & rank checks: sqrt(24)*0.01={math.sqrt(24)*0.01:.5f}<0.05; 3N+7=31 at N=8; 363-326-6=31")

    log(f"\nALL CHECKS PASSED in {time.perf_counter() - t0:.2f}s")
    OUT_PATH.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
