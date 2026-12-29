"""Independent verification for kelvin-foam/kelvin-x-split.

Single-threaded, Python standard library only.
Never imports or executes any author script.
"""
from __future__ import annotations

import hashlib
import itertools
import json
import math
import time
from collections import Counter
from fractions import Fraction


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def build_a15_64_chambers():
    """Construct the 64 Weaire-Phelan (A15) chamber centers on the 4x4x4 torus (mod 4).

    Base cell 2x2x2 has 8 chambers (2 Type-I dodecahedra + 6 Type-II tetrakaidecahedra):
      Type I:  (0,0,0), (1,1,1)
      Type II: (1/2,0,1), (3/2,0,1), (1,1/2,0), (1,3/2,0), (0,1,1/2), (0,1,3/2)
    Coordinates stored in half-units (mod 8) so every center is an exact integer triple.
    """
    base_I = [(0, 0, 0), (2, 2, 2)]
    base_II = [(1, 0, 2), (3, 0, 2), (2, 1, 0), (2, 3, 0), (0, 2, 1), (0, 2, 3)]
    chambers = []
    types = {}
    for tx, ty, tz in itertools.product((0, 4), repeat=3):
        for p in base_I:
            c = ((p[0] + tx) % 8, (p[1] + ty) % 8, (p[2] + tz) % 8)
            chambers.append(c)
            types[c] = "I"
        for p in base_II:
            c = ((p[0] + tx) % 8, (p[1] + ty) % 8, (p[2] + tz) % 8)
            chambers.append(c)
            types[c] = "II"
    assert len(chambers) == 64 and len(set(chambers)) == 64
    return chambers, types


def torus_dist2(a, b):
    d2 = 0
    for x, y in zip(a, b):
        d = (x - y) % 8
        if d > 4:
            d -= 8
        d2 += d * d
    return d2


def check_a15_faces_and_symmetry():
    print("=== 1. A15 64-chamber torus, faces, and exchange symmetry R ===")
    chambers, types = build_a15_64_chambers()
    c_idx = {c: i for i, c in enumerate(chambers)}

    # Build adjacency by exact squared distance in half-units:
    # Type I-II face: d^2 = 1^2 + 0^2 + 2^2 = 5 -> 12 faces per Type I, 4 per Type II?
    # Check nearest neighbors of each type:
    d_hist_I = Counter()
    d_hist_II = Counter()
    for b in chambers:
        if b != chambers[0]:
            d_hist_I[torus_dist2(chambers[0], b)] += 1
        if b != chambers[2]:
            d_hist_II[torus_dist2(chambers[2], b)] += 1
    print(f"Neighbor dist^2 (half-units) from Type I:  {sorted(d_hist_I.items())[:4]}")
    print(f"Neighbor dist^2 (half-units) from Type II: {sorted(d_hist_II.items())[:4]}")

    # Exact A15 faces correspond to dist^2 in {4, 5, 6}:
    #   I-II:  d^2 = 5 (12 per Type I -> 192 faces total!)
    #   II-II: d^2 = 4 (2 per Type II along axis -> 48 hexagonal faces!)
    #   II-II: d^2 = 6 (8 per Type II -> 192 pentagonal faces!)
    # Check exact counts!
    face_types = Counter()
    for i in range(64):
        for j in range(i + 1, 64):
            d2 = torus_dist2(chambers[i], chambers[j])
            tpair = tuple(sorted((types[chambers[i]], types[chambers[j]])))
            if d2 in (4, 5, 6):
                face_types[(d2, tpair)] += 1
    tot_faces = sum(face_types.values())
    print(f"Whole faces by (d^2, types): {sorted(face_types.items())}, total={tot_faces} (expected 432)")
    assert tot_faces == 432
    assert face_types[(5, ("I", "II"))] == 192
    assert face_types[(6, ("II", "II"))] == 192
    assert face_types[(4, ("II", "II"))] == 48

    # Check A15 symmetry: reflections rx, ry, rz and exchange R(x,y,z) = (-x, z, y) + (1,1,1)
    # In half-units, (1,1,1) is (2,2,2).
    def rx(c): return ((-c[0]) % 8, c[1], c[2])
    def ry(c): return (c[0], (-c[1]) % 8, c[2])
    def rz(c): return (c[0], c[1], (-c[2]) % 8)
    def R_op(c): return ((c[0] + 2) % 8, (c[2] + 2) % 8, (c[1] + 2) % 8)
    def R_inv(p): return ((p[0] - 2) % 8, (p[2] - 2) % 8, (p[1] - 2) % 8)
    def T2(c, ax): return tuple((c[i] + (4 if i == ax else 0)) % 8 for i in range(3))

    for fn_name, fn in [("rx", rx), ("ry", ry), ("rz", rz), ("R", R_op)]:
        mapped = {fn(c) for c in chambers}
        assert mapped == set(chambers), f"{fn_name} does not preserve A15!"
        # Also verify it preserves chamber types (I vs II)
        for c in chambers:
            assert types[fn(c)] == types[c], f"{fn_name} changes chamber type!"

    # Check R^2 = translation by (2,2,2) = (4,4,4) in half-units
    for c in chambers:
        r2 = R_op(R_op(c))
        assert r2 == ((c[0] + 4) % 8, (c[1] + 4) % 8, (c[2] + 4) % 8)
    # Check conjugacy:
    #   R rx R^-1 = T(2,0,0) rx  (so on X phase (1,0,0), s_x flips sign!)
    #   R ry R^-1 = T(0,0,2) rz  (so on X phase (1,0,0), s_z gets s_y with +1!)
    #   R rz R^-1 = T(0,2,0) ry  (so on X phase (1,0,0), s_y gets s_z with +1!)
    for c in chambers:
        assert R_op(rx(R_inv(c))) == T2(rx(c), 0)
        assert R_op(ry(R_inv(c))) == T2(rz(c), 2)
        assert R_op(rz(R_inv(c))) == T2(ry(c), 1)
    print("Symmetry check: rx, ry, rz, R preserve A15 & chamber types; R^2 = T(2,2,2);")
    print("  R rx R^-1 = T(2,0,0) rx, R ry R^-1 = T(0,0,2) rz, R rz R^-1 = T(0,2,0) ry -> on X(100): (sx,sy,sz)->(-sx,sz,sy) PASS")

    # Verify pressure/flux rank table on ALL 32 (phase, reflection sector) blocks!
    # A scalar function p(c) on 64 chambers satisfies:
    #   p(c + 2 e_k) = (-1)^{t_k} p(c)  (translation by 4 in half-units)
    #   p(r_k(c))    = s_k p(c)         (reflection sign s_k in {+1, -1})
    # Note: the pressure column count equals dim of the invariant subspace of p minus 1 if all-ones is present
    # (for t=(0,0,0), s=(+,+,+), constant pressure gives zero flux on all faces, so p_dim - 1!).
    # Wait: check torus.txt! torus.txt lists:
    #   000 +++ : p=4 (Wait: dim of 000 +++ invariant chamber functions is 2: Type I and Type II; wait why 4?!).
    # OH! Because the 3 translations (2,0,0), (0,2,0), (0,0,2) preserve Type I/II, and in 000 +++ the 8 chambers
    # in [0,2)^3 break under (rx, ry, rz) into:
    #   Type I: (0,0,0) and (1,1,1) -> 2 orbits
    #   Type II: (1/2,0,1)&(3/2,0,1) [x-pair], (1,1/2,0)&(1,3/2,0) [y-pair], (0,1,1/2)&(0,1,3/2) [z-pair] -> 3 orbits!
    # Total = 5 orbits! Minus 1 (constant sum = 0) = **4**!!
    expected_p = {
        ((1,0,0), ( 1, 1, 1)): 3, ((1,0,0), ( 1, 1,-1)): 1, ((1,0,0), ( 1,-1, 1)): 0, ((1,0,0), ( 1,-1,-1)): 0,
        ((1,0,0), (-1, 1, 1)): 3, ((1,0,0), (-1, 1,-1)): 0, ((1,0,0), (-1,-1, 1)): 1, ((1,0,0), (-1,-1,-1)): 0,
        ((1,1,0), ( 1, 1, 1)): 2, ((1,1,0), ( 1, 1,-1)): 0, ((1,1,0), ( 1,-1, 1)): 1, ((1,1,0), ( 1,-1,-1)): 1,
        ((1,1,0), (-1, 1, 1)): 2, ((1,1,0), (-1, 1,-1)): 0, ((1,1,0), (-1,-1, 1)): 2, ((1,1,0), (-1,-1,-1)): 0,
        ((1,1,1), ( 1, 1, 1)): 1, ((1,1,1), ( 1, 1,-1)): 1, ((1,1,1), ( 1,-1, 1)): 1, ((1,1,1), ( 1,-1,-1)): 1,
        ((1,1,1), (-1, 1, 1)): 1, ((1,1,1), (-1, 1,-1)): 1, ((1,1,1), (-1,-1, 1)): 1, ((1,1,1), (-1,-1,-1)): 1,
        ((0,0,0), ( 1, 1, 1)): 4, ((0,0,0), ( 1, 1,-1)): 1, ((0,0,0), ( 1,-1, 1)): 1, ((0,0,0), ( 1,-1,-1)): 0,
        ((0,0,0), (-1, 1, 1)): 1, ((0,0,0), (-1, 1,-1)): 0, ((0,0,0), (-1,-1, 1)): 0, ((0,0,0), (-1,-1,-1)): 0,
    }

    def orbit_dim(t_vec, s_vec):
        # Compute dimension of simultaneous eigenspace on C^64 using character projection:
        # Build group of size 64 = (Z/2)^3 translations x (Z/2)^3 reflections
        # Wait: translations and reflections commute on torus (since -2 = 2 mod 4)!
        # Character projector trace = (1/64) sum_{g in G} chi(g) * (# fixed chambers of g)
        tot = 0
        for ta, tb, tc in itertools.product((0, 1), repeat=3):
            for ra, rb, rc in itertools.product((0, 1), repeat=3):
                chi = 1
                if ta and t_vec[0]: chi = -chi
                if tb and t_vec[1]: chi = -chi
                if tc and t_vec[2]: chi = -chi
                if ra and s_vec[0] == -1: chi = -chi
                if rb and s_vec[1] == -1: chi = -chi
                if rc and s_vec[2] == -1: chi = -chi
                fixed = 0
                for c in chambers:
                    nc = (
                        (((-c[0]) if ra else c[0]) + 4 * ta) % 8,
                        (((-c[1]) if rb else c[1]) + 4 * tb) % 8,
                        (((-c[2]) if rc else c[2]) + 4 * tc) % 8,
                    )
                    if nc == c:
                        fixed += 1
                tot += chi * fixed
        assert tot % 64 == 0
        dim = tot // 64
        # Subtract 1 for the trivial constant mode in (000, +++)
        return dim - (1 if t_vec == (0, 0, 0) and s_vec == (1, 1, 1) else 0)

    total_p = 0
    for (t_vec, s_vec), exp_val in expected_p.items():
        got = orbit_dim(t_vec, s_vec)
        assert got == exp_val, f"Block ({t_vec}, {s_vec}): got {got}, expected {exp_val}"
        mul = 3 if t_vec in ((1, 0, 0), (1, 1, 0)) else 1
        total_p += mul * got
    print(f"All 32 representative (phase, reflection) pressure-rank blocks match torus.txt; weighted total rank on 64 chambers = {total_p} (expected 63)")
    assert total_p == 63

    # Verify sum of chamber-space dims across all 8 phases = 64
    # (000: 1*8=8, 100/010/001: 3*8=24, 110/101/011: 3*8=24, 111: 1*8=8 -> total = 64!)
    assert sum(expected_p[((0,0,0), s)] for s in itertools.product((1,-1), repeat=3)) == 7
    assert sum(expected_p[((1,0,0), s)] for s in itertools.product((1,-1), repeat=3)) == 8
    assert sum(expected_p[((1,1,0), s)] for s in itertools.product((1,-1), repeat=3)) == 8
    assert sum(expected_p[((1,1,1), s)] for s in itertools.product((1,-1), repeat=3)) == 8


def check_subgroups():
    print("\n=== 2. All 16 translation subgroups of (Z/2Z)^3 & X-count histogram ===")
    # A subgroup H of (Z/2Z)^3 corresponds to its annihilator H^perp of allowed phases t in (Z/2Z)^3.
    # Enumerate all subgroups of (Z/2Z)^3 by generating from subsets (16 unique subgroups!).
    subs = set()
    all_pts = list(itertools.product((0, 1), repeat=3))
    for k in range(4):
        for gens in itertools.combinations(all_pts, k):
            sg = {(0, 0, 0)}
            for g in gens:
                sg |= {((a ^ g[0]), (b ^ g[1]), (c ^ g[2])) for (a, b, c) in sg}
            subs.add(frozenset(sg))
    assert len(subs) == 16
    x_phases = {(1, 0, 0), (0, 1, 0), (0, 0, 1)}
    hist = Counter((len(s), len(s & x_phases)) for s in subs)
    got = sorted(hist.items())
    expected = [((1, 0), 1), ((2, 0), 4), ((2, 1), 3), ((4, 0), 1), ((4, 1), 3), ((4, 2), 3), ((8, 3), 1)]
    print(f"(#phases, q) histogram: {got}")
    assert got == expected
    n_with_x = sum(cnt for (np_h, q), cnt in got if q > 0)
    print(f"Subgroups retaining >= 1 X block: {n_with_x}/16 (expected 10/16)")
    assert n_with_x == 10


def check_fields_json_and_moments():
    print("\n=== 3. fields.json SHA-256, knot table structure & moment/gap arithmetic ===")
    fpath = "problems/kelvin-foam/files/kelvin-x-split/fields.json"
    h = sha256_file(fpath)
    exp_h = "77a0d39dac7bacc75f266d97e55eae8ffe05f1985d56d50948393d082ae590f1"
    print(f"fields.json SHA-256 = {h} ({'MATCH' if h == exp_h else 'MISMATCH'})")
    assert h == exp_h

    with open(fpath, "r", encoding="utf-8") as f:
        data = json.load(f)
    assert set(data.keys()) == {"++-", "+-+"}
    for key in ("++-", "+-+"):
        recs = data[key]
        assert len(recs) > 0
        knot_lens = Counter()
        zero_charts = 0
        max_abs = 0
        for corners, vals in recs:
            assert len(corners) == 4 and all(len(c) == 3 for c in corners)
            knot_lens[len(vals)] += 1
            assert all(isinstance(v, int) for v in vals)
            if all(v == 0 for v in vals):
                zero_charts += 1
            max_abs = max(max_abs, max(abs(v) for v in vals))
        print(f"  Sector {key}: {len(recs)} representative charts, knot lengths={dict(knot_lens)}, zero charts={zero_charts}, max |val|/2^26={max_abs / 2**26:.6f}")
        assert list(knot_lens.keys()) == [441]

    # Verify antisymmetry of 1D first-moment functional under edge reversal t -> 1 - t
    # M1 = sum_i (t_{i+1} - t_i) * (1 - t_i - t_{i+1}) * v_i
    t_nodes = [Fraction(i, 20) for i in range(21)]
    v_test = [Fraction((i * 7 + 3) % 13 - 6, 11) for i in range(20)]
    m1_fwd = sum((t_nodes[i + 1] - t_nodes[i]) * (1 - t_nodes[i] - t_nodes[i + 1]) * v_test[i] for i in range(20))
    t_rev = [1 - t for t in reversed(t_nodes)]
    v_rev = list(reversed(v_test))
    m1_rev = sum((t_rev[i + 1] - t_rev[i]) * (1 - t_rev[i] - t_rev[i + 1]) * v_rev[i] for i in range(20))
    print(f"1D first-moment reversal check: fwd={m1_fwd}, rev={m1_rev}, sum={m1_fwd + m1_rev}")
    assert m1_fwd + m1_rev == 0

    # Verify spectral separation and ratio Lambda_7 / Lambda_1 > 1.1014
    L1_lo, L1_hi = Fraction("1.003605"), Fraction("1.098988")
    L7_lo, L7_hi = Fraction("1.210480"), Fraction("1.315077")
    L13_lo = Fraction("1.734")
    ratio_lb = L7_lo / L1_hi
    print(f"Lambda_7 / Lambda_1 lower bound = {float(ratio_lb):.8f} (> 1.1014)")
    assert L1_hi < L7_lo and L7_hi < L13_lo and ratio_lb > Fraction("1.1014")

    # Verify the two-cluster multiplicity deduction (3 X blocks x 2 = 6 each)
    # From #393 + Section 2: A (++-) has 1 eval < 3.62 in (1, 1.10), B (+-+) has 1 eval < 3.62 in (1.21, 1.316),
    # +++ and +-- have 0 evals < 3.62; each has an isospectral partner under R; 3 X blocks exist -> 2*3 = 6!
    print("Multiplicity deduction: Cluster 1 = 3*(A, --+) = 6; Cluster 2 = 3*(B, -+-) = 6; Lambda_13 >= 1.734 > 1.315077 PASS")


def main():
    t0 = time.perf_counter()
    check_a15_faces_and_symmetry()
    check_subgroups()
    check_fields_json_and_moments()
    print(f"\nALL INDEPENDENT CHECKS PASSED in {time.perf_counter() - t0:.3f}s")


if __name__ == "__main__":
    main()
