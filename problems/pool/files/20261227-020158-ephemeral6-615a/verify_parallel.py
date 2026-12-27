"""Independent re-derivation of the parallel-model boundary numbers.

Does not import the archived program.  Usage:
    python -P verify_parallel.py parallel_orig.json
Methods differ from the archive on purpose:
  * circuit: the busbar network is one 4-edge ring, so any drive splits into
    two arcs in parallel; potentials follow from the arc currents (no nodal
    matrix), checked against an independent sympy mesh-current solve;
  * u16 wrap counts: brute force over every pair with numpy (the archive skips
    a tail by a lemma; here nothing is skipped);
  * conductance-tick theorem: brute force over a wider domain than the archive.
Negative controls N1-N5 inject known errors and must be detected.
"""
from fractions import Fraction as Q
import itertools
import json
import sys

import numpy as np
import sympy as sp

results = []


def record(name, mine, theirs):
    ok = (mine == theirs) if isinstance(mine, (list, tuple, bool)) else Q(mine) == Q(theirs)
    results.append((name, str(mine), str(theirs), ok))


def neg(name, wrong, right):
    results.append(("NEG " + name, str(wrong), "!= " + str(right), wrong != right))


# ------------------------------------------------------------------ ring solver
# Ring order: A1 -r- A2 -R2- B2 -r- B1 -R1- A1
def ring(r1, r2, r):
    nodes = ["A1", "A2", "B2", "B1"]
    edges = [("A1", "A2", r, "top"), ("A2", "B2", r2, "R2"), ("B2", "B1", r, "bot"), ("B1", "A1", r1, "R1")]
    return nodes, edges


def ring_drive(r1, r2, r, pos, neg_, current):
    """Inject `current` at pos, extract at neg_. Returns potentials (neg_=0) and edge currents
    signed in the ring direction listed above."""
    nodes, edges = ring(r1, r2, r)
    i0 = nodes.index(pos)
    # walk forward (ring order) from pos to neg_: arc F; backward: arc B
    order = nodes[i0:] + nodes[:i0]
    j = order.index(neg_)
    fwd_nodes = order[: j + 1]
    bwd_nodes = [order[0]] + order[j:][::-1]
    def arc_edges(seq):
        out = []
        for a, b in zip(seq, seq[1:]):
            for u, v, res, name in edges:
                if (u, v) == (a, b):
                    out.append((name, res, +1))
                elif (v, u) == (a, b):
                    out.append((name, res, -1))
        return out
    fe, be = arc_edges(fwd_nodes), arc_edges(bwd_nodes)
    rf, rb = sum(e[1] for e in fe), sum(e[1] for e in be)
    i_f = current * rb / (rf + rb)
    i_b = current * rf / (rf + rb)
    v_src = i_f * rf
    pot = {pos: v_src}
    cur = {}
    for seq, arc, ia in ((fwd_nodes, fe, i_f), (bwd_nodes, be, i_b)):
        v = v_src
        for (a, b), (name, res, sgn) in zip(zip(seq, seq[1:]), arc):
            v -= ia * res
            pot[b] = v
            cur[name] = sgn * ia
    assert pot[neg_] == 0
    return pot, cur, v_src


def mesh_check(r1v, r2v, rv):
    """Independent sympy KCL/KVL solve of ladder drive transresistance."""
    va2, vb1, vb2, i = sp.symbols("va2 vb1 vb2 i")
    R1, R2, r = sp.symbols("R1 R2 r", positive=True)
    va1 = sp.Symbol("va1")
    # ground B1, inject I at A1 (ladder drive A1,B1)
    eqs = [
        sp.Eq((va1 - va2) / r + (va1 - 0) / R1, 1),       # node A1, I = 1
        sp.Eq((va2 - va1) / r + (va2 - vb2) / R2, 0),     # node A2
        sp.Eq((vb2 - va2) / R2 + (vb2 - 0) / r, 0),       # node B2
    ]
    sol = sp.solve(eqs, [va1, va2, vb2], dict=True)[0]
    lad = sp.simplify(sol[va1])
    trans = sp.simplify(sol[va2] - sol[vb2])
    return lad, trans, (R1, R2, r)


def main(path):
    rep = json.load(open(path, encoding="utf-8"))

    # ---- benchmark 3 || 5 at 15 V
    b = rep["benchmark"]
    rp = Q(3 * 5, 8)
    record("benchmark R_p", rp, Q(b["R_p_ohm"]["exact"]))
    record("benchmark I1", Q(15, 3), Q(b["I1_A"]))
    record("benchmark I2", Q(15, 5), Q(b["I2_A"]))
    record("benchmark R_s/R_p", Q(8) / rp, Q(b["R_s_over_R_p"]["exact"]))
    record("benchmark series same I voltage", (Q(5) + 3) * 8, Q(b["series_same_I_voltage_V"]["exact"]))

    # ---- busbar cases
    bb = rep["busbar_two_rail"]
    cases = {
        "issue20_r1_3_5_1": (3, 5, 1, 15),
        "matched_control_4_4_1_12V": (4, 4, 1, 12),
        "sense_zero_1_1_1_4V": (1, 1, 1, 4),
        "sense_negative_1_1_2_6V": (1, 1, 2, 6),
        "limit_control_r0_3_5_0_15V": (3, 5, 0, 15),
    }
    for key, (R1, R2, r, V) in cases.items():
        R1, R2, r, V = map(Q, (R1, R2, r, V))
        c = bb[key]
        lad, dia = c["ladder_feed_A1_B1"], c["diagonal_feed_A1_B2"]
        # set the forward drive voltage to V: current = V / driving-point resistance
        _, _, v1 = ring_drive(R1, R2, r, "A1", "B1", Q(1))
        i_lad = V / v1
        pot, cur, vs = ring_drive(R1, R2, r, "A1", "B1", i_lad)
        record(f"{key} ladder I_src", i_lad, Q(lad["I_src_A"]["exact"]))
        record(f"{key} R_lad", vs / i_lad, Q(lad["R_lad_ohm"]["exact"]))
        record(f"{key} R_trans A2B2", (pot["A2"] - pot["B2"]) / i_lad, Q(lad["R_trans_A2B2_ohm"]["exact"]))
        record(f"{key} ladder I1", -cur["R1"], Q(lad["I1_A"]["exact"]))  # R1 edge listed B1->A1
        record(f"{key} ladder I2", cur["R2"], Q(lad["I2_A"]["exact"]))
        record(f"{key} ladder power", vs * i_lad, Q(lad["power_W"]["exact"]))
        joule = sum(res * cur[name] ** 2 for _, _, res, name in ring(R1, R2, r)[1])
        record(f"{key} ladder Joule balance", joule, vs * i_lad)
        pr, _, vsr = ring_drive(R1, R2, r, "A2", "B2", i_lad)
        record(f"{key} R_lad swapped", vsr / i_lad, Q(lad["R_lad_swapped_ohm"]["exact"]))
        record(f"{key} ladder reciprocity", (pr["A1"] - pr["B1"]) / i_lad, (pot["A2"] - pot["B2"]) / i_lad)
        record(f"{key} ladder reciprocal V_src", vsr, Q(lad["reciprocal"]["V_src_V"]["exact"]))
        _, _, v1d = ring_drive(R1, R2, r, "A1", "B2", Q(1))
        i_d = V / v1d
        pd, cd, vd = ring_drive(R1, R2, r, "A1", "B2", i_d)
        record(f"{key} diag I_src", i_d, Q(dia["I_src_A"]["exact"]))
        record(f"{key} R_diag", vd / i_d, Q(dia["R_diag_ohm"]["exact"]))
        record(f"{key} R_sense A2B1", (pd["A2"] - pd["B1"]) / i_d, Q(dia["R_sense_A2B1_ohm"]["exact"]))
        record(f"{key} diag I1", -cd["R1"], Q(dia["I1_A"]["exact"]))
        record(f"{key} diag I2", cd["R2"], Q(dia["I2_A"]["exact"]))
        pdr, _, vdr = ring_drive(R1, R2, r, "A2", "B1", i_d)
        record(f"{key} R_diag swapped", vdr / i_d, Q(dia["R_diag_swapped_ohm"]["exact"]))
        record(f"{key} diag reciprocity", (pdr["A1"] - pdr["B2"]) / i_d, (pd["A2"] - pd["B1"]) / i_d)
        record(f"{key} diag minus mean ladder", vd / i_d - (vs / i_lad + vsr / i_lad) / 2,
               Q(dia["R_diag_minus_mean_ladder_ohm"]["exact"]))
    # N1: rail counted once in ladder path
    neg("N1 ladder with single rail", Q(3) * (5 + 1) / (3 + 5 + 1), Q(21, 10))
    # N2: sign error in sense voltage (V_B1 - V_A2)
    pd, _, _ = ring_drive(Q(3), Q(5), Q(1), "A1", "B2", Q(1))
    neg("N2 sense sign flipped", pd["B1"] - pd["A2"], Q(7, 5))

    # sympy symbolic cross-check of the closed forms over the 576-triple grid
    lad_s, trans_s, (R1s, R2s, rs) = mesh_check(None, None, None)
    D = R1s + R2s + 2 * rs
    record("sympy R_lad closed form", sp.simplify(lad_s - R1s * (R2s + 2 * rs) / D) == 0, True)
    record("sympy R_trans closed form", sp.simplify(trans_s - R1s * R2s / D) == 0, True)
    bad = 0
    for R1, R2, r in itertools.product(range(1, 13), range(1, 13), range(1, 5)):
        R1, R2, r = Q(R1), Q(R2), Q(r)
        d = R1 + R2 + 2 * r
        p, _, v = ring_drive(R1, R2, r, "A1", "B1", Q(1))
        pd, _, vd = ring_drive(R1, R2, r, "A1", "B2", Q(1))
        ok = (v == R1 * (R2 + 2 * r) / d and p["A2"] - p["B2"] == R1 * R2 / d
              and vd == (R1 + r) * (R2 + r) / d and pd["A2"] - pd["B1"] == (R1 * R2 - r * r) / d
              and (p["A2"] - p["B2"]) < R1 * R2 / (R1 + R2) < v)
        bad += not ok
    record("576-triple grid closed forms and bracket", bad, 0)
    record("grid size", 12 * 12 * 4, bb["closed_form_grid_checked"])

    # ---- u16 wraparound
    M = 65536
    uw = rep["u16_product_wraparound"]
    gs = uw["grid_stats"]
    a = np.arange(1, 513, dtype=np.int64)[:, None]
    bgrid = np.arange(1, 513, dtype=np.int64)[None, :]
    prod_ = a * bgrid
    wr = prod_ >= M
    n = prod_ % M
    tot = a + bgrid
    fl = n // tot
    mn = np.minimum(a, bgrid)
    record("grid wrapping ordered", int(wr.sum()), gs["wrapping_ordered_pairs"])
    record("grid wrapping unordered", int((wr & (a <= bgrid)).sum()), gs["wrapping_unordered_pairs"])
    record("grid exact zeros", int((wr & (n == 0)).sum()), gs["zero_wrapped_exact_ordered"])
    record("grid floor zeros", int((wr & (fl == 0)).sum()), gs["zero_wrapped_floor_ordered"])
    record("grid exact violations (n/(a+b) < min/2)", int((wr & (2 * n < mn * tot)).sum()), gs["violates_min_half_exact_ordered"])
    record("grid floor violations", int((wr & (2 * fl < mn)).sum()), gs["violates_min_half_floor_ordered"])
    record("grid max wraps", int((prod_ // M).max()), gs["max_wrap_count_in_grid"])

    # pure u16 partition, all pairs a <= b < M with a + b >= M (brute force)
    part = uw["pure_u16"]["partition"]
    zd = ze = z00 = pos = amin = famin = amax = amax_not_d1 = 0
    for av in range(1, M):
        bmin = max(av, M - av)
        bs = np.arange(bmin, M, dtype=np.int64)
        if bs.size == 0:
            continue
        nn = (av * bs) % M
        dd = av + bs - M
        zero = dd == 0
        if zero.any():  # only b = M - a
            zd += int(av < M - av)
            ze += int(av == M - av)
            z00 += int((nn[zero] == 0).sum())
        nzm = ~zero
        nn, dd, bb_ = nn[nzm], dd[nzm], bs[nzm]
        pos += nn.size
        amin += int((nn > av * dd).sum())
        famin += int((nn // dd > av).sum())
        amax += int((nn > bb_ * dd).sum())
        amax_not_d1 += int(((nn > bb_ * dd) & (dd != 1)).sum())
    record("u16 zero denominators distinct", zd, part["zero_denominator_distinct_unordered"])
    record("u16 zero denominators equal", ze, part["zero_denominator_equal_unordered"])
    record("u16 zero over zero", z00, part["zero_over_zero_unordered"])
    record("u16 positive denominators", pos, part["positive_denominator_unordered"])
    record("u16 exact above min", amin, part["exact_above_min_unordered"])
    record("u16 floor above min", famin, part["floor_above_min_unordered"])
    record("u16 above max", amax, part["above_max_unordered"])
    record("u16 above-max pairs all have a+b = 65537", amax_not_d1, 0)
    w = uw["pure_u16"]
    for key, (x, y) in (("above_min_below_max", (2, 65535)), ("above_both", (363, 65174))):
        nn, dd = (x * y) % M, (x + y) % M
        record(f"u16 witness {key} floor", nn // dd, w[key]["pure_u16_floor_ohm"])
    # N3: modulus 65535 instead of 65536 changes the above-max count on a sample row
    neg("N3 wrong modulus, witness (363,65174)", (363 * 65174) % 65535 // ((363 + 65174) % 65535), w["above_both"]["pure_u16_floor_ohm"])

    # ---- conductance ticks
    cq = rep["conductance_quantization"]["verification_stats"]

    def stats(S, pairs):
        c = dict(pairs_checked=0, g2_zero_pairs=0, exact_ge_R1_pairs=0, exact_gt_R1_pairs=0,
                 floor_ge_R1_pairs=0, floor_gt_R1_pairs=0)
        exc = 0
        for R1, R2 in pairs:
            g1, g2 = S // R1, S // R2
            exact = Q(S, g1 + g2)
            floor_ = S // (g1 + g2)
            c["pairs_checked"] += 1
            c["g2_zero_pairs"] += g2 == 0
            c["exact_ge_R1_pairs"] += exact >= R1
            c["exact_gt_R1_pairs"] += exact > R1
            c["floor_ge_R1_pairs"] += floor_ >= R1
            c["floor_gt_R1_pairs"] += floor_ > R1
            rem = S % R1
            exc += not ((exact >= R1) == (floor_ >= R1) == (R2 > S)
                        and (exact > R1) == (R2 > S and rem > 0)
                        and (floor_ > R1) == (R2 > S and rem >= g1))
        return c, exc

    grid, e1 = stats(1000, ((x, y) for x in range(1, 201) for y in range(x, 1051)))
    for k, v in grid.items():
        record(f"S=1000 grid {k}", v, cq["S_1000_exhaustive_R1_1_200_R2_R1_1050"][k])
    band, e2 = stats(1000, ((x, y) for x in range(1, 1001) for y in sorted({x, 998, 999, 1000, 1001, 1050}) if y >= x))
    for k, v in band.items():
        record(f"S=1000 band {k}", v, cq["S_1000_full_R1_1_1000_boundary_band"][k])
    record("theorem exceptions on archive domains", e1 + e2, 0)
    # wider domain: every S in 1..120, R1 in 1..S, R2 in 1..2S+3
    wide_exc = sum(stats(S, ((x, y) for x in range(1, S + 1) for y in range(1, 2 * S + 4)))[1] for S in range(1, 121))
    record("theorem exceptions S=1..120, R2<=2S+3", wide_exc, 0)

    # N4: weaker (wrong) theorem 'floor > R1 iff R2 > S and rem > 0' must fail somewhere
    wrong = 0
    for x in range(1, 201):
        for y in (1001, 1050):
            g1 = 1000 // x
            wrong += (1000 // (g1 + 1000 // y) > x) != (y > 1000 and 1000 % x > 0)
    neg("N4 wrong floor criterion exceptions", wrong, 0)
    # N5: compare exact '>=' using floats with truncation (int(S/R)) is same here; use g = round instead
    rnd_exc = 0
    for x in range(1, 201):
        for y in range(1001, 1051):
            g1, g2 = round(1000 / x), round(1000 / y)
            rnd_exc += (Q(1000, g1 + g2) >= x) != (y > 1000)
    neg("N5 rounded ticks break the >= criterion", rnd_exc, 0)


    # ---------------- claims stated only in the record text (legacy-e23995943d8a draft.artifact)
    record("text series 15 V current", Q(15) / (3 + 5), Q(15, 8))
    record("text a/2 <= R_p < a, equality iff R1=R2 on [1..60]^2",
           int(all((Q(min(x, y), 2) <= Q(x * y, x + y) < min(x, y)) and ((Q(min(x, y), 2) == Q(x * y, x + y)) == (x == y))
                   for x in range(1, 61) for y in range(1, 61))), 1)
    # open port: R2 removed -> V_A2B2 / I = R1 ; with R2: R2 carries R1/D of the source current
    _, c1, _ = ring_drive(Q(3), Q(5), Q(1), "A1", "B1", Q(1))
    record("text R2 share of source current", c1["R2"], Q(3, 10))
    # R2 removed: approximate by a very large R2 and confirm the transfer tends to R1 = 3
    big = Q(10**12)
    pb, _, _ = ring_drive(Q(3), big, Q(1), "A1", "B1", Q(1))
    record("text open-port Z21 limit (R2=1e12) within 1e-10 of 3", int(abs((pb["A2"] - pb["B2"]) - 3) < Q(1, 10**10)), 1)
    # matched control 4,4,r=1,12 V
    for drive, want in ((("A1", "B1"), (Q(3), Q(2))), (("A1", "B2"), (Q(12, 5), Q(12, 5)))):
        _, _, v1 = ring_drive(Q(4), Q(4), Q(1), *drive, Q(1))
        _, cc_, _ = ring_drive(Q(4), Q(4), Q(1), *drive, Q(12) / v1)
        record(f"text matched control currents {drive}", [abs(cc_["R1"]), abs(cc_["R2"])], list(want))
    # sign change: R1=R2=1, 4 A drive
    p, cc_, v = ring_drive(Q(1), Q(1), Q(1), "A1", "B2", Q(4))
    record("text sense zero at r=1", p["A2"] - p["B1"], 0)
    p, cc_, v = ring_drive(Q(1), Q(1), Q(2), "A1", "B2", Q(4))
    record("text sense -2 V at r=2", p["A2"] - p["B1"], -2)
    record("text transfer -1/2 at r=2", (p["A2"] - p["B1"]) / 4, Q(-1, 2))
    record("text input 3/2 at r=2", v / 4, Q(3, 2))
    record("text dissipation 24 W", v * 4, 24)
    # wrap table
    def wide(x, y):
        return Q((x * y) % M, x + y)
    def pure(x, y):
        dd = (x + y) % M
        return None if dd == 0 else Q((x * y) % M, dd)
    record("text (256,256) wide", wide(256, 256), 0)
    record("text (300,300) wide", wide(300, 300), Q(3058, 75))
    record("text (300,300) residue", (300 * 300) % M, 24464)
    record("text (300,300) floor", (300 * 300) % M // 600, 40)
    record("text (1,65535) wide", wide(1, 65535), Q(65535, 65536))
    record("text (1,65535) pure d=0 and n", [(1 + 65535) % M, (1 * 65535) % M], [0, 65535])
    record("text (32768,32768) n and d", [(32768 * 32768) % M, (2 * 32768) % M], [0, 0])
    record("text (2,65535) wide", wide(2, 65535), Q(65534, 65537))
    record("text (2,65535) pure", pure(2, 65535), 65534)
    record("text (363,65174) wide", wide(363, 65174), Q(65202, 65537))
    record("text (363,65174) pure", pure(363, 65174), 65202)
    record("text (363,65174) true", Q(363 * 65174, 363 + 65174), Q(23658162, 65537))
    record("text (65535,65535) wide", wide(65535, 65535), Q(1, 131070))
    record("text (65535,65535) pure", pure(65535, 65535), Q(1, 65534))
    record("text (3,21846) wide", wide(3, 21846), Q(2, 21849))
    first_wrap = {x: next(y for y in range(x, M) if x * y >= M) for x in (2, 3)}
    record("text first wrap a=2", first_wrap[2], 32768)
    record("text first wrap a=3", first_wrap[3], 21846)
    record("text smallest a with wrap (a<=b<M)", next(x for x in range(1, M) if x * (M - 1) >= M), 2)
    record("text first above-both in increasing a", next(x for x in range(2, 32769) if pure(x, 65537 - x) > 65537 - x), 363)
    z00 = [x for x in range(1, 32769) if (x * (M - x)) % M == 0]
    record("text 0/0 pairs are 256 | a", int(all(x % 256 == 0 for x in z00)), 1)
    record("text 0/0 distinct pairs", sum(x < M - x for x in z00), 127)
    # pairs settled by the a*d >= M bound
    bound = sum(max(0, (x - 1) - max(max(1, 2 * x - M), -(-M // x)) + 1) for x in range(1, M))
    record("text pairs settled by bound", bound, 1073373472)
    record("text pairs compared directly", pos - bound, 335584)
    # conductance table
    def tick(r1_, r2_, S):
        g1_, g2_ = S // r1_, S // r2_
        return g1_, S % r1_, Q(S, g1_ + g2_), S // (g1_ + g2_)
    record("text R1=250 row", list(tick(250, 1001, 1000)), [4, 0, Q(250), 250])
    record("text R1=38 row", list(tick(38, 1001, 1000)), [26, 12, Q(500, 13), 38])
    record("text R1=39 row", list(tick(39, 1001, 1000)), [25, 25, Q(40), 40])
    record("text R1=300,R2=1000", tick(300, 1000, 1000)[2], 250)
    record("text R1=300,R2=1001", list(tick(300, 1001, 1000)[2:]), [Q(1000, 3), 333])
    record("text true 300||1001", Q(300 * 1001, 1301), Q(300300, 1301))
    record("text divisors of 1000 in 1..200", sum(1000 % x == 0 for x in range(1, 201)), 13)
    record("text drops of 1000//x for x=1..200", sum(1000 // x > 1000 // (x + 1) for x in range(1, 201)), 58)
    record("text hidden increases 9350-7100", 9350 - 7100, 2250)
    record("text (120,360) S=1000", list(tick(120, 360, 1000)[2:]), [Q(100), 100])
    record("text (1000,65536) S=65536", tick(1000, 65536, 65536)[2], Q(32768, 33))
    record("text (1000,65537) S=65536", list(tick(1000, 65537, 65536)[2:]), [Q(65536, 65), 1008])
    record("text (10,65537) S=65536", list(tick(10, 65537, 65536)[2:]), [Q(65536, 6553), 10])
    record("text (1,1000) S=1000", list(tick(1, 1000, 1000)[2:]), [Q(1000, 1001), 0])
    record("text (1001,1001) zero ticks", [1000 // 1001, 1000 // 1001], [0, 0])
    # revision note: 14 boundary pairs at S=65536
    pairs = [(x, y) for x in (1, 10, 100, 1000, 65536) for y in (65535, 65536, 65537) if y >= x]
    record("text 14 boundary pairs", len(pairs), 14)
    record("text R2 outside u16", sum(y > 65535 for _, y in pairs), 10)
    U32 = 2**32 - 1
    record("text pairs with product > u32", sorted(p_ for p_ in pairs if p_[0] * p_[1] > U32), [(65536, 65536), (65536, 65537)])
    record("text named examples fit u32", int(all(x * y <= U32 for x, y in ((1000, 65536), (1000, 65537), (10, 65537)))), 1)

    ok = all(r[3] for r in results)
    for r in results:
        print(("OK  " if r[3] else "FAIL"), r[0], "|", r[1], "|", r[2])
    print("checks", len(results), "all_ok", ok)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
