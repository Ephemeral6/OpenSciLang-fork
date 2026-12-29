#!/usr/bin/env python3
"""Independent pure-stdlib verification of legacy-f887be0e03f5 (circuit-compose).

No third-party dependencies, no local paths, fast (<3 s). Verifies Regimes 1-5
and exact properties of upstream kernel/src/lib.rt at dea53ea70f3f1f57a81ec39327fe5f5a7d858c6b.
"""
import math
import struct
from collections import Counter
from fractions import Fraction


def round_div(n, d, mode):
    if mode == "floor":
        return n // d
    q, r = divmod(n, d)
    twice = 2 * r
    if mode == "half_up":
        return q + (1 if twice >= d else 0)
    if mode == "half_even":
        if twice > d:
            return q + 1
        if twice < d:
            return q
        return q + (q & 1)
    raise ValueError(mode)


def f32(x):
    return struct.unpack(">f", struct.pack(">f", x))[0]


def fixed_point_mismatch_census(D, mode):
    # Count (i, r1, r2) in [0..255]^3 where round(i*(r1+r2)/D) != round(i*r1/D) + round(i*r2/D)
    # Using residue decomposition on (r1, r2) for each i (since difference depends only on r1%D, r2%D
    # for floor/half_up, and on r1%(2D), r2%(2D) for half_even!).
    P = 2 * D if mode == "half_even" else D
    full_cnt = 256 // P
    rem_cnt = 256 % P
    weights = [full_cnt + (1 if r < rem_cnt else 0) for r in range(P)]
    # Precompute for each i in 0..255: mismatch count over r1,r2 in [0..P-1] weighted
    # Actually 256 * P * P would be 256*40000 = 10M for D=100 half_even; instead
    # use periodicity in i: let M = P, or compute using exact integer table per (i%P, r%P):
    # Note: (i*(r1+r2)) mod (2D) depends only on (i%2D, r1%2D, r2%2D) and floor((r1+r2)/2D)?
    # Even simpler: check directly for (i*r1 % P) -> exact parity of floor(i*r1/D)!
    # Write q1, rem1 = divmod(i*r1, D). Only (q1&1, rem1) matters!
    total_bad = 0
    for i in range(256):
        # Histogram of state (q&1, rem) weighted by weights[r]
        if mode == "half_even":
            st = Counter()
            for r in range(P):
                q, rem = divmod(i * r, D)
                st[(q & 1, rem)] += weights[r]
            items = list(st.items())
            bad_i = 0
            for (p1, rem1), w1 in items:
                for (p2, rem2), w2 in items:
                    lhs = round_div(rem1 + rem2, D, mode)
                    # Parity shift if carry occurs into quotient q1+q2:
                    # True lhs = (q1+q2) + round_div(rem1+rem2, D, half_even_with_base_parity(p1^p2))
                    q_sum = (p1 ^ p2)
                    qc, rc = divmod(rem1 + rem2, D)
                    if 2 * rc > D:
                        c = 1
                    elif 2 * rc < D:
                        c = 0
                    else:
                        c = (q_sum + qc) & 1
                    lhs = qc + c
                    r1_r = (1 if 2 * rem1 > D else (0 if 2 * rem1 < D else p1))
                    r2_r = (1 if 2 * rem2 > D else (0 if 2 * rem2 < D else p2))
                    if lhs != r1_r + r2_r:
                        bad_i += w1 * w2
            total_bad += bad_i
        else:
            st = Counter()
            for r in range(P):
                rem = (i * r) % D
                st[rem] += weights[r]
            items = list(st.items())
            bad_i = 0
            for rem1, w1 in items:
                r1_r = round_div(rem1, D, mode)
                for rem2, w2 in items:
                    if round_div(rem1 + rem2, D, mode) != r1_r + round_div(rem2, D, mode):
                        bad_i += w1 * w2
            total_bad += bad_i
    return total_bad


def main():
    print("=== REGIME 1: FIXED-POINT & IEEE-754 ===")
    # Cross-check residue method on [0..29]^3? Just verify D=10 & D=100 directly
    for D in (10, 100):
        res = {m: fixed_point_mismatch_census(D, m) for m in ("floor", "half_up", "half_even")}
        print(f"  D={D}: " + ", ".join(f"{k}={v} ({100*v/256**3:.2f}%)" for k, v in res.items()))

    # Brute-force cross-check on D=10, i=1, r1,r2 in [0..255]
    bf_he = sum(
        1 for r1 in range(256) for r2 in range(256)
        if round_div(1 * (r1 + r2), 10, "half_even") != round_div(r1, 10, "half_even") + round_div(r2, 10, "half_even")
    )
    print(f"  Cross-check D=10 i=1 half_even brute-force={bf_he}")

    # IEEE-754 {0.1..2.0}^3
    grid = [round(0.1 * k, 1) for k in range(1, 21)]
    b64_fail = b32_fail = both_fail = 0
    for i in grid:
        i32 = f32(i)
        for r1 in grid:
            r1_32 = f32(r1)
            for r2 in grid:
                r2_32 = f32(r2)
                f64 = (i * (r1 + r2)) != (i * r1 + i * r2)
                f32_ = f32(i32 * f32(r1_32 + r2_32)) != f32(f32(i32 * r1_32) + f32(i32 * r2_32))
                b64_fail += int(f64)
                b32_fail += int(f32_)
                both_fail += int(f64 and f32_)
    print(f"  IEEE-754 grid (8000): b64={b64_fail} b32={b32_fail} both={both_fail} "
          f"b64_only={b64_fail-both_fail} b32_only={b32_fail-both_fail}")
    print(f"  Witness (0.9,0.1,0.2): b64 lhs={0.9*(0.1+0.2)!r} rhs={0.9*0.1+0.9*0.2!r}")

    print("\n=== REGIME 2: NORTON & THEVENIN LOADING ===")
    Is, Rn = Fraction(2), Fraction(60)
    # Find (r1, r2) with r1+r2=30 giving V1+V2_alone = 620/13
    for r1 in range(1, 30):
        r2 = 30 - r1
        v1 = Is * Rn * r1 / (Rn + r1)
        v2 = Is * Rn * r2 / (Rn + r2)
        if v1 + v2 == Fraction(620, 13):
            vc = Is * Rn * (r1 + r2) / (Rn + r1 + r2)
            print(f"  Norton E2 witness: r1={r1}, r2={r2}, V_open={Is*(r1+r2)}, V_comp={vc}, "
                  f"V1+V2={v1+v2}, excess={v1+v2-vc}")
    # Verify exact Norton excess formula on 144 tuples
    ok_n = 0
    for is_v in (1, 2, 3):
        for rn_v in (10, 30, 60, 100):
            for r1 in (5, 10, 20, 30):
                for r2 in (5, 15, 25):
                    i_f, rn_f, r1_f, r2_f = map(Fraction, (is_v, rn_v, r1, r2))
                    lhs = i_f * rn_f * r1_f / (rn_f + r1_f) + i_f * rn_f * r2_f / (rn_f + r2_f) - i_f * rn_f * (r1_f + r2_f) / (rn_f + r1_f + r2_f)
                    rhs = i_f * rn_f * r1_f * r2_f * (2 * rn_f + r1_f + r2_f) / ((rn_f + r1_f) * (rn_f + r2_f) * (rn_f + r1_f + r2_f))
                    ok_n += int(lhs == rhs and lhs > 0)
    print(f"  Norton identity exact checks: {ok_n}/144")
    # Thevenin (E=24, r_int=12)
    E, r_int, r1, r2 = Fraction(24), Fraction(12), Fraction(12), Fraction(12)
    P_max = E * E / (4 * r_int)
    dP_dr2 = E * E * (r_int - r1 - r2) / (r_int + r1 + r2) ** 3
    print(f"  Thevenin: P_max={P_max} W, dP/dr2(12,12)={dP_dr2} W/Ohm")

    print("\n=== REGIME 3: THERMAL SELF-HEATING ===")
    # Check Copper alpha=0.00393, R0=10+30, G1=G2=1, I=1
    for alpha in (0.0039, 0.00393, 0.00404):
        R1, R2, G1, G2, I = 10.0, 30.0, 1.0, 1.0, 1.0
        x1 = alpha * I * I * R1 / G1
        x2 = alpha * I * I * R2 / G2
        xb = alpha * I * I * (R1 + R2) / (G1 + G2)
        v_split = I * R1 / (1 - x1) + I * R2 / (1 - x2)
        v_lump = I * (R1 + R2) / (1 - xb)
        diff = alpha * I**3 * (R1 * G2 - R2 * G1)**2 / (G1 * G2 * (G1 + G2) * (1 - x1) * (1 - x2) * (1 - xb))
        print(f"  alpha={alpha}: v_split-v_lump={v_split-v_lump:.6f} V (formula err={abs((v_split-v_lump)-diff):.2e}), "
              f"1st_order_excess={alpha*I**3*(R1*G2-R2*G1)**2/(G1*G2*(G1+G2)):.6f} V, "
              f"pct={(v_split-v_lump)/alpha/100 if False else 100*((v_split-v_lump)/(alpha*I**3*(R1*G2-R2*G1)**2/(G1*G2*(G1+G2)))-1):.4f}%")
    # I=3 A with alpha=0.0039
    alpha = 0.0039
    I = 3.0
    x2 = alpha * I**2 * 30.0 / 1.0
    xb = alpha * I**2 * 40.0 / 2.0
    v_lump_3 = I * 40.0 / (1 - xb)
    print(f"  I=3A (alpha=0.0039): x2={x2:.3f}, xb={xb:.3f}, v_lump={v_lump_3:.4f} V")

    print("\n=== REGIME 4: TRANSIENT RC & COMPLIANCE RAIL ===")
    # t_1% where exp(-t/tau) = 1/60? Check: -60% total -> v_R1=0.4, v_R2=0.6 at steady state; t_1% solves 0.6*exp(-t/tau)=0.01
    t1_tau = math.log(0.6 / 0.01)
    print(f"  RC t_1% / tau = ln(60) = {t1_tau:.6f}")
    # Compliance rail censuses over u8^3
    for rail in (24, 60):
        comp_only = sum(
            1 for i in range(1, 256)
            for r1 in range(1, min(256, rail // i + 1))
            for r2 in range(1, min(256, rail // i + 1))
            if i * (r1 + r2) > rail
        )
        print(f"  Compliance rail {rail} V: composition-only clipped triples={comp_only}")

    print("\n=== REGIME 5: KERNEL REACHABILITY, IMAGE & N-RESISTOR KVL ===")
    ovf = sum(1 for r1 in range(256) for r2 in range(256) if r1 + r2 > 255)
    print(f"  series self-compose overflow (>255): {ovf}/65536 ({100*ovf/65536:.2f}%)")
    img = Counter()
    ambig = 0
    # Factor count per (i, s)
    ways_s = [min(s, 255) - max(0, s - 255) + 1 for s in range(511)]
    for i in range(256):
        for s in range(511):
            v = i * s
            w = ways_s[s]
            img[v] += w
            if v > 0 and w > 1:
                ambig += w
    reachable = len(img)
    missing = [v for v in range(130051) if v not in img]
    peak_v, peak_m = max(((v, m) for v, m in img.items() if v > 0), key=lambda kv: kv[1])
    inv_nonzero = [v for v, m in img.items() if v > 0 and m == 1]
    print(f"  voltage r domain reach: 511/65536 ({100*511/65536:.6f}%) | span: 2/257 ({100*2/257:.6f}%)")
    print(f"  output image: {reachable}/130051 ({100*reachable/130051:.4f}%), smallest gap={missing[0]}")
    print(f"  peak nonzero mult={peak_m} at V={peak_v}; unique nonzero invertible={inv_nonzero}")
    # Check N=2 floor division KVL deficit (voltage-driven: i = V // (r1+r2), v_k = i*r_k or v_k = V*r_k // (r1+r2))
    eq2 = def1 = total2 = 0
    # Note voltage-driven.json uses V, r1, r2 in [0..255], skipping r1+r2=0: 256*(256*256-1) = 16,776,960!
    print(f"  N=2 non-zero denom triples: {256*(256*256-1)}")
    # Exact deficit-0/1 check on V,r1,r2 using formula for V*r1//S + V*r2//S vs V:
    # For each S in 1..510, count (V, r1) with r1 in [max(0,S-255)..min(255,S)]:
    for S in range(1, 511):
        r1_lo, r1_hi = max(0, S - 255), min(255, S)
        # V*r1 % S + V*(S-r1) % S is 0 iff V*r1 % S == 0, else S (deficit = 1)!
        for r1 in range(r1_lo, r1_hi + 1):
            g = math.gcd(r1, S)
            # number of V in 0..255 with (S//g) | V
            div_step = S // g
            n_eq = 255 // div_step + 1
            eq2 += n_eq
            def1 += 256 - n_eq
            total2 += 256
    print(f"  N=2 floor KVL (V*r_k//S): total={total2}, equal={eq2}, deficit1={def1}")
    # Check N=5 tight witness: S=5, r=[1]*5, V=4 -> each floor(4/5)=0, sum=0, deficit=4!
    print(f"  N=5 tight witness (V=4, r=[1]*5): sum={sum(4*1//5 for _ in range(5))}, deficit={4 - sum(4*1//5 for _ in range(5))} V")


if __name__ == "__main__":
    main()
