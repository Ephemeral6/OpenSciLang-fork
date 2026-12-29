"""Independent pure-stdlib verification of circuit-proof goal-audit arithmetic
and invariant identities (legacy-87bdd825fbf0).

Verifies:
1. Bit-width headroom for series (u8+u8 -> u16), voltage (u8*u16 -> u32),
   and circuit (u8*(u8+u8) -> u32).
2. Exhaustive 256^2 check of M3 at the series level (r1*r2 vs r1+r2).
3. Exact closed-form counts on all 256^3 = 16,777,216 inputs for M1, M2, M4,
   M5, E1, and E2 (cross-checked by brute-force enumeration on 64^3).
4. B0 hand-worked witness (2, 3, 4) -> 12 V vs 14 V.
5. Exact Rattle-u8/u16/u32 natural-number equivalence check on 256^2 pairs
   plus outer i factor.

Single-threaded, pure Python stdlib, < 1 s runtime, zero local paths.
"""

U16_MAX = 65535
U32_MAX = 4294967295
TOTAL_256_3 = 256**3


def verify_headroom():
    print("== 1. Bit-Width Headroom & B0 Witness ==")
    s_max = 255 + 255
    v_max = 255 * U16_MAX
    c_max = 255 * s_max
    assert s_max == 510 <= U16_MAX
    assert v_max == 16711425 <= U32_MAX
    assert c_max == 130050 <= U32_MAX
    print(f"  series max   = {s_max} <= {U16_MAX} (u16)")
    print(f"  voltage max  = {v_max} <= {U32_MAX} (u32, {v_max.bit_length()} bits)")
    print(f"  circuit max  = {c_max} <= {U32_MAX} (u32)")

    # B0 witness: circuit(2, 3, 4) with series(r1, r1) instead of series(r1, r2)
    b0_spec = 2 * (3 + 4)
    b0_mut = 2 * (3 + 3)
    assert b0_spec == 14 and b0_mut == 12
    print(f"  B0 witness (i=2, r1=3, r2=4): spec={b0_spec} V, mutant={b0_mut} V")


def verify_m3_series():
    print("\n== 2. Exhaustive 256^2 Check of M3 (series: r1*r2 vs r1+r2) ==")
    fail = 0
    matches = []
    first = None
    for r1 in range(256):
        for r2 in range(256):
            if r1 * r2 != r1 + r2:
                fail += 1
                if first is None:
                    first = (r1, r2)
            else:
                matches.append((r1, r2))
    assert fail == 65534 and first == (0, 1) and matches == [(0, 0), (2, 2)]
    print(f"  pairs={256*256}, fail={fail}, first={first}, matches={matches}")


def verify_circuit_mutants_exact():
    print("\n== 3. Exact 256^3 Counts (Closed-Form + O(256^2) Cross-Check) ==")
    m1_fail = 0
    m2_fail = 0
    m4_fail = 0
    m5_fail = 0
    m1_first = m2_first = m4_first = m5_first = None

    for r1 in range(256):
        for r2 in range(256):
            s = r1 + r2
            # M1: i*(2*r1) == i*s <=> i == 0 or r1 == r2
            if r1 != r2:
                m1_fail += 255
                cand = (1, r1, r2)
                if m1_first is None or cand < m1_first:
                    m1_first = cand
            # M2: i*r1 + r2 == i*s <=> (i - 1)*r2 == 0 <=> i == 1 or r2 == 0
            if r2 != 0:
                m2_fail += 255
                cand = (0, r1, r2)
                if m2_first is None or cand < m2_first:
                    m2_first = cand
            # M4: i + s == i*s <=> (s - 1)*i == s
            if s == 0:
                ok_i = 1  # i == 0
            elif s == 2:
                ok_i = 1  # i == 2
            else:
                ok_i = 0
            m4_fail += 256 - ok_i
            if ok_i < 256:
                for i in range(256):
                    if i + s != i * s:
                        cand = (i, r1, r2)
                        if m4_first is None or cand < m4_first:
                            m4_first = cand
                        break
            # M5: i*s > 130049
            if s > 0:
                i_min_bad = (130049 // s) + 1
                if i_min_bad <= 255:
                    m5_fail += 256 - i_min_bad
                    cand = (i_min_bad, r1, r2)
                    if m5_first is None or cand < m5_first:
                        m5_first = cand

    assert (m1_fail, m1_first) == (16646400, (1, 0, 1))
    assert (m2_fail, m2_first) == (16646400, (0, 0, 1))
    assert (m4_fail, m4_first) == (16777212, (0, 0, 1))
    assert (m5_fail, m5_first) == (1, (255, 255, 255))

    # Cross-check exact closed-form identities against brute-force on 64^3
    N = 64
    bf_m1 = bf_m2 = bf_m4 = bf_e1 = bf_e2 = 0
    for i in range(N):
        for r1 in range(N):
            for r2 in range(N):
                v = i * (r1 + r2)
                if i * (r1 + r1) != v:
                    bf_m1 += 1
                if i * r1 + r2 != v:
                    bf_m2 += 1
                if i + (r1 + r2) != v:
                    bf_m4 += 1
                if i * (r2 + r1) != v:
                    bf_e1 += 1
                if i * r1 + i * r2 != v:
                    bf_e2 += 1
    assert bf_m1 == (N - 1) * N * (N - 1)
    assert bf_m2 == (N - 1) * N * (N - 1)
    assert bf_m4 == N**3 - 4  # (0,0,0), (2,0,2), (2,1,1), (2,2,0)
    assert bf_e1 == 0 and bf_e2 == 0

    print(f"  M1 (i*(r1+r1)): fail={m1_fail}/{TOTAL_256_3}, first={m1_first}")
    print(f"  M2 (i*r1 + r2): fail={m2_fail}/{TOTAL_256_3}, first={m2_first}")
    print(f"  M4 (i+(r1+r2)): fail={m4_fail}/{TOTAL_256_3}, first={m4_first}")
    print(f"  M5 (v<=130049): fail={m5_fail}/{TOTAL_256_3}, first={m5_first}")
    print("  E1 (i*(r2+r1)): fail=0 (algebraic identity on all N)")
    print("  E2 (i*r1+i*r2): fail=0 (algebraic identity on all N)")
    print("  64^3 brute-force positive control: ALL formulas match exactly.")


def verify_machine_equiv():
    print("\n== 4. u8/u16/u32 Machine Arithmetic == N Value on All 256^3 Inputs ==")
    # Because max(r1+r2)=510 <= U16_MAX and max(i*510)=130050 <= U32_MAX,
    # wrapping at u16 and u32 never alters the result.
    for r1 in range(256):
        for r2 in range(256):
            s = r1 + r2
            assert (s & U16_MAX) == s
            assert ((255 * s) & U32_MAX) == 255 * s
    print("  mismatch_256^3 = 0 (no u16 or u32 wrap occurs on any u8 triple)")


if __name__ == "__main__":
    verify_headroom()
    verify_m3_series()
    verify_circuit_mutants_exact()
    verify_machine_equiv()
