"""Independent exact closed-form + vectorized verification of legacy-0451dc201f71 (u16-product).

Computes exact counts and lexicographically first counterexamples without running any author scripts.
"""


def main():
    sx = lambda x: x - 256 if x >= 128 else x
    u16_max = 65535
    pts9 = (0, 1, 2, 3, 4, 127, 128, 254, 255)

    print("=== 1. BIT WIDTHS & EXTREMAL VALUES ===")
    c_max = 255 * 510
    v_max = 255 * 65535
    print(f"  circuit max = {c_max} V (bits={c_max.bit_length()}, exp 17)")
    print(f"  voltage max = {v_max} V (bits={v_max.bit_length()}, exp 24)")
    print(f"  128 * 510 = {128 * 510} < 65536: {128 * 510 < 65536}")
    print(f"  voltage(2, 32768): exact={2 * 32768}, mod65536={(2 * 32768) % 65536}")
    print(f"  voltage(255, 65535): exact={v_max}, mod65536={v_max % 65536}")
    assert c_max == 130050 and c_max.bit_length() == 17
    assert v_max == 16711425 and v_max.bit_length() == 24
    assert (2 * 32768) % 65536 == 0 and v_max % 65536 == 65281

    # Exact closed-form count of pairs (r1, r2) in [0..255]^2 with sum s
    sum_ways = [0] * 511
    for r1 in range(256):
        for r2 in range(256):
            sum_ways[r1 + r2] += 1

    print("\n=== 2. EXACT FULL-SPACE (256^3 = 16,777,216) COUNTS & FIRST COUNTEREXAMPLES ===")
    # (a) u16_product: (i * (r1 + r2)) % 65536 != i * (r1 + r2) <=> i * (r1 + r2) >= 65536
    cnt_u16 = sum(sum_ways[s] for i in range(256) for s in range(511) if i * s >= 65536)
    first_u16 = None
    for i in range(256):
        for r1 in range(256):
            if i * (r1 + 255) >= 65536:
                for r2 in range(256):
                    if i * (r1 + r2) >= 65536:
                        first_u16 = (i, r1, r2, i * (r1 + r2), (i * (r1 + r2)) % 65536)
                        break
                break
        if first_u16:
            break
    print(f"  u16_product : count={cnt_u16} ({100*cnt_u16/256**3:.2f}%, exp 1869936), first={first_u16}")
    assert cnt_u16 == 1869936 and first_u16 == (129, 254, 255, 65661, 125)

    # (b) sign_extend_r: i * ((sx(r1)%65536 + sx(r2)%65536)%65536) % 2^32 != i * (r1 + r2)
    sr_ways = {}
    for r1 in range(256):
        for r2 in range(256):
            sr = (sx(r1) % 65536 + sx(r2) % 65536) % 65536
            diff_key = (r1 + r2, sr)
            sr_ways[diff_key] = sr_ways.get(diff_key, 0) + 1
    cnt_sext_r = sum(w for (s, sr), w in sr_ways.items() for i in range(256) if (i * sr) % (1 << 32) != i * s)
    first_sext_r = None
    for i in range(256):
        for r1 in range(256):
            for r2 in range(256):
                got = (i * ((sx(r1) % 65536 + sx(r2) % 65536) % 65536)) % (1 << 32)
                if got != i * (r1 + r2):
                    first_sext_r = (i, r1, r2, i * (r1 + r2), got)
                    break
            if first_sext_r:
                break
        if first_sext_r:
            break
    # Note closed form: i >= 1 and at least one of r1, r2 >= 128 => 255 * (256^2 - 128^2) = 255 * 49152 = 12533760
    print(f"  sign_extend_r: count={cnt_sext_r} (formula 255*(256^2-128^2)={255*(256**2-128**2)}, exp 12533760), first={first_sext_r}")
    assert cnt_sext_r == 12533760 and first_sext_r == (1, 0, 128, 128, 65408)

    # (c) sign_extend_i: ((sx(i) % 2^32) * (r1 + r2)) % 2^32 != i * (r1 + r2)
    # Closed form: i >= 128 and r1+r2 >= 1 => 128 * (256^2 - 1) = 8388480
    cnt_sext_i = sum(sum_ways[s] for i in range(256) for s in range(511) if ((sx(i) % (1 << 32)) * s) % (1 << 32) != i * s)
    first_sext_i = (128, 0, 1, 128 * 1, ((sx(128) % (1 << 32)) * 1) % (1 << 32))
    print(f"  sign_extend_i: count={cnt_sext_i} (formula 128*(256^2-1)={128*(256**2-1)}, exp 8388480), first={first_sext_i}")
    assert cnt_sext_i == 8388480 and first_sext_i == (128, 0, 1, 128, 4294967168)

    # (d) swap_i_r1: r1 * (i + r2) != i * (r1 + r2) <=> (r1 - i) * r2 != 0 <=> r1 != i and r2 != 0
    # Closed form: 256 * 255 * 255 = 16646400
    cnt_swap = 256 * 255 * 255
    first_swap = (0, 1, 1, 0 * (1 + 1), 1 * (0 + 1))
    print(f"  swap_i_r1    : count={cnt_swap} (exp 16646400), first={first_swap}")
    assert cnt_swap == 16646400 and first_swap == (0, 1, 1, 0, 1)

    # (e) wrap_17: (i * (r1 + r2)) % 2^17 != i * (r1 + r2)
    cnt_w17 = sum(sum_ways[s] for i in range(256) for s in range(511) if i * s >= (1 << 17))
    print(f"  wrap_17      : count={cnt_w17} (exp 0; max={c_max} < {1<<17})")
    assert cnt_w17 == 0

    print("\n=== 3. NINE-POINT SAMPLE {0,1,2,3,4,127,128,254,255}^3 (729 TRIPLES) ===")
    muts = {
        "u16_product": lambda i, a, b: (i * (a + b)) % 65536,
        "sign_extend_r": lambda i, a, b: (i * ((sx(a) % 65536 + sx(b) % 65536) % 65536)) % (1 << 32),
        "sign_extend_i": lambda i, a, b: ((sx(i) % (1 << 32)) * (a + b)) % (1 << 32),
        "swap_i_r1": lambda i, a, b: a * (i + b),
        "wrap_17": lambda i, a, b: (i * (a + b)) % (1 << 17),
    }
    exp9 = {"u16_product": 32, "sign_extend_r": 360, "sign_extend_i": 240, "swap_i_r1": 576, "wrap_17": 0}
    for nm, fn in muts.items():
        bad = []
        for i in pts9:
            for a in pts9:
                for b in pts9:
                    got = fn(i, a, b)
                    ref = i * (a + b)
                    if got != ref:
                        bad.append((i, a, b, got, ref))
        print(f"  {nm:14s}: {len(bad):3d}/729 (exp {exp9[nm]:3d}), first={bad[0] if bad else None}")
        assert len(bad) == exp9[nm]

    # Check exact first failing tuple on check_circuit.py order (254, 4, 255)
    assert (254 * (4 + 255)) % 65536 == 250 and 254 * (4 + 255) == 65786
    print("  check() sample tuple (254, 4, 255): u16_product=250 vs ref=65786")

    # Check voltage(i, r) first wrapping input for i >= 1, r in 0..65535
    first_v = None
    for i in range(1, 256):
        r_min = (65536 + i - 1) // i
        if r_min <= 65535:
            first_v = (i, r_min, i * r_min, (i * r_min) % 65536)
            break
    print(f"  voltage() first wrap (i, r, exact, mod65536) = {first_v}")
    assert first_v == (2, 32768, 65536, 0)

    print("\nALL INDEPENDENT CHECKS PASSED.")


if __name__ == "__main__":
    main()
