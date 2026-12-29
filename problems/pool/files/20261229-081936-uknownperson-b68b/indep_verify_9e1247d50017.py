import time
from fractions import Fraction as F


def nodal_shunt_solve(i_tot, r1, r2, rs):
    # Independent KCL/KVL nodal formulation: V1 = node between source and r1, V2 = node between r1 and r2||rs
    # (V2)/r2 + (V2)/rs = i_tot  (for rs > 0); rs == 0 shorts V2 = 0
    if rs == 0:
        v2 = F(0)
        i_r2 = F(0)
        i_rs = i_tot
    else:
        g_par = F(1, r2) + F(1, rs)
        v2 = i_tot / g_par
        i_r2 = v2 / r2
        i_rs = v2 / rs
    v1 = v2 + i_tot * r1
    r_eq = v1 / i_tot if i_tot != 0 else None
    assert i_r2 + i_rs == i_tot
    return r_eq, v1, i_tot * r1, v2, i_r2, i_rs


def main():
    t0 = time.perf_counter()
    print("=== 1. Series model vs shunt (rs=36) vs short (rs=0) via independent KCL/KVL ===")
    i, r1, r2 = F(2), F(12), F(18)
    print(f"  series(12,18): R={r1+r2} Ohm, V={i*(r1+r2)} V, Vr1={i*r1} V, Vr2={i*r2} V")

    req_s, v_s, vr1_s, vr2_s, ir2_s, irs_s = nodal_shunt_solve(i, r1, r2, F(36))
    assert (req_s, v_s, vr1_s, vr2_s, ir2_s, irs_s) == (24, 48, 24, 24, F(4, 3), F(2, 3))
    print(f"  shunt(rs=36) : R_eq={req_s} Ohm, V={v_s} V, Vr1={vr1_s} V, Vr2={vr2_s} V, Ir2={ir2_s} A, Is={irs_s} A")

    req_0, v_0, vr1_0, vr2_0, ir2_0, irs_0 = nodal_shunt_solve(i, r1, r2, F(0))
    assert (req_0, v_0, vr1_0, vr2_0, ir2_0, irs_0) == (12, 24, 24, 0, 0, 2)
    print(f"  short(rs=0)  : R_eq={req_0} Ohm, V={v_0} V, Vr1={vr1_0} V, Vr2={vr2_0} V, Ir2={ir2_0} A, Is={irs_0} A")

    # Inverse-resistance check when I=0 (non-identifiable)
    assert F(0) * 12 == F(0) * 999 == 0
    print("  I=0 control  : V(12)=0, V(999)=0 (R cannot be inverted from V, I when I=0)")

    # Exhaustive u8 x u8 pairs check
    print("\n=== 2. Exhaustive u8 x u8 series arithmetic (65,536 pairs) ===")
    cnt = 0
    max_s = 0
    wrap_u8 = 0
    first_wrap = None
    for a in range(256):
        assert a + 0 == a
        for b in range(256):
            s = a + b
            cnt += 1
            if s > max_s:
                max_s = s
            if s > 255:
                wrap_u8 += 1
                if first_wrap is None:
                    first_wrap = (a, b, s)
            assert s <= 65535
    assert cnt == 65536 and max_s == 510 and max_s.bit_length() == 9
    assert wrap_u8 == 32640 and first_wrap == (1, 255, 256)
    print(f"  pairs={cnt} max={max_s} bits={max_s.bit_length()} all<=65535=True zero_id=True")
    print(f"  u8 overflow pairs={wrap_u8} first={first_wrap}")
    print(f"  u8*u16 max circuit voltage = {255 * 510} V ({(255*510).bit_length()} bits <= u32)")
    print(f"\nElapsed: {time.perf_counter() - t0:.2f} s")


if __name__ == "__main__":
    main()
