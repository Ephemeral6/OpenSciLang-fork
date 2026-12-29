#!/usr/bin/env python3
"""Independent chunked verification for pool/legacy-fdf70b6d7759 (0 Ohm in series rules).

Low-memory design: loops over i in 1..255 processing 255x255=65,025 pairs per slice (< 5 MB RAM).
"""

from fractions import Fraction as F
import numpy as np


def check(cond: bool, msg: str) -> None:
    if not cond:
        raise SystemExit(f"CHECK FAILED: {msg}")


def shunt(i: int, r1: int, r2: int, rs: int):
    m = i * (r1 + r2)
    a = i * (r1 + F(r2 * rs, r2 + rs))
    dv = m - a
    check(dv == F(i * r2 * r2, r2 + rs), "closed-form ΔV mismatch")
    ir2 = F(i * rs, r2 + rs)
    return m, a, dv, dv / m, ir2


def main() -> None:
    print("[1] Current-driven vs voltage-driven domain (0 Ohm)")
    cur_drv = [i * (0 + 0) for i in (0, 1, 255)]
    check(cur_drv == [0, 0, 0], "current-driven failed")
    volt_drv = [None if (ri + r1 + r2 == 0) else F(12, ri + r1 + r2) for ri, r1, r2 in [(0, 0, 0), (1, 0, 0), (0, 5, 6), (1, 5, 6)]]
    check(volt_drv == [None, F(12), F(12, 11), F(1)], "voltage-driven failed")
    print(f"  current-driven (r1=r2=0): {cur_drv} V | voltage-driven (12 V): {[str(x) for x in volt_drv]} A (PASS)")

    print("\n[2] Shunt-node witnesses (exact Fractions)")
    witnesses = [
        (2, 12, 18, 36),
        (1, 0, 1, 255),
        (255, 0, 255, 255),
        (255, 0, 255, 1),
        (1, 0, 1, 1),
    ]
    for i, r1, r2, rs in witnesses:
        m, a, dv, rel, ir2 = shunt(i, r1, r2, rs)
        print(f"  (i={i}, r1={r1}, r2={r2}, rs={rs}): model={m}, actual={a}, dV={dv} ({float(dv):.6f} V), rel={rel}, I_r2={ir2}")

    print("\n[3] Chunked exhaustive scan over i, r2, rs in [1, 255] (16,581,375 triples)")
    v = np.arange(1, 256, dtype=np.int64)
    r2_g, rs_g = np.meshgrid(v, v, indexing="ij")
    r2 = r2_g.ravel()
    rs = rs_g.ravel()
    den = r2 + rs

    total = 0
    lt_cnt = 0
    eq_cnt = 0
    all_equiv = True
    max_dv = -1.0
    max_frac = F(0)
    max_arg = None

    for i_val in range(1, 256):
        total += r2.size
        lhs = 2 * i_val * r2 * r2
        f_lt = lhs < den
        f_eq = lhs == den
        dv = (i_val * r2 * r2) / den
        if not bool(np.all(f_lt == (dv < 0.5))):
            all_equiv = False
        lt_cnt += int(np.sum(f_lt))
        eq_cnt += int(np.sum(f_eq))
        k = int(np.argmax(dv))
        if dv[k] > max_dv:
            max_dv = float(dv[k])
            max_frac = F(i_val * int(r2[k]) * int(r2[k]), int(den[k]))
            max_arg = (i_val, int(r2[k]), int(rs[k]))

    check(total == 16581375 and lt_cnt == 24362 and eq_cnt == 197 and all_equiv, "exhaustive counts mismatch")
    check(max_frac == F(16581375, 256) and max_arg == (255, 255, 1), "max dV mismatch")
    print(f"  total={total}, lt_0.5={lt_cnt} ({lt_cnt/total*100:.4f}%), eq_0.5={eq_cnt}, le_0.5={lt_cnt+eq_cnt}, formula==float={all_equiv}")
    print(f"  max dV={max_frac} ({float(max_frac):.8f} V) at {max_arg}")

    # Threshold rs for i=r2=255
    rs_min = 2 * 255**3 - 255 + 1
    check(rs_min == 33162496, "rs_min mismatch")
    check(F(255**3, 255 + rs_min) < F(1, 2) and F(255**3, 255 + rs_min - 1) == F(1, 2), "rs_min boundary failed")
    print(f"  i=r2=255 masking boundary: rs={rs_min} gives dV < 1/2 (True), rs={rs_min-1} gives dV == 1/2 (False)")
    print(f"  short rs=0 min dV (i,r2>=1): {1*1} V | banker round(0.5)={round(0.5)}, round(1.5)={round(1.5)}")
    print("\nALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
