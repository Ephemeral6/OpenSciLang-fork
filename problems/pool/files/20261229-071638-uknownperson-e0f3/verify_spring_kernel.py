"""Independent verification script for OpenSciLang record legacy-7bbeb94b8e72
(Hooke 1678 ideal linear springs series/parallel Rattle/AnTT kernel: kernel/spring/).

Pure Python 3.12 standard library only; single-threaded; < 2 s.
Does NOT execute any author-supplied code or invoke the Rattle/AnTT compiler.
"""
from __future__ import annotations

import argparse
from fractions import Fraction as F
import json
import math
import os


def verify_exact(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(f"MISMATCH: {msg}")


def check_spring_math() -> None:
    print("== 1. Flagship & u8 Demo Exact Rational Witnesses ==")
    # Flagship: k1=200, k2=500 N/m, F=10 N
    k1, k2, force = F(200), F(500), F(10)
    c1, c2 = F(1000) / k1, F(1000) / k2
    c_eq = c1 + c2
    x_s_mm = force * c_eq
    k_s = F(1) / (F(1) / k1 + F(1) / k2)
    e_s_j = F(1, 2) * force * (x_s_mm / 1000)
    k_p = k1 + k2
    x_p_mm = (force / k_p) * 1000
    f1, f2 = force * k1 / k_p, force * k2 / k_p
    a_no_tilt = k2 / (k1 + k2)
    bar_c_no_tilt = (1 - a_no_tilt) ** 2 / k1 + a_no_tilt ** 2 / k2
    bar_c_mid = F(1, 2) ** 2 / k1 + F(1, 2) ** 2 / k2
    verify_exact(c1 == 5 and c2 == 2 and c_eq == 7 and x_s_mm == 70, "flagship compliance/stretch")
    verify_exact(k_s == F(1000, 7) and e_s_j == F(7, 20) and k_p == 700 and x_p_mm == F(100, 7), "flagship stiffness/energy")
    verify_exact(f1 == F(20, 7) and f2 == F(50, 7) and x_p_mm / x_s_mm == F(10, 49), "flagship load share/ratio")
    verify_exact(a_no_tilt == F(5, 7) and bar_c_no_tilt == F(1, 700) and bar_c_mid == F(7, 4000), "flagship rigid bar")
    print(f"  Flagship (200,500,10): c_eq={c_eq} mm/N, x_s={x_s_mm} mm, k_s={k_s} N/m, E_s={e_s_j} J, k_p={k_p}, x_p={x_p_mm} mm, F1={f1}, F2={f2}, x_p/x_s={x_p_mm/x_s_mm}")
    print(f"    Bar a_no_tilt={a_no_tilt}: C={bar_c_no_tilt} (100/7 mm at 10 N) vs midpoint a=1/2: C={bar_c_mid} ({bar_c_mid*10*1000} mm)")

    # u8 demo: 100, 250 N/m, 10 N
    verify_exact(F(1000, 100) + F(1000, 250) == 14 and 10 * 14 == 140, "u8 demo compliance")
    verify_exact(F(1) / (F(1, 100) + F(1, 250)) == F(500, 7) and F(10000, 350) == F(200, 7), "u8 demo stiffness")
    verify_exact(F(200, 7) / 140 == F(10, 49), "u8 demo ratio")
    print("  u8 demo (100,250,10): c_eq=14 mm/N, x_s=140 mm, k_s=500/7 N/m, wrong x_p=200/7 mm, ratio=10/49")

    # Energy conservation identity check
    e1_s = F(1, 2) * force ** 2 / k1
    e2_s = F(1, 2) * force ** 2 / k2
    e1_p = F(1, 2) * f1 ** 2 / k1
    e2_p = F(1, 2) * f2 ** 2 / k2
    e_p = F(1, 2) * force ** 2 / k_p
    verify_exact(e1_s + e2_s == e_s_j and e1_p + e2_p == e_p, "energy conservation")
    print(f"  Energy conservation: series {e1_s}+{e2_s}={e_s_j} J; parallel {e1_p}+{e2_p}={e_p} J")

    print("\n== 2. Exhaustive [1..255]^2 Stiffness Grid, Divisors & Rigid-Bar Grid ==")
    non_int = 0
    diag_eq = 0
    min_am_hm = None
    for a in range(1, 256):
        for b in range(1, 256):
            num = a * b
            den = a + b
            if num % den != 0:
                non_int += 1
            r = F(den * den, num)
            if min_am_hm is None or r < min_am_hm:
                min_am_hm = r
            if r == 4:
                diag_eq += 1
    verify_exact(non_int == 64494 and min_am_hm == 4 and diag_eq == 255, "exhaustive [1..255]^2 grid")
    divs_255 = [k for k in range(1, 256) if 1000 % k == 0]
    divs_u8 = [k for k in divs_255 if 1000 // k <= 255]
    divs_u16 = [k for k in range(1, 65536) if 1000 % k == 0]
    verify_exact(len(divs_255) == 14 and len(divs_u8) == 12 and 1 in divs_255 and 2 in divs_255 and 1 not in divs_u8 and 2 not in divs_u8, "divisors of 1000")
    print(f"  [1..255]^2: {non_int:,}/65,025 non-integer series stiffnesses, min AM-HM={min_am_hm}, diagonal equalities={diag_eq}")
    print(f"  1000/k exact: {len(divs_255)} in 1..255 ({len(divs_u8)} fit in u8; k=1,2 excluded), {len(divs_u16)} in 1..65535")
    verify_exact(1000 % 300 != 0, "k=300 non-exact")

    print("\n== 3. Bit-Width Overflow Bounds & Cauchy-Schwarz Rigid-Bar Witness ==")
    verify_exact(255 + 255 == 510 and 255 * 510 == 130050 > 65535, "u8 bounds")
    verify_exact(200 * (200 + 200) == 80000 > 65535, "narrow u16 witness")
    verify_exact(65535 * 65535 == 4294836225 < (1 << 32), "u16*u16 fits u32")
    verify_exact(65535 + 65535 == 131070, "u16+u16")
    verify_exact(65535 * 131070 == 8589672450 > (1 << 32) - 1, "u16 series stretch num needs u64")
    verify_exact(40000 * (60000 + 60000) == 4800000000 > (1 << 32) - 1, "narrow u32 witness")
    print("  Bounds: u8+u8<=510, u8 stretch<=130,050 (80,000>u16), u16*u16<=4,294,836,225<2^32, f*(k1+k2)<=8,589,672,450 (4.8e9>u32)")

    # Rigid-bar Cauchy-Schwarz algebraic check on sample grid
    cs_viol = 0
    for k1i in (10, 50, 100, 200, 500):
        for k2i in (10, 50, 100, 200, 500):
            for an in range(0, 11):
                a = F(an, 10)
                c = (1 - a) ** 2 / k1i + a ** 2 / k2i
                if c < F(1, k1i + k2i):
                    cs_viol += 1
    verify_exact(cs_viol == 0, "Cauchy-Schwarz rigid bar")
    print("  Rigid-bar Cauchy-Schwarz check (275 grid pts): 0 violations")


def check_fetched_sources(d: str) -> None:
    print("\n== 4. Static Inspection of Fetched kernel/spring/ & control/report.json ==")
    spec = open(os.path.join(d, "specs_Lib.antt"), encoding="utf-8").read()
    proof = open(os.path.join(d, "proofs_Lib.antt"), encoding="utf-8").read()
    src = open(os.path.join(d, "src_lib.rt"), encoding="utf-8").read()
    rep = json.load(open(os.path.join(d, "control_report.json"), encoding="utf-8"))
    for pred in ("ExactComplianceMmPerN", "SeriesStiffnessRat", "SeriesStretchRat",
                 "ParallelStretchRat", "ParallelLoadShareRat", "RigidBarPureTranslationRat",
                 "ParallelStiffnessSpec"):
        verify_exact(pred in spec, f"spec missing {pred}")
    non_comment_axioms = sum(
        1
        for txt in (spec, proof)
        for ln in txt.splitlines()
        if not ln.lstrip().startswith("--") and ("axiom " in ln or "\naxiom" in ln or ln.strip() == "axiom")
    )
    print("  specs/Lib.antt: all 7 predicates present; non-comment axiom declarations =", non_comment_axioms)
    verify_exact(non_comment_axioms == 0, "unexpected axiom declaration")
    print("  src/lib.rt #[total] count:", src.count("#[total]"))
    print("  control/report.json status:", rep.get("status"), "| rattle:", rep.get("rattle"))
    muts = rep.get("mutants", {})
    print(f"  mutants recorded ({len(muts)}):")
    if isinstance(muts, dict):
        for name, m in muts.items():
            print(f"    - {name}: exit={m.get('exit_code')}")
            verify_exact(m.get("exit_code") == 1, f"mutant {name} exit != 1")
    verify_exact(rep.get("positive", {}).get("exit_code") == 0, "positive exit != 0")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default="")
    args = ap.parse_args()
    check_spring_math()
    if args.data_dir and os.path.isdir(args.data_dir):
        check_fetched_sources(args.data_dir)
    print("\nALL INDEPENDENT CHECKS PASSED.")


if __name__ == "__main__":
    main()
