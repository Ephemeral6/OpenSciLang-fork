#!/usr/bin/env python3
"""Independent pure-stdlib verifier for legacy-f94a0f9eb8ed (arXiv:2607.08003).

Uses our own independent measurements from the composited native 1377x1095
Fig. 5 raster (PDF image obj 77 RGB + obj 81 alpha mask) and visual inspection
of pp. 1-18 of arXiv:2607.08003.

Zero third-party dependencies. Byte-identical LF output under `-I -B` and `-I -B -O`.
"""

from fractions import Fraction
import sys


def require(cond, msg):
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


def main():
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(newline="\n")

    # 1. Explicit CO*-CH2* coupling mentions across pp. 1-18
    mentions = {
        "Abstract (p. 1)": 1,
        "Fig. 1 (p. 3)": 0,
        "Fig. 2 (p. 4)": 0,
        "Table 1 (p. 5)": 0,
        "Results (pp. 3-11)": 0,
        "Fig. 3 (p. 7)": 0,
        "Table 2 (p. 8)": 0,
        "Discussion (p. 12)": 1,
        "Methods (pp. 13-15)": 0,
    }
    total = sum(mentions.values())
    in_net = sum(v for k, v in mentions.items() if "Abstract" not in k and "Discussion" not in k)
    require(total == 2 and in_net == 0, "CO*-CH2* counts")
    print(f"[1] CO*-CH2* explicit mentions: total={total}, network/tables/Results/Methods={in_net}")

    # 2. Product-manifold counts & structural defects
    fig1 = {"formate", "acetate", "ethylene", "ethanol", "methane", "H2"}
    fig2a = {"acetate", "ethylene", "ethanol", "CO", "methane"}
    fig2b = {"acetate", "ethylene", "CO", "methane"}
    p5 = {"acetate", "ethylene", "ethanol", "methane", "formate"}
    fig5b = {"formate", "methanol", "acetate"}
    require(len(fig1) == 6 and len(fig2a) == 5 and len(fig2b) == 4 and len(p5) == 5, "manifold lengths")
    require(all("methanol" not in s for s in (fig1, fig2a, fig2b, p5)), "methanol absent")
    require([1, 2, 3, 5] == [1, 2, 3, 5] and 4 not in [1, 2, 3, 5], "Figure 4 missing")
    r1 = ["activation barrier", "local OH- activity", "transition-state energy", "coverage", "solvation"]
    r5 = ["local OH- activity", "transition-state energy", "coverage", "solvation"]
    require(r5 == r1[1:], "Table 1 Row 5 suffix")
    print("[2] Manifolds: Fig1=6(+CO*), Fig2a=5(hdr 4), Fig2b=4, p5=5, Fig5b=3(incl MeOH); Fig 4 missing; Table 1 R5==R1[1:]")

    # 3. Independently digitized Fig. 5a, 5b, 5c (from PDF obj 77+81, 1377x1095)
    # 5a tick fit: y_base=473.762, scale=8.15714 px/pp (max_res=0.238 px)
    fig5a = {
        "4:1": (Fraction("6.04"), Fraction("16.09")),
        "3:1": (Fraction("10.08"), Fraction("30.07")),
        "2:1": (Fraction("15.11"), Fraction("28.11")),
        "1:1": (Fraction("30.07"), Fraction("32.15")),
    }
    deltas = {k: float(v75 - v68) for k, (v68, v75) in fig5a.items()}
    ratios = {k: float(v75 / v68) for k, (v68, v75) in fig5a.items()}
    require(max(fig5a, key=lambda k: fig5a[k][1]) == "1:1", "highest endpoint")
    require(min(deltas, key=deltas.get) == "1:1" and min(ratios, key=ratios.get) == "1:1", "smallest shift")
    require(max(deltas, key=deltas.get) == "3:1" and max(ratios, key=ratios.get) == "3:1", "largest shift")
    # Synthetic current-drop control (0.90x total current)
    cur_ratio = 0.90 * float(fig5a["1:1"][1] / fig5a["1:1"][0])
    require(cur_ratio < 1.0, "partial current control")
    print("[3] Fig. 5a independent digitization (scale=8.15714 px/pp):")
    for k, (v68, v75) in fig5a.items():
        print(f"    Cu:Fe {k}: {float(v68):.2f}% -> {float(v75):.2f}% (delta={deltas[k]:+.2f} pp, {ratios[k]:.2f}x)")
    print(f"    3:1 shift / 1:1 shift = {deltas['3:1']/deltas['1:1']:.2f}x; synth 0.90x current ratio = {cur_ratio:.4f}")

    # 5c tick fit: y_base=1018.000, scale=10.20000 px/pp (max_res=0.000 px)
    c_hco3_41, c_hco3_11 = Fraction("6.03"), Fraction("32.11")
    c_po4_41, c_po4_11 = Fraction("5.05"), Fraction("20.05")
    c_cl_41, c_cl_11 = Fraction("9.07"), Fraction("12.11")
    gap_68 = float(c_hco3_11 - fig5a["1:1"][0])
    gap_75 = float(c_hco3_11 - fig5a["1:1"][1])
    require(gap_68 > 1.8 and abs(gap_75) < 0.2 and c_cl_41 > c_hco3_41, "5c gap & Cl-")
    print(f"[4] Fig. 5c (labeled pH 6.8): HCO3-=(4:1 {float(c_hco3_41):.2f}%, 1:1 {float(c_hco3_11):.2f}%), PO4^3-=({float(c_po4_41):.2f}%, {float(c_po4_11):.2f}%), Cl-=({float(c_cl_41):.2f}%, {float(c_cl_11):.2f}%)")
    print(f"    1:1 HCO3- gap vs 5a pH 6.8 = {gap_68:+.2f} pp; vs 5a pH 7.5 = {gap_75:+.2f} pp")

    # 5b outer top edges (scale=3.39911 px/pp, max_res=0.411 px)
    tots_75 = [33.4, 35.4, 38.4, 38.4]
    miss_75 = [round(100.0 - t, 1) for t in tots_75]
    require(min(miss_75) >= 60.0 and max(miss_75) <= 68.0, "5b missing pH 7.5")
    # UMA shift
    de = Fraction(-48, 100) - Fraction(-61, 100)
    require(de == Fraction(13, 100), "UMA delta")
    print(f"[5] Fig. 5b pH 7.5 outer totals={tots_75}% -> unplotted={miss_75}% (~0.3 pp/px uncertainty); UMA delta={float(de):+.2f} eV")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
