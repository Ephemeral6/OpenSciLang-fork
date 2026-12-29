"""Independent verification script for OpenSciLang record legacy-9cd8ea733116
(Claude Conjectures Genome Gazing #273: 5 inner-ear hair-cell genes, UCSC cactus447way,
selection bias, Diophantine bounds, 6th-gene inflation, convexity, knockout checks).

Pure Python 3.12 standard library only; single-threaded; < 5 s.
"""
from __future__ import annotations

import argparse
from fractions import Fraction as F
import json
import math
import os
import random
import re


def verify_exact(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(f"MISMATCH: {msg}")


def binom_pmf(k: int, n: int, p: float) -> float:
    return math.comb(n, k) * (p ** k) * ((1.0 - p) ** (n - k))


def poisson_tail(k_min: int, lam: float) -> float:
    return 1.0 - sum(math.exp(-lam + k * math.log(lam) - math.lgamma(k + 1)) for k in range(k_min))


def clopper_pearson(k: int, n: int, alpha: float = 0.05) -> tuple[float, float]:
    def tail_u(p: float) -> float:
        return sum(binom_pmf(i, n, p) for i in range(k, n + 1))
    def tail_l(p: float) -> float:
        return sum(binom_pmf(i, n, p) for i in range(0, k + 1))
    lo, hi = 0.0, 1.0
    if k > 0:
        a, b = 0.0, 1.0
        for _ in range(80):
            m = 0.5 * (a + b)
            if tail_u(m) < alpha / 2.0:
                a = m
            else:
                b = m
        lo = 0.5 * (a + b)
    if k < n:
        a, b = 0.0, 1.0
        for _ in range(80):
            m = 0.5 * (a + b)
            if tail_l(m) > alpha / 2.0:
                a = m
            else:
                b = m
        hi = 0.5 * (a + b)
    return lo, hi


def check_all_math() -> None:
    print("== 1. Exact Summary Fractions, Enrichment, CIs & Combinatorics ==")
    r_core = F(72, 104)
    diff_92 = F(92, 100) - r_core
    ratio_92 = F(92, 100) / r_core
    verify_exact(r_core == F(9, 13) and diff_92 == F(74, 325) and ratio_92 == F(299, 225), "exact fractions")
    gm = (26 * 23 * 20 * 17 * 14) ** 0.2
    print(f"  72/104={r_core} ({float(r_core)*100:.2f}%), CP 95% {tuple(round(100*x,2) for x in clopper_pearson(72,104))}")
    print(f"  92% - 72/104 = +{float(diff_92)*100:.2f} pp, ratio = {ratio_92} ({float(ratio_92):.3f}x)")
    print(f"  5-gene enrichment: AM={(26+23+20+17+14)/5:.1f}x, GM={gm:.2f}x; C(76,6)={math.comb(76,6):,}, C(87,6)={math.comb(87,6):,}")
    print(f"  7/22={7/22*100:.2f}% {tuple(round(100*x,2) for x in clopper_pearson(7,22))}; 4/13={4/13*100:.2f}% {tuple(round(100*x,2) for x in clopper_pearson(4,13))}; 14/78={14/78*100:.2f}% {tuple(round(100*x,2) for x in clopper_pearson(14,78))}")
    print(f"  44/520={F(44,520)} ({44/520*100:.2f}%); 2-mut={1-(1-F(11,130))**2} ({float(1-(1-F(11,130))**2)*100:.2f}%)")
    print(f"  5/139={5/139*100:.2f}% (q={(5/139)**(1/6)*100:.2f}%); Kif28 0/39 p=(3/4)^39={float(F(3,4)**39):.3e}; IMPC 26/146={26/146*100:.2f}%")

    print("\n== 2. Zero-Coupling Deterministic Hill-Climbing Counterexample (seed=273) ==")
    p_f = F(1, 5)
    num_t = sum(j * math.comb(6, j) * (p_f ** j) * ((1 - p_f) ** (6 - j)) for j in range(4, 7))
    den_t = 6 * p_f
    r_null = num_t / den_t
    r_blk_ratio = (36 + 30 * num_t) / (36 + 30 * den_t)
    print(f"  Theoretical null: {r_null} ({float(r_null)*100:.3f}%); +36 block ratio of exp: {r_blk_ratio} ({float(r_blk_ratio)*100:.3f}%)")
    verify_exact(r_null == F(181, 3125) and r_blk_ratio == F(1653, 3125), "theoretical null fractions")

    rng = random.Random(273)
    train = [[1 if rng.random() < 0.20 else 0 for _ in range(30)] for _ in range(76)]
    test = [[1 if rng.random() < 0.20 else 0 for _ in range(30)] for _ in range(76)]

    def score(mat, sub):
        c = t = 0
        for j in range(30):
            s = sum(mat[g][j] for g in sub)
            t += s
            if s >= 4:
                c += s
        return c, t

    rand_vals, rand_blk = [], []
    for _ in range(500):
        sub = rng.sample(range(76), 6)
        c, t = score(train, sub)
        if t > 0:
            rand_vals.append(c / t)
        rand_blk.append((36 + c) / (36 + t))
    best_rate, best_ct, best_sub = -1.0, (0, 0), None
    for _ in range(25):
        cur = sorted(rng.sample(range(76), 6))
        c, t = score(train, cur)
        cur_r = c / t if t >= 15 else -1.0
        while True:
            improved = False
            best_mv = None
            cur_set = set(cur)
            for out_idx in cur:
                for in_idx in range(76):
                    if in_idx in cur_set:
                        continue
                    cand = sorted((cur_set - {out_idx}) | {in_idx})
                    cc, tt = score(train, cand)
                    if tt >= 15:
                        rr = cc / tt
                        if rr > cur_r:
                            cur_r = rr
                            best_mv = (cand, cc, tt)
                            improved = True
            if not improved:
                break
            cur, c, t = best_mv
        if cur_r > best_rate:
            best_rate, best_ct, best_sub = cur_r, (c, t), cur
    tc, tt = score(test, best_sub)
    print(f"  500 random: mean={sum(rand_vals)/len(rand_vals)*100:.2f}%, max={max(rand_vals)*100:.2f}%, +36 mean={sum(rand_blk)/len(rand_blk)*100:.2f}%")
    print(f"  HC best {best_sub}: train={best_ct[0]}/{best_ct[1]} ({best_ct[0]/best_ct[1]*100:.2f}%, +36={(36+best_ct[0])/(36+best_ct[1])*100:.2f}%), test={tc}/{tt}")
    verify_exact(best_sub == [25, 43, 47, 51, 59, 74] and best_ct == (24, 42) and tc == 0 and tt == 32, "deterministic HC counterexample")

    print("\n== 3. Diophantine Integer Feasibility Bounds (58% in [0.575, 0.585)) ==")
    b31, b20, b17 = [], [], []
    for c_np in range(73):
        for n_np in range(33):
            l_np = c_np + n_np
            if 1 <= l_np <= 103 and F(575, 1000) <= F(c_np, l_np) < F(585, 1000):
                c_p, n_p = 72 - c_np, 32 - n_np
                l_p = c_p + n_p
                rp = F(c_p, l_p)
                b31.append((l_p, rp))
                if c_np >= 28:
                    b20.append((l_p, rp))
                    if c_np <= 42 and n_np >= 15:
                        b17.append((l_p, rp))
    print(f"  Base: {len(b31)} sols, min L_p={min(x[0] for x in b31)}, min r_p={min(x[1] for x in b31)} ({float(min(x[1] for x in b31))*100:.2f}%)")
    print(f"  C_np>=28: {len(b20)} sols, r_p in [{min(x[1] for x in b20)}, {max(x[1] for x in b20)}]")
    print(f"  1-to-1: {len(b17)} sols, L_p in [{min(x[0] for x in b17)}, {max(x[0] for x in b17)}], r_p in [{min(x[1] for x in b17)}, {max(x[1] for x in b17)}] ([{float(min(x[1] for x in b17))*100:.2f}%, {float(max(x[1] for x in b17))*100:.2f}%])")
    verify_exact(len(b31) == 31 and len(b20) == 20 and len(b17) == 17, "Diophantine counts")

    print("\n== 4. 6th-Gene Inflation, External Sensitivity & Convexity ==")
    p15 = F(3, 20)
    rat65 = sum(math.comb(6, j) * p15**j * (1-p15)**(6-j) for j in range(4, 7)) / sum(math.comb(5, j) * p15**j * (1-p15)**(5-j) for j in range(4, 6))
    verify_exact(rat65 == F(465, 176), "6th-gene ratio at p=0.15")
    print(f"  6th-gene ratio (p=0.15): {rat65} ({float(rat65):.3f}x)")
    print(f"  External Poisson(0.7, >=4)={poisson_tail(4, 0.7):.4f}, Poisson(1.0, >=4)={poisson_tail(4, 1.0):.4f}")
    print(f"  LOO (12): Bin(12,1/12,>=3)={sum(binom_pmf(k,12,1/12) for k in range(3,13)):.4f}, Pois(1,>=3)={poisson_tail(3,1.0):.4f}, Bin(12,1/13,>=3)={sum(binom_pmf(k,12,1/13) for k in range(3,13)):.4f}")
    print(f"  Reclass (13): Bin(13,1/13,>=3)={sum(binom_pmf(k,13,1/13) for k in range(3,14)):.4f}")

    def g(d: float) -> float:
        return 10 * d**4 - 15 * d**5 + 6 * d**6

    for lbl, pts in (
        ("[0.05,0.55] w=0.8/0.2", [(0.8, 0.05), (0.2, 0.55)]),
        ("{0,0.8} equal", [(0.5, 0.0), (0.5, 0.8)]),
        ("{0.8,1.0} equal", [(0.5, 0.8), (0.5, 1.0)]),
    ):
        md = sum(w * d for w, d in pts)
        rh = g(md) / md
        rm = sum(w * g(d) for w, d in pts) / md
        print(f"  Convexity {lbl}: mean_d={md:.2f}, hom={rh*100:.3f}% -> het={rm*100:.3f}% ({rm/rh:.2f}x)")


def check_cactus_and_page(d: str) -> None:
    print("\n== 5. UCSC cactus447way README & Newick Tree Check ==")
    readme = open(os.path.join(d, "cactus_readme.txt"), encoding="utf-8", errors="ignore").read()
    tree = open(os.path.join(d, "cactus_tree.nh"), encoding="utf-8", errors="ignore").read()
    leaves = re.findall(r"([A-Za-z0-9_.\-]+)(?=:)", tree)
    print(f"  README mentions '233': {'233' in readme}, '243': {'243' in readme}, 'cactus#1201' or '1201': {'1201' in readme}")
    print(f"  README 3,023,308,066 / 3,099,750,718 present: {'3,023,308,066' in readme} / {'3,099,750,718' in readme}")
    print(f"  Newick total leaf tokens with branch lengths: {len(leaves)}")
    p = open(os.path.join(d, "page273.json"), encoding="utf-8").read()
    for tok in ("72/104", "92%", "57%", "476/520", "14/78", "5/139", "0/39", "26/146"):
        print(f"  page273.json '{tok}': {p.count(tok)}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default="")
    args = ap.parse_args()
    check_all_math()
    if args.data_dir and os.path.isdir(args.data_dir):
        check_cactus_and_page(args.data_dir)
    print("\nALL INDEPENDENT CHECKS PASSED.")


if __name__ == "__main__":
    main()
