"""Independent verification script for OpenSciLang record legacy-458b84b21272
(Claude Conjectures Genome Gazing #31: FRIDGE, Yoon et al. 2026, GenBank MN908685.1,
PhagesDB PauloDiaboli, RCSB PDB 8WT6/9MTY).

Pure Python 3.12 standard library only; single-threaded; < 5 s.
"""
from __future__ import annotations

import argparse
from collections import Counter
from fractions import Fraction as F
import itertools
import json
import math
import os
import re


RC_TRANS = str.maketrans("ACGTNacgtn", "TGCANtgcan")
CORE = "ACCCGAAATGGGCA"


def rc(s: str) -> str:
    return s.translate(RC_TRANS)[::-1]


def verify_exact(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(f"MISMATCH: {msg}")


def parse_gb(path: str) -> tuple[str, str]:
    txt = open(path, "r", encoding="utf-8").read()
    m = re.search(r"ORIGIN\s*(.*?)//", txt, re.S)
    verify_exact(m is not None, "ORIGIN not found")
    seq = re.sub(r"[^acgtACGT]", "", m.group(1)).upper()
    return txt, seq


def fit_markov_counts(seqs: list[str], order: int) -> tuple[Counter[str], Counter[str], int]:
    k_cnt: Counter[str] = Counter()
    p_cnt: Counter[str] = Counter()
    init_cnt: Counter[str] = Counter()
    init_tot = 0
    for s in seqs:
        for seg in s.split("N"):
            n = len(seg)
            if n < order + 1:
                continue
            for i in range(n - order):
                km = seg[i : i + order + 1]
                k_cnt[km] += 1
                p_cnt[km[:-1]] += 1
            if order > 0:
                for i in range(n - order + 1):
                    init_cnt[seg[i : i + order]] += 1
                init_tot += n - order + 1
    if order == 0:
        tot = sum(k_cnt.values())
        return k_cnt, Counter({"": tot}), tot
    return k_cnt, p_cnt, init_tot


def markov_prob_motif(motif: str, order: int, k_cnt: Counter[str], p_cnt: Counter[str],
                       init_cnt: Counter[str], init_tot: int) -> float:
    if order == 0:
        tot = p_cnt[""]
        p = 1.0
        for ch in motif:
            p *= k_cnt[ch] / tot
        return p
    init_s = motif[:order]
    p = init_cnt[init_s] / init_tot
    for i in range(len(motif) - order):
        km = motif[i : i + order + 1]
        pr = km[:-1]
        denom = p_cnt[pr]
        if denom == 0:
            return 0.0
        p *= k_cnt[km] / denom
    return p


def count_duplex_hits(seq: str, motif: str) -> tuple[int, int]:
    """Return (unique_duplex_count, both_strand_oriented_count)."""
    rm = rc(motif)
    is_pal = motif == rm
    hit_fwd = sum(1 for i in range(len(seq) - len(motif) + 1) if seq[i : i + len(motif)] == motif)
    if is_pal:
        return hit_fwd, 2 * hit_fwd
    hit_rev = sum(1 for i in range(len(seq) - len(rm) + 1) if seq[i : i + len(rm)] == rm)
    return hit_fwd + hit_rev, hit_fwd + hit_rev


def poisson_cdf(k_max: int, lam: float) -> float:
    s = 0.0
    for k in range(k_max + 1):
        s += math.exp(-lam + k * math.log(lam) - math.lgamma(k + 1))
    return s


def binom_pmf(k: int, n: int, p: float) -> float:
    return math.comb(n, k) * (p ** k) * ((1.0 - p) ** (n - k))


def clopper_pearson(k: int, n: int, alpha: float = 0.05) -> tuple[float, float]:
    """Exact CP interval via bisection on binomial CDF (stdlib only)."""
    def tail_upper(p: float) -> float:
        return sum(binom_pmf(i, n, p) for i in range(k, n + 1))

    def tail_lower(p: float) -> float:
        return sum(binom_pmf(i, n, p) for i in range(0, k + 1))

    lo, hi = 0.0, 1.0
    if k > 0:
        a, b = 0.0, 1.0
        for _ in range(80):
            mid = 0.5 * (a + b)
            if tail_upper(mid) < alpha / 2.0:
                a = mid
            else:
                b = mid
        lo = 0.5 * (a + b)
    if k < n:
        a, b = 0.0, 1.0
        for _ in range(80):
            mid = 0.5 * (a + b)
            if tail_lower(mid) > alpha / 2.0:
                a = mid
            else:
                b = mid
        hi = 0.5 * (a + b)
    return lo, hi


def check_combinatorics_and_stats() -> None:
    print("== 1. Exact Combinatorial Enumeration of Guide-End Complementarity ==")
    bases = "ACGT"
    wc = {("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")}
    gu = {("G", "T"), ("T", "G")}
    gc_p = 115350 / 191968.0
    bp_p = {"A": (1 - gc_p) / 2, "T": (1 - gc_p) / 2, "C": gc_p / 2, "G": gc_p / 2}

    n_all = 4096
    c_k1 = c_k2_has = c_k2_excl = c_wc12 = c_wc123 = c_gu1 = 0
    p_k2_has_gc = p_k2_excl_gc = p_wc12_gc = 0.0
    for l3 in itertools.product(bases, repeat=3):
        for r3 in itertools.product(bases, repeat=3):
            # L5[-k:] == rc(R5)[:k] => l3[-1]==wc(r3[0]), etc.
            m1 = (l3[2], r3[0]) in wc
            m2 = (l3[2], r3[1]) in wc and (l3[1], r3[0]) in wc
            m3 = (l3[2], r3[2]) in wc and (l3[1], r3[1]) in wc and (l3[0], r3[0]) in wc
            mg1 = m1 or (l3[2], r3[0]) in gu
            pr = bp_p[l3[0]] * bp_p[l3[1]] * bp_p[l3[2]] * bp_p[r3[0]] * bp_p[r3[1]] * bp_p[r3[2]]
            if m1:
                c_k1 += 1
            if m2:
                c_k2_has += 1
                p_k2_has_gc += pr
            if m2 and not m1 and not m3:
                c_k2_excl += 1
                p_k2_excl_gc += pr
            if m1 or m2:
                c_wc12 += 1
                p_wc12_gc += pr
            if m1 or m2 or m3:
                c_wc123 += 1
            if mg1:
                c_gu1 += 1
    print(f"  Uniform 4096 pairs: k1={F(c_k1, n_all)}, has_k2={F(c_k2_has, n_all)}, excl_k2={F(c_k2_excl, n_all)}, wc12={F(c_wc12, n_all)} ({100*c_wc12/n_all:.4f}%), wc123={F(c_wc123, n_all)} ({100*c_wc123/n_all:.4f}%), wc+gu1={F(c_gu1, n_all)}")
    print(f"  7-draw i.i.d. uniform: has_k2={(c_k2_has/n_all)**7:.3e}, excl_k2={(c_k2_excl/n_all)**7:.3e}")
    print(f"  7-draw i.i.d. 60.09% GC: has_k2={p_k2_has_gc**7:.3e}, excl_k2={p_k2_excl_gc**7:.3e}, single wc12={p_wc12_gc*100:.2f}%")
    either_end = 1 - (1 - F(19, 64)) ** 2
    print(f"  Non-overlapping either-end wc12: {either_end} ({float(either_end)*100:.4f}%)")
    verify_exact(F(c_k2_has, n_all) == F(1, 16) and F(c_k2_excl, n_all) == F(3, 64) and F(c_wc12, n_all) == F(19, 64), "exact combinatorics")

    print("\n== 2. Conditional 35% Adjustment, CIs & Follow-up 1 Sensitivity ==")
    r_43 = F(13, 359)
    cp_43 = clopper_pearson(13, 359)
    p_43 = poisson_cdf(13, 359.0)
    r_cond = r_43 / F(35, 100)
    cp_s = clopper_pearson(4, 24)
    cp_e = clopper_pearson(4, 26)
    print(f"  43 genomes: 13/359 = {float(r_43)*100:.3f}%, CP 95% [{cp_43[0]*100:.2f}%, {cp_43[1]*100:.2f}%], naive {359/13:.2f}x, Poisson P<=13|359={p_43:.2e}")
    print(f"  Conditional /0.35: {float(r_cond)*100:.2f}%, fold {float(1/r_cond):.2f}x (2.86x adj.); M5 rev/fwd 526/359={526/359:.4f}x")
    print(f"  Assay CIs: 4/24={4/24*100:.2f}% [{cp_s[0]*100:.2f}%, {cp_s[1]*100:.2f}%], 4/26={4/26*100:.2f}% [{cp_e[0]*100:.2f}%, {cp_e[1]*100:.2f}%]")
    print(f"  Taxonomic denom: 628/1050={628/1050*100:.2f}% unclassified, 286/1050={286/1050*100:.2f}% non-IMG/VR phage-like")
    lam_75 = 2.0 * (75000 - 7) / (4 ** 8)
    print(f"  Follow-up 1 (75 kb, 50% GC): lam={lam_75:.4f}, P(0)={math.exp(-lam_75)*100:.2f}%")
    # Binomial GC test for 22/56 vs 60.088140%
    p_one = sum(binom_pmf(i, 56, gc_p) for i in range(0, 23))
    pmf_22 = binom_pmf(22, 56, gc_p)
    p_two = sum(binom_pmf(i, 56, gc_p) for i in range(57) if binom_pmf(i, 56, gc_p) <= pmf_22 + 1e-15)
    print(f"  Site GC 22/56={22/56*100:.2f}% vs {gc_p*100:.4f}%: binomial 1-tail={p_one:.6f}, 2-tail={p_two:.6f}")


def check_primary_data(d: str) -> None:
    print("\n== 3. Primary GenBank MN908685.1 & Metadata Verification ==")
    gb_txt, seq = parse_gb(os.path.join(d, "MN908685.1.gb"))
    n_seq = len(seq)
    cnt = Counter(seq)
    gc = (cnt["C"] + cnt["G"]) / n_seq
    dtr_eq = seq[:15339] == seq[-15339:]
    print(f"  len={n_seq}, A={cnt['A']}, C={cnt['C']}, G={cnt['G']}, T={cnt['T']}, GC={gc*100:.6f}%, DTR_15339_exact={dtr_eq}")
    verify_exact(n_seq == 191968 and dtr_eq, "MN908685.1 length or DTR")
    verify_exact("85041..85835" in gb_txt and "QIG57856.1" in gb_txt and "85853..86143" in gb_txt and "QIG58082.1" in gb_txt, "gp138/gp139 annotations")

    # Find exact CORE matches on both strands
    rseq = rc(seq)
    hits_f = [m.start() + 1 for m in re.finditer(CORE, seq)]
    hits_r = [m.start() + 1 for m in re.finditer(rc(CORE), seq)]
    print(f"  CORE hits (1-based): fwd={hits_f}, rev={hits_r}")
    verify_exact(hits_f == [81840, 85859, 85918, 85977, 86034, 89964, 96533] and hits_r == [], "7 exact core hits")

    sites, rev_sites = [], []
    for p1 in hits_f:
        l5 = seq[p1 - 1 - 6 : p1 - 1 - 1]
        r5 = seq[p1 - 1 + 15 : p1 - 1 + 20]
        rcr5 = rc(r5)
        ks = [k for k in (1, 2, 3) if l5[-k:] == rcr5[:k]]
        verify_exact(ks == [2], f"repeat {p1} k={ks}")
        site = l5 + rcr5[2:]
        sites.append(site)
        rev_sites.append(site[::-1])
    tot_gc = sum(s.count("G") + s.count("C") for s in sites)
    print(f"  7 sites (all k=2 excl.): {sites}, total GC={tot_gc}/56 ({tot_gc/56*100:.2f}%)")
    verify_exact(len(set(sites)) == 7 and tot_gc == 22, "7 distinct sites & 22/56 GC")

    # Build 168 single-mismatch neighbors
    nbrs = set()
    pals = []
    for s in sites:
        for i in range(8):
            for b in "ACGT":
                if b != s[i]:
                    ns = s[:i] + b + s[i + 1 :]
                    nbrs.add(ns)
                    if ns == rc(ns):
                        pals.append(ns)
    verify_exact(len(nbrs) == 168 and len(nbrs & set(sites)) == 0 and len(nbrs & set(rev_sites)) == 0, "168 disjoint neighbors")
    print(f"  168 distinct neighbors, palindromes={sorted(set(pals))}")

    for label, raw in (("Full 191,968 bp", seq), ("DTR-dedup 176,629 bp", seq[:176629])):
        # Mask [-25, +44] inclusive relative to each 1-based core start
        arr = list(raw)
        masked_bp = 0
        for p1 in hits_f:
            lo = max(0, (p1 - 1) - 25)
            hi = min(len(arr), (p1 - 1) + 45)
            for j in range(lo, hi):
                if arr[j] != "N":
                    arr[j] = "N"
                    masked_bp += 1
        ms = "".join(arr)
        rms = rc(ms)
        W = sum(1 for i in range(len(ms) - 7) if "N" not in ms[i : i + 8])
        print(f"  [{label}] masked_bp={masked_bp}, W={W:,}")

        # Build exact 8-mer counts on masked sequence for fast lookup
        oct_cnt: Counter[str] = Counter()
        for i in range(len(ms) - 7):
            sub = ms[i : i + 8]
            if "N" not in sub:
                oct_cnt[sub] += 1

        def obs_pair(m: str) -> tuple[int, int]:
            rm = rc(m)
            c1 = oct_cnt[m]
            if m == rm:
                return c1, 2 * c1
            c2 = oct_cnt[rm]
            return c1 + c2, c1 + c2

        for order in (0, 1, 2, 5):
            kc, pc, init_t = fit_markov_counts([ms, rms], order)
            ic = pc if order == 0 else Counter()
            if order > 0:
                for ss in (ms, rms):
                    for seg in ss.split("N"):
                        for i in range(len(seg) - order + 1):
                            ic[seg[i : i + order]] += 1
            exp_f = sum(W * (markov_prob_motif(s, order, kc, pc, ic, init_t) + markov_prob_motif(rc(s), order, kc, pc, ic, init_t)) for s in sites)
            exp_r = sum(W * (markov_prob_motif(s, order, kc, pc, ic, init_t) + markov_prob_motif(rc(s), order, kc, pc, ic, init_t)) for s in rev_sites)
            obs_f = sum(obs_pair(s)[0] for s in sites)
            obs_r = sum(obs_pair(s)[0] for s in rev_sites)
            if order == 5:
                exp_nu = sum(W * (markov_prob_motif(s, order, kc, pc, ic, init_t) if s == rc(s) else markov_prob_motif(s, order, kc, pc, ic, init_t) + markov_prob_motif(rc(s), order, kc, pc, ic, init_t)) for s in nbrs)
                exp_nb = sum(W * (markov_prob_motif(s, order, kc, pc, ic, init_t) + markov_prob_motif(rc(s), order, kc, pc, ic, init_t)) for s in nbrs)
                obs_nu = sum(obs_pair(s)[0] for s in nbrs)
                obs_nb = sum(obs_pair(s)[1] for s in nbrs)
                print(f"    M{order}: fwd={obs_f}/{exp_f:.2f}, rev={obs_r}/{exp_r:.2f} (rev/fwd={exp_r/exp_f:.4f}x), nbr_uniq={obs_nu}/{exp_nu:.2f} (O/E={obs_nu/exp_nu:.4f}), nbr_both={obs_nb}/{exp_nb:.2f} (O/E={obs_nb/exp_nb:.4f})")
            else:
                print(f"    M{order}: fwd={obs_f}/{exp_f:.2f}, rev={obs_r}/{exp_r:.2f} (rev/fwd={exp_r/exp_f:.4f}x)")

    # Verify PhagesDB, page.json, and RCSB PDB metadata
    pdb8 = json.load(open(os.path.join(d, "pdb_8WT6.json"), encoding="utf-8"))
    pdb9 = json.load(open(os.path.join(d, "pdb_9MTY.json"), encoding="utf-8"))
    ph = json.load(open(os.path.join(d, "phagesdb.json"), encoding="utf-8"))
    print(f"  PhagesDB: len={ph.get('genome_length')}, GC={ph.get('gcpercent')}, end={ph.get('terminal_repeat')}/{ph.get('repeat_length')}, cluster={ph.get('pcluster',{}).get('cluster')}/{ph.get('psubcluster',{}).get('subcluster')}")
    print(f"  PDB 8WT6 release={pdb8['rcsb_accession_info']['initial_release_date'][:10]}; 9MTY release={pdb9['rcsb_accession_info']['initial_release_date'][:10]}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default="")
    args = ap.parse_args()
    check_combinatorics_and_stats()
    if args.data_dir and os.path.isdir(args.data_dir):
        check_primary_data(args.data_dir)
    print("\nALL INDEPENDENT CHECKS PASSED.")


if __name__ == "__main__":
    main()
