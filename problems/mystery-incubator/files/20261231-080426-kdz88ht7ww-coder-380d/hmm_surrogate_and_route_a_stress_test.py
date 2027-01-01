#!/usr/bin/env python3
"""
Pillar 3 (Route B Round 2): Empirical K-State Hidden Markov Model (HMM) Surrogate
Null Model, Long-Range Endpoint Mutual Information, and Independent Stress-Test of
Merged Route A Claims (cd2f / e8c8 / da68).
===================================================================================
Exp 3A (Empirical K-State HMM Surrogate Benchmark, K in {1, 2, 4, 8, 12, 16}):
  Fits genuine discrete K-state HMMs via scaled Baum-Welch EM strictly on each
  corpus's training split, generates 20 length-matched surrogate corpora per K,
  and tests whether real held-out sequences exceed K-state HMM surrogates on:
    (1) Mix-Slot (beyond fixed-slot sequential gain)
    (2) Tri > Bi (w=0.25 fixed-weight higher-order gain, auditing cd2f)
    (3) Bias-corrected long-range endpoint MI I(X_0; X_{L-1}) on L >= 4 sequences
  Benchmarked across 8 systems:
    - Positive Control: 7-Guild Zero-Order Mixture (must saturate to Z ~ 0 at K >= 8!)
    - Indus ICIT-641, Indus Mahadevan-M77, Indus Canon-229
    - Deciphered Natural Language: Ur III Sumerian Admin, Mycenaean Linear B
    - Real Non-Linguistic: Inka Khipu Color Clusters, European Heraldic Blazons

Exp 3B (Independent Stress-Test of cd2f/e8c8 4-Layer Suffix DAG & Pure-Stem Ablation):
  (i)  Tests whether an empirical K-state HMM (K=2, 4, 8, 16) fitted to Indus
       automatically reproduces cd2f/e8c8's Top-15 DAG purity (~85%) and right-
       anchoring asymmetry (+0.09);
  (ii) Pure non-closing stem ablation: strips all train-identified Top-15 closing
       signs (da68/cd2f) and tests whether remaining stem sequences (L >= 3) still
       exceed Markov-1 and K=8 / K=16 HMM surrogates.

Usage:
  python hmm_surrogate_and_route_a_stress_test.py --datadir .local-data --outdir .
"""

import argparse
import collections
import csv
import json
import math
import os
import random
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# Reuse exact loaders & evaluators from Pillar 2 script (same directory)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from indus_allograph_causality_and_nonling_boundary import (
    bwd_fwd_asymmetry,
    eval_models_on_test,
    fit_lm_counts,
    load_heraldry,
    load_indus_maps,
    load_khipu,
    load_linear_b,
    load_ur3_admin_and_seals,
    sample_markov1_surrogate,
    topk_dag_purity,
)


# ---------------------------------------------------------------------------
# Fast Vectorized Scaled Baum-Welch Discrete K-State HMM
# ---------------------------------------------------------------------------

def fit_discrete_hmm(train_seqs, K: int, rng_np: np.random.Generator, n_iter: int = 25, smooth: float = 1e-2):
    """Fit a discrete K-state HMM strictly on train_seqs via scaled Baum-Welch EM."""
    vocab = sorted(set(t for s in train_seqs for t in s))
    v2i = {w: i for i, w in enumerate(vocab)}
    V = len(vocab)
    encoded = [np.array([v2i[t] for t in s], dtype=np.int32) for s in train_seqs if len(s) >= 2]

    if K == 1:
        pi = np.array([1.0])
        A = np.array([[1.0]])
        B = np.full((1, V), smooth, dtype=np.float64)
        for seq in encoded:
            for x in seq:
                B[0, x] += 1.0
        B /= B.sum(axis=1, keepdims=True)
        return vocab, pi, A, B

    # Random Dirichlet initialization seeded deterministically
    pi = rng_np.dirichlet(np.full(K, 2.0))
    A = rng_np.dirichlet(np.full(K, 2.0), size=K)
    # Seed emissions weakly around empirical unigram + random Dirichlet perturbation
    emp = np.zeros(V, dtype=np.float64)
    for seq in encoded:
        np.add.at(emp, seq, 1.0)
    emp = (emp + 0.5) / (emp.sum() + 0.5 * V)
    B = np.array([0.5 * emp + 0.5 * rng_np.dirichlet(np.full(V, 0.5)) for _ in range(K)], dtype=np.float64)
    B /= B.sum(axis=1, keepdims=True)

    # Group sequences by length for fully vectorized forward-backward!
    by_len = collections.defaultdict(list)
    for seq in encoded:
        by_len[len(seq)].append(seq)
    len_batches = [(L, np.stack(arrs, axis=0)) for L, arrs in by_len.items()]

    for _ in range(n_iter):
        pi_acc = np.full(K, smooth, dtype=np.float64)
        A_acc = np.full((K, K), smooth, dtype=np.float64)
        B_acc = np.full((K, V), smooth, dtype=np.float64)

        for L, X in len_batches:
            N = X.shape[0]
            # Emission probabilities: E[t, n, k] = B[k, X[n, t]] -> shape (N, L, K)
            E = B[:, X].transpose(1, 2, 0)  # (N, L, K)

            alpha = np.empty((N, L, K), dtype=np.float64)
            scale = np.empty((N, L), dtype=np.float64)

            a0 = pi[None, :] * E[:, 0, :]
            s0 = np.maximum(a0.sum(axis=1, keepdims=True), 1e-300)
            alpha[:, 0, :] = a0 / s0
            scale[:, 0] = s0[:, 0]

            for t in range(1, L):
                at = (alpha[:, t - 1, :] @ A) * E[:, t, :]
                st = np.maximum(at.sum(axis=1, keepdims=True), 1e-300)
                alpha[:, t, :] = at / st
                scale[:, t] = st[:, 0]

            beta = np.empty((N, L, K), dtype=np.float64)
            beta[:, L - 1, :] = 1.0
            for t in range(L - 2, -1, -1):
                bt = (beta[:, t + 1, :] * E[:, t + 1, :]) @ A.T
                beta[:, t, :] = bt / np.maximum(scale[:, t + 1 : t + 2], 1e-300)

            gamma = alpha * beta
            gamma /= np.maximum(gamma.sum(axis=2, keepdims=True), 1e-300)

            pi_acc += gamma[:, 0, :].sum(axis=0)
            # Xi sum over n, t: sum_n alpha[n,t,i] * A[i,j] * E[n,t+1,j] * beta[n,t+1,j] / scale[n,t+1]
            for t in range(L - 1):
                right = (E[:, t + 1, :] * beta[:, t + 1, :]) / np.maximum(scale[:, t + 1 : t + 2], 1e-300)
                A_acc += (alpha[:, t, :].T @ right) * A
            # Emission accumulation
            flat_x = X.reshape(-1)
            flat_g = gamma.reshape(-1, K)
            for k in range(K):
                np.add.at(B_acc[k], flat_x, flat_g[:, k])

        pi = pi_acc / pi_acc.sum()
        A = A_acc / A_acc.sum(axis=1, keepdims=True)
        B = B_acc / B_acc.sum(axis=1, keepdims=True)

    return vocab, pi, A, B


def sample_hmm_sequences(vocab, pi, A, B, lengths, rng_np: np.random.Generator):
    """Sample sequences from fitted discrete HMM matching exact reference lengths."""
    K = len(pi)
    V = len(vocab)
    pi_cdf = np.cumsum(pi)
    A_cdf = np.cumsum(A, axis=1)
    B_cdf = np.cumsum(B, axis=1)
    pi_cdf[-1] = 1.0
    A_cdf[:, -1] = 1.0
    B_cdf[:, -1] = 1.0

    # Group by length for fast vectorized sampling
    by_len = collections.Counter(lengths)
    out = []
    for L, cnt in by_len.items():
        u_init = rng_np.random(cnt)
        st = np.searchsorted(pi_cdf, u_init)
        st = np.minimum(st, K - 1)
        seq_idx = np.empty((cnt, L), dtype=np.int32)
        for t in range(L):
            u_em = rng_np.random(cnt)
            # vectorized per-state searchsorted
            em = np.empty(cnt, dtype=np.int32)
            for k in range(K):
                mask = (st == k)
                if np.any(mask):
                    em[mask] = np.minimum(np.searchsorted(B_cdf[k], u_em[mask]), V - 1)
            seq_idx[:, t] = em
            if t < L - 1:
                u_tr = rng_np.random(cnt)
                nxt = np.empty(cnt, dtype=np.int32)
                for k in range(K):
                    mask = (st == k)
                    if np.any(mask):
                        nxt[mask] = np.minimum(np.searchsorted(A_cdf[k], u_tr[mask]), K - 1)
                st = nxt
        for row in seq_idx:
            out.append(tuple(vocab[i] for i in row))
    return out


def endpoint_mi_perm_centered(seqs, rng_py, min_len=4, n_perm=30):
    """Exact marginal-preserving permutation-centered mutual information I(X_0; X_{L-1}) in bits.
    Guaranteed ~0.000 bits for any i.i.d. (K=1) sequence regardless of vocabulary size V."""
    sub = [(s[0], s[-1]) for s in seqs if len(s) >= min_len]
    N = len(sub)
    if N < 10:
        return {"mi_raw": 0.0, "mi_net": 0.0, "mi_z": 0.0, "n": N}
    xs = [a for a, _ in sub]
    ys = [b for _, b in sub]
    cx = collections.Counter(xs)
    cy = collections.Counter(ys)

    def H(cnt):
        return -sum((v / N) * math.log2(v / N) for v in cnt.values())

    hx, hy = H(cx), H(cy)
    mi_raw = hx + hy - H(collections.Counter(sub))
    ys_shuf = list(ys)
    nulls = []
    for _ in range(n_perm):
        rng_py.shuffle(ys_shuf)
        nulls.append(hx + hy - H(collections.Counter(zip(xs, ys_shuf))))
    mu, sd = float(np.mean(nulls)), float(np.std(nulls))
    mi_net = float(mi_raw - mu)
    mi_z = mi_net / sd if sd > 1e-9 else 0.0
    return {"mi_raw": float(mi_raw), "mi_net": mi_net, "mi_z": mi_z, "n": N}


def make_synthetic_7guild_mixture(rng, n_tr=1080, n_te=1030):
    """
    Constructive Positive Control for HMM calibration:
    7 guilds, zero syntax (within each guild, all 5 slots are mutually independent!).
    Breaks Markov-1 at +22σ (Round 1), but MUST be absorbed by a K >= 7 HMM!
    """
    guilds = 7
    # Distinct per-guild vocabularies with slight overlap + dedicated closing hub per guild
    slot_vocabs = []
    for g in range(guilds):
        sv = []
        for pos in range(5):
            if pos == 4:
                # 80% guild hub, 20% shared outer suffix
                sv.append(([f"H{g}", "OUT1", "OUT2"], [0.80, 0.12, 0.08]))
            else:
                # 12 guild-biased signs + 8 shared signs
                toks = [f"G{g}_P{pos}_{i}" for i in range(12)] + [f"SH_P{pos}_{i}" for i in range(8)]
                probs = [0.75 / 12] * 12 + [0.25 / 8] * 8
                sv.append((toks, probs))
        slot_vocabs.append(sv)

    def gen(n):
        out = []
        for _ in range(n):
            g = rng.randrange(guilds)
            L = rng.choice([4, 5, 5, 6])
            seq = []
            for i in range(L):
                b = 0 if i == 0 else (4 if i == L - 1 else (1 if i == 1 else (3 if i == L - 2 else 2)))
                toks, probs = slot_vocabs[g][b]
                seq.append(rng.choices(toks, weights=probs, k=1)[0])
            out.append(tuple(seq))
        return out

    return gen(n_tr), gen(n_te)


def run_exp3a_hmm_benchmark(corpora, K_list, n_surr, rng_py, rng_np):
    """Fit K-state HMMs on train, generate n_surr surrogates, compare Real vs HMM_K."""
    results = {}
    for name, (tr, te) in corpora.items():
        # Real metrics
        lm_real = fit_lm_counts(tr)
        ev_real = eval_models_on_test(lm_real, te, lam_tri=0.25)
        mi_real = endpoint_mi_perm_centered(te, rng_py, min_len=4, n_perm=30)
        asym_real = bwd_fwd_asymmetry(tr, te)
        dag_real = topk_dag_purity(tr, te, K=15, n_perm=0)["purity"]

        # Exact Markov-1 baseline for Tri>Bi reference
        m1_tris = []
        for _ in range(n_surr):
            mtr, mte = sample_markov1_surrogate(tr, te, rng_py)
            m1_tris.append(eval_models_on_test(fit_lm_counts(mtr), mte, lam_tri=0.25)["Tri_gt_Bi_fix"])
        m1_mu, m1_sd = float(np.mean(m1_tris)), float(np.std(m1_tris))

        tr_lens = [len(s) for s in tr]
        te_lens = [len(s) for s in te]

        k_res = {}
        for K in K_list:
            vocab, pi, A, B = fit_discrete_hmm(tr, K=K, rng_np=rng_np, n_iter=24, smooth=1e-2)
            ms_s, tri_s, mi_s, asym_s, dag_s = [], [], [], [], []
            for _ in range(n_surr):
                str_s = sample_hmm_sequences(vocab, pi, A, B, tr_lens, rng_np)
                ste_s = sample_hmm_sequences(vocab, pi, A, B, te_lens, rng_np)
                ev_s = eval_models_on_test(fit_lm_counts(str_s), ste_s, lam_tri=0.25)
                ms_s.append(ev_s["Mix_Slot"])
                tri_s.append(ev_s["Tri_gt_Bi_fix"])
                mi_s.append(endpoint_mi_perm_centered(ste_s, rng_py, min_len=4, n_perm=15)["mi_net"])
                asym_s.append(bwd_fwd_asymmetry(str_s, ste_s))
                dag_s.append(topk_dag_purity(str_s, ste_s, K=15, n_perm=0)["purity"])

            def zstat(obs, arr):
                mu, sd = float(np.mean(arr)), float(np.std(arr))
                z = (obs - mu) / sd if sd > 1e-9 else 0.0
                p = (1 + sum(1 for x in arr if x >= obs)) / (len(arr) + 1)
                return {"hmm_mean": mu, "hmm_sd": sd, "excess": obs - mu, "z": z, "p": p}

            k_res[str(K)] = {
                "Mix_Slot": zstat(ev_real["Mix_Slot"], ms_s),
                "Tri_fix025": zstat(ev_real["Tri_gt_Bi_fix"], tri_s),
                "Endpoint_MI": zstat(mi_real["mi_net"], mi_s),
                "Asym_BF": zstat(asym_real, asym_s),
                "DAG_purity": zstat(dag_real, dag_s),
            }

        results[name] = {
            "n_train": len(tr), "n_test": len(te),
            "real": {
                "Mix_Slot": ev_real["Mix_Slot"],
                "Tri_fix025": ev_real["Tri_gt_Bi_fix"],
                "Tri_M1_excess": ev_real["Tri_gt_Bi_fix"] - m1_mu,
                "Tri_M1_z": (ev_real["Tri_gt_Bi_fix"] - m1_mu) / m1_sd if m1_sd > 1e-9 else 0.0,
                "Endpoint_MI_net": mi_real["mi_net"],
                "Endpoint_MI_perm_z": mi_real["mi_z"],
                "Endpoint_MI_n": mi_real["n"],
                "Asym_BF": asym_real,
                "DAG_purity": dag_real,
            },
            "by_K": k_res,
        }
        k16 = k_res[str(K_list[-1])]
        print(
            f"  {name:26s} | Real MS={ev_real['Mix_Slot']:+.3f} Tri={ev_real['Tri_gt_Bi_fix']:+.3f}(M1:{results[name]['real']['Tri_M1_z']:+.1f}σ) MI_net={mi_real['mi_net']:+.3f}({mi_real['mi_z']:+.1f}σ) DAG={dag_real:.3f} "
            f"|| vs HMM-16: MS_ex={k16['Mix_Slot']['excess']:+.3f}({k16['Mix_Slot']['z']:+.1f}σ) Tri_ex={k16['Tri_fix025']['excess']:+.3f}({k16['Tri_fix025']['z']:+.1f}σ) MI_ex={k16['Endpoint_MI']['excess']:+.3f}({k16['Endpoint_MI']['z']:+.1f}σ) DAG_hmm={k16['DAG_purity']['hmm_mean']:.3f}"
        )
    return results


def run_exp3b_pure_stem_ablation(indus_splits, rng_py, rng_np, n_surr=20):
    """
    Strip ALL Top-15 closing signs (identified strictly on train!) from Indus ICIT-641,
    Mahadevan-M77, and Canon-229, retain pure non-closing stems (L >= 3), and evaluate
    against BOTH exact Markov-1 AND K=8 / K=16 HMM surrogates!
    """
    out = {}
    for label in ["Indus ICIT-641", "Indus Mahadevan-M77", "Indus Canon-229"]:
        tr, te = indus_splits[label]
        fin = collections.Counter(s[-1] for s in tr if len(s) >= 2)
        top15 = set(k for k, _ in fin.most_common(15))
        tr_stem = [tuple(x for x in s if x not in top15) for s in tr]
        te_stem = [tuple(x for x in s if x not in top15) for s in te]
        tr_stem = [s for s in tr_stem if len(s) >= 3]
        te_stem = [s for s in te_stem if len(s) >= 3]
        # Deduplicate & enforce unseen
        tr_set = set(tr_stem)
        tr_stem = list(dict.fromkeys(tr_stem))
        te_stem = [s for s in dict.fromkeys(te_stem) if s not in tr_set]

        lm = fit_lm_counts(tr_stem)
        ev = eval_models_on_test(lm, te_stem, lam_tri=0.25)
        asym = bwd_fwd_asymmetry(tr_stem, te_stem)
        mi = endpoint_mi_perm_centered(te_stem, rng_py, min_len=3, n_perm=30)

        # Markov-1 null
        m1_tris = []
        for _ in range(n_surr):
            mtr, mte = sample_markov1_surrogate(tr_stem, te_stem, rng_py)
            m1_tris.append(eval_models_on_test(fit_lm_counts(mtr), mte, lam_tri=0.25)["Tri_gt_Bi_fix"])
        m1_mu, m1_sd = float(np.mean(m1_tris)), float(np.std(m1_tris))

        # HMM-8 & HMM-16 nulls
        tr_lens = [len(s) for s in tr_stem]
        te_lens = [len(s) for s in te_stem]
        hmm_out = {}
        for K in [8, 16]:
            vocab, pi, A, B = fit_discrete_hmm(tr_stem, K=K, rng_np=rng_np, n_iter=24, smooth=1e-2)
            ms_s, tri_s = [], []
            for _ in range(n_surr):
                s_tr = sample_hmm_sequences(vocab, pi, A, B, tr_lens, rng_np)
                s_te = sample_hmm_sequences(vocab, pi, A, B, te_lens, rng_np)
                r = eval_models_on_test(fit_lm_counts(s_tr), s_te, lam_tri=0.25)
                ms_s.append(r["Mix_Slot"])
                tri_s.append(r["Tri_gt_Bi_fix"])
            hmm_out[str(K)] = {
                "Mix_Slot_hmm": float(np.mean(ms_s)),
                "Mix_Slot_ex": ev["Mix_Slot"] - float(np.mean(ms_s)),
                "Mix_Slot_z": (ev["Mix_Slot"] - float(np.mean(ms_s))) / max(float(np.std(ms_s)), 1e-9),
                "Tri_hmm": float(np.mean(tri_s)),
                "Tri_ex": ev["Tri_gt_Bi_fix"] - float(np.mean(tri_s)),
                "Tri_z": (ev["Tri_gt_Bi_fix"] - float(np.mean(tri_s))) / max(float(np.std(tri_s)), 1e-9),
            }

        out[label] = {
            "n_train_stem": len(tr_stem), "n_test_stem": len(te_stem),
            "Slot": ev["Slot"], "Mix_Slot": ev["Mix_Slot"], "Asym_BF": asym,
            "Tri_fix025_raw": ev["Tri_gt_Bi_fix"],
            "Tri_M1_excess": ev["Tri_gt_Bi_fix"] - m1_mu,
            "Tri_M1_z": (ev["Tri_gt_Bi_fix"] - m1_mu) / max(m1_sd, 1e-9),
            "Endpoint_MI_net": mi["mi_net"],
            "Endpoint_MI_perm_z": mi["mi_z"],
            "vs_HMM": hmm_out,
        }
        print(
            f"  STEM {label:20s} (n={len(tr_stem)}/{len(te_stem)}) | MS={ev['Mix_Slot']:+.4f} Asym={asym:+.4f} "
            f"Tri_M1_ex={ev['Tri_gt_Bi_fix']-m1_mu:+.4f}({out[label]['Tri_M1_z']:+.1f}σ) "
            f"| vs HMM-16: MS_z={hmm_out['16']['Mix_Slot_z']:+.1f}σ Tri_z={hmm_out['16']['Tri_z']:+.1f}σ"
        )
    return out


def make_figure(res3a, res3b, K_list, outpath):
    fig, axes = plt.subplots(1, 3, figsize=(16.0, 5.2), dpi=160)

    # Panel A: Excess Mix-Slot (Real - HMM_K) vs K across systems
    ax = axes[0]
    plot_specs = [
        ("7-Guild Zero-Order (Ctrl)", "#6c757d", "--", "x"),
        ("Indus ICIT-641", "#c1121f", "-", "o"),
        ("Indus Mahadevan-M77", "#e63946", "-", "^"),
        ("Indus Canon-229", "#ff758f", "-", "D"),
        ("Ur III Sumerian Admin", "#1d3557", "-", "s"),
        ("Linear B Greek Words", "#457b9d", "-", "P"),
        ("Inka Khipu Color Clusters", "#e9c46a", "-.", "v"),
        ("European Heraldic Blazons", "#2a9d8f", "-.", "*"),
    ]
    for nm, col, ls, mk in plot_specs:
        if nm not in res3a:
            continue
        ys = [res3a[nm]["by_K"][str(K)]["Mix_Slot"]["excess"] for K in K_list]
        ax.plot(K_list, ys, linestyle=ls, marker=mk, color=col, linewidth=1.8, markersize=6, label=nm)
    ax.axhline(0, color="#000000", linewidth=0.9, linestyle=":")
    ax.set_xlabel("HMM Latent States (K)")
    ax.set_ylabel("Excess Mix-Slot: Real - HMM_K (bits/sign)")
    ax.set_title("A. Mix-Slot Residual Over K-State HMM", fontsize=10, fontweight="bold")
    ax.set_xticks(K_list)
    ax.legend(fontsize=6.8, loc="upper right")
    ax.grid(alpha=0.25)

    # Panel B: Excess Tri > Bi (Real - HMM_K) vs K (Directly Auditing cd2f!)
    ax = axes[1]
    for nm, col, ls, mk in plot_specs:
        if nm not in res3a:
            continue
        ys = [res3a[nm]["by_K"][str(K)]["Tri_fix025"]["excess"] for K in K_list]
        ax.plot(K_list, ys, linestyle=ls, marker=mk, color=col, linewidth=1.8, markersize=6, label=nm)
    ax.axhline(0, color="#000000", linewidth=0.9, linestyle=":")
    ax.set_xlabel("HMM Latent States (K)")
    ax.set_ylabel("Excess Tri>Bi (w=0.25): Real - HMM_K (bits)")
    ax.set_title("B. Higher-Order Tri>Bi Residual Over K-State HMM", fontsize=10, fontweight="bold")
    ax.set_xticks(K_list)
    ax.grid(alpha=0.25)

    # Panel C: Does HMM-16 Reproduce Indus DAG & Right-Anchoring + Pure-Stem Residual?
    ax = axes[2]
    cats = ["Indus ICIT\nDAG Purity", "Indus M77\nDAG Purity", "Indus ICIT\nAsym (×5)", "Indus M77\nAsym (×5)",
            "Pure Stem\nICIT MS", "Pure Stem\nM77 MS"]
    real_vals = [
        res3a["Indus ICIT-641"]["real"]["DAG_purity"],
        res3a["Indus Mahadevan-M77"]["real"]["DAG_purity"],
        5.0 * res3a["Indus ICIT-641"]["real"]["Asym_BF"],
        5.0 * res3a["Indus Mahadevan-M77"]["real"]["Asym_BF"],
        res3b["Indus ICIT-641"]["Mix_Slot"],
        res3b["Indus Mahadevan-M77"]["Mix_Slot"],
    ]
    hmm16_vals = [
        res3a["Indus ICIT-641"]["by_K"]["16"]["DAG_purity"]["hmm_mean"],
        res3a["Indus Mahadevan-M77"]["by_K"]["16"]["DAG_purity"]["hmm_mean"],
        5.0 * res3a["Indus ICIT-641"]["by_K"]["16"]["Asym_BF"]["hmm_mean"],
        5.0 * res3a["Indus Mahadevan-M77"]["by_K"]["16"]["Asym_BF"]["hmm_mean"],
        res3b["Indus ICIT-641"]["vs_HMM"]["16"]["Mix_Slot_hmm"],
        res3b["Indus Mahadevan-M77"]["vs_HMM"]["16"]["Mix_Slot_hmm"],
    ]
    x = np.arange(len(cats))
    w = 0.34
    ax.bar(x - w / 2, real_vals, w, color="#c1121f", label="Real Indus (Held-Out MohD)")
    ax.bar(x + w / 2, hmm16_vals, w, color="#457b9d", alpha=0.85, label="Empirical K=16 HMM Surrogate")
    ax.axhline(0, color="#000000", linewidth=0.7)
    ax.set_xticks(x)
    ax.set_xticklabels(cats, fontsize=7.6)
    ax.set_ylabel("Metric Value (DAG / 5×Asym / Stem Mix-Slot)")
    ax.set_title("C. What K=16 HMM Captures vs Pure-Stem Residual", fontsize=10, fontweight="bold")
    ax.legend(fontsize=7.3, loc="upper right")
    ax.grid(axis="y", alpha=0.25)

    plt.tight_layout()
    plt.savefig(outpath, dpi=160)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--datadir", default=".local-data")
    ap.add_argument("--outdir", default=".local-data/out_p3")
    ap.add_argument("--n-surr", type=int, default=20)
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    rng_py = random.Random(20261231)
    rng_np = np.random.default_rng(20261231)

    indus = load_indus_maps(args.datadir)
    khipu_col, _ = load_khipu(args.datadir)
    heraldry = load_heraldry(args.datadir)
    ur3_adm, _ = load_ur3_admin_and_seals(args.datadir)
    linb = load_linear_b(args.datadir)
    synth_7g = make_synthetic_7guild_mixture(rng_py, n_tr=1080, n_te=1030)

    corpora = {
        "7-Guild Zero-Order (Ctrl)": synth_7g,
        "Indus ICIT-641": indus["splits"]["Indus ICIT-641"],
        "Indus Mahadevan-M77": indus["splits"]["Indus Mahadevan-M77"],
        "Indus Canon-229": indus["splits"]["Indus Canon-229"],
        "Ur III Sumerian Admin": ur3_adm,
        "Linear B Greek Words": linb,
        "Inka Khipu Color Clusters": khipu_col,
        "European Heraldic Blazons": heraldry,
    }

    K_list = [1, 2, 4, 8, 12, 16]
    print("Running Exp 3A: Empirical K-State HMM Surrogate Benchmark (K=1..16)...")
    res3a = run_exp3a_hmm_benchmark(corpora, K_list, args.n_surr, rng_py, rng_np)

    print("\nRunning Exp 3B: Pure Non-Closing Stem Ablation (Top-15 Closing Signs Stripped)...")
    res3b = run_exp3b_pure_stem_ablation(indus["splits"], rng_py, rng_np, n_surr=args.n_surr)

    out = {"K_list": K_list, "n_surr": args.n_surr, "exp3a_hmm_benchmark": res3a, "exp3b_pure_stem_ablation": res3b}
    with open(os.path.join(args.outdir, "hmm_surrogate_stress_results.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, ensure_ascii=False)

    with open(os.path.join(args.outdir, "hmm_surrogate_summary.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["system", "K", "Real_MS", "HMM_MS", "MS_ex", "MS_Z", "Real_Tri", "HMM_Tri", "Tri_ex", "Tri_Z", "Real_MI", "HMM_MI", "MI_Z", "Real_DAG", "HMM_DAG", "Real_Asym", "HMM_Asym"])
        for nm, d in res3a.items():
            r = d["real"]
            for K in K_list:
                bk = d["by_K"][str(K)]
                w.writerow([
                    nm, K,
                    round(r["Mix_Slot"], 4), round(bk["Mix_Slot"]["hmm_mean"], 4), round(bk["Mix_Slot"]["excess"], 4), round(bk["Mix_Slot"]["z"], 2),
                    round(r["Tri_fix025"], 4), round(bk["Tri_fix025"]["hmm_mean"], 4), round(bk["Tri_fix025"]["excess"], 4), round(bk["Tri_fix025"]["z"], 2),
                    round(r["Endpoint_MI_net"], 4), round(bk["Endpoint_MI"]["hmm_mean"], 4), round(bk["Endpoint_MI"]["z"], 2),
                    round(r["DAG_purity"], 4), round(bk["DAG_purity"]["hmm_mean"], 4),
                    round(r["Asym_BF"], 4), round(bk["Asym_BF"]["hmm_mean"], 4),
                ])

    make_figure(res3a, res3b, K_list, os.path.join(args.outdir, "fig3_hmm_surrogate_and_stem_ablation.png"))
    print("Saved Pillar 3 results and figure.")


if __name__ == "__main__":
    main()
