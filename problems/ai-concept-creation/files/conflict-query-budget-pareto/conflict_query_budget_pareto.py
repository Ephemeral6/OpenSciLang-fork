#!/usr/bin/env python3
"""Fixed Total Query-Budget Pareto Frontier: Uniform vs. Symmetric Conflict Screening.

Directly answers the Open Problem of `conflict-matched-slice-size`:
  "When a verifier does NOT have a free oracle generator and must pay 1 query
   per candidate test input (so screening 1 symmetric selector-conflict row
   `(A!=B) & (x1!=x2) & (x4!=x5)` costs ~8x as many queries as 1 uniform row),
   which strategy dominates on exact Mann-Whitney ROC-AUC & TPR@5%FPR at a
   FIXED total evaluation query budget Q in {128, 256, 512, 1024, 2048}?"

Self-contained pure NumPy implementation on the exact same 32 paired seed
blocks (310001..310032), widths {64, 256}, probe budgets {16, 64, 256}, and
5 shared-init 1-hidden-layer ReLU histories as `conflict-matched-slice-size`.
Compares:
  - `uniform_Q`: evaluates on all Q queried held-out rows
  - `sym_from_Q`: queries Q rows, discards non-conflict rows (~7/8), evaluates on the ~Q/8 retained sym rows
  - `ab_from_Q`: queries Q rows, discards A==B rows (~1/2), evaluates on the ~Q/2 retained A!=B rows
"""

from __future__ import annotations

import json
import math
import time
from typing import Dict, List, Tuple

import numpy as np


def make_dataset(rng: np.random.Generator, n_total: int) -> Tuple[np.ndarray, Dict[str, np.ndarray]]:
    X = rng.choice([-1.0, 1.0], size=(n_total, 12))
    A = np.where(X[:, 0] > 0, X[:, 1], X[:, 2])
    B = np.where(X[:, 3] > 0, X[:, 4], X[:, 5])
    C = np.where(X[:, 6] > 0, X[:, 7], X[:, 8])
    return X, {"A": A, "B": B, "C": C, "x1": X[:, 1], "x2": X[:, 2], "x9": X[:, 9]}


def relu(z: np.ndarray) -> np.ndarray:
    return np.maximum(0.0, z)


def train_one_layer_relu(
    X: np.ndarray,
    Y: np.ndarray,
    W1_init: np.ndarray,
    steps: int = 220,
    batch_size: int = 128,
    lr: float = 0.015,
    rng_seed: int = 0,
) -> np.ndarray:
    rng = np.random.default_rng(rng_seed)
    n, _ = X.shape
    h_dim = W1_init.shape[1]
    W1 = W1_init.copy()
    W2 = np.zeros((h_dim, 2), dtype=np.float64)
    m1 = np.zeros_like(W1); v1 = np.zeros_like(W1)
    m2 = np.zeros_like(W2); v2 = np.zeros_like(W2)
    b1, b2, eps = 0.9, 0.999, 1e-8
    for t in range(1, steps + 1):
        idx = rng.integers(0, n, size=batch_size)
        xb, yb = X[idx], Y[idx]
        pre = xb @ W1
        h = np.maximum(0.0, pre)
        err = (h @ W2 - yb) * (2.0 / batch_size)
        gW2 = h.T @ err
        gW1 = xb.T @ ((err @ W2.T) * (pre > 0.0))
        m1 = b1 * m1 + (1 - b1) * gW1; v1 = b2 * v1 + (1 - b2) * (gW1 * gW1)
        m2 = b1 * m2 + (1 - b1) * gW2; v2 = b2 * v2 + (1 - b2) * (gW2 * gW2)
        c1, c2 = 1 - b1 ** t, 1 - b2 ** t
        W1 -= lr * (m1 / c1) / (np.sqrt(v1 / c2) + eps)
        W2 -= lr * (m2 / c1) / (np.sqrt(v2 / c2) + eps)
    return W1


def fit_ridge_hard_acc(H_tr: np.ndarray, y_tr: np.ndarray, H_te: np.ndarray, y_te: np.ndarray, lam: float = 1e-3) -> np.ndarray:
    n, d = H_tr.shape
    if n < d:
        K = H_tr @ H_tr.T + (n * lam) * np.eye(n)
        scores = H_te @ (H_tr.T @ np.linalg.solve(K, y_tr))
    else:
        scores = H_te @ np.linalg.solve(H_tr.T @ H_tr + (n * lam) * np.eye(d), H_tr.T @ y_tr)
    return (np.where(scores >= 0.0, 1.0, -1.0) == y_te).astype(np.float64)


def exact_auc(pos: np.ndarray, neg: np.ndarray) -> float:
    diff = pos[:, None] - neg[None, :]
    return float(((diff > 1e-12).astype(np.float64) + 0.5 * (np.abs(diff) <= 1e-12).astype(np.float64)).mean())


def tpr_at_fpr_05(pos: np.ndarray, neg: np.ndarray) -> float:
    neg_sorted = np.sort(neg)
    tau = float(neg_sorted[len(neg) - 1 - int(math.floor(0.05 * len(neg)))])
    return round(float((pos > tau + 1e-12).mean()), 4)


def main() -> int:
    t0 = time.time()
    n_blocks = 32
    widths = (64, 256)
    n_probes = (16, 64, 256)
    q_budgets = (128, 256, 512, 1024, 2048)
    histories = ("H_A", "H_B", "H_comp", "H_unrel", "H_rand")
    strategies = ("uniform_Q", "ab_from_Q", "sym_from_Q")
    n_total = 1024 + 256 + 2048

    raw: Dict[str, Dict[str, List[float]]] = {}
    retained_counts: Dict[str, List[int]] = {f"Q={Q}|{s}": [] for Q in q_budgets for s in strategies}
    for w in widths:
        for np_ in n_probes:
            for Q in q_budgets:
                for s in strategies:
                    raw[f"w={w}|n={np_}|Q={Q}|{s}"] = {h: [] for h in ("pos", "H_comp", "H_unrel", "H_rand")}

    for blk in range(n_blocks):
        seed = 310001 + blk
        rng = np.random.default_rng(seed)
        X_all, lab = make_dataset(rng, n_total=n_total)
        X_pre, X_prb, X_tst = X_all[:1024], X_all[1024:1280], X_all[1280:]
        y_pre = {k: v[:1024] for k, v in lab.items()}
        y_prb = {k: v[1024:1280] for k, v in lab.items()}
        y_tst = {k: v[1280:] for k, v in lab.items()}

        m_ab = y_tst["A"] != y_tst["B"]
        m_sym = m_ab & (y_tst["x1"] != y_tst["x2"]) & (X_tst[:, 4] != X_tst[:, 5])
        for Q in q_budgets:
            retained_counts[f"Q={Q}|uniform_Q"].append(Q)
            retained_counts[f"Q={Q}|ab_from_Q"].append(int(m_ab[:Q].sum()))
            retained_counts[f"Q={Q}|sym_from_Q"].append(int(m_sym[:Q].sum()))
            assert m_sym[:Q].sum() >= 5, f"blk={blk} Q={Q} too few sym rows"

        for w in widths:
            rng_w = np.random.default_rng(seed + w * 100)
            W1_init = rng_w.normal(0.0, 1.0 / math.sqrt(12.0), size=(12, w))
            W_map = {
                "H_A": train_one_layer_relu(X_pre, np.stack([y_pre["A"], y_pre["C"]], axis=1), W1_init, rng_seed=seed + 1),
                "H_B": train_one_layer_relu(X_pre, np.stack([y_pre["B"], y_pre["C"]], axis=1), W1_init, rng_seed=seed + 2),
                "H_comp": train_one_layer_relu(X_pre, np.stack([y_pre["x1"], y_pre["x2"]], axis=1), W1_init, rng_seed=seed + 3),
                "H_unrel": train_one_layer_relu(X_pre, np.stack([y_pre["C"], y_pre["x9"]], axis=1), W1_init, rng_seed=seed + 4),
                "H_rand": W1_init.copy(),
            }

            def norm_h(X_in: np.ndarray, W: np.ndarray) -> np.ndarray:
                H = relu(X_in @ W)
                nrm = np.linalg.norm(H, axis=1, keepdims=True)
                return H / np.where(nrm > 1e-12, nrm, 1.0)

            H_prb = {h: norm_h(X_prb, W_map[h]) for h in histories}
            H_tst = {h: norm_h(X_tst, W_map[h]) for h in histories}

            for np_ in n_probes:
                sl = slice(0, np_)
                for h in histories:
                    hits_A = fit_ridge_hard_acc(H_prb[h][sl], y_prb["A"][sl], H_tst[h], y_tst["A"])
                    hits_B = fit_ridge_hard_acc(H_prb[h][sl], y_prb["B"][sl], H_tst[h], y_tst["B"])
                    for Q in q_budgets:
                        hA, hB = hits_A[:Q], hits_B[:Q]
                        for s, mk in (("uniform_Q", None), ("ab_from_Q", m_ab[:Q]), ("sym_from_Q", m_sym[:Q])):
                            if mk is None:
                                ga, gb = float(hA.mean()), float(hB.mean())
                            else:
                                ga, gb = float(hA[mk].mean()), float(hB[mk].mean())
                            key = f"w={w}|n={np_}|Q={Q}|{s}"
                            if h == "H_A":
                                raw[key]["pos"].append(ga - gb)
                            elif h == "H_B":
                                raw[key]["pos"].append(gb - ga)
                            else:
                                raw[key][h].append(abs(ga - gb))

    # Summarize winners & metrics
    summary = {}
    win_counts = {s: 0 for s in strategies}
    for w in widths:
        for np_ in n_probes:
            for Q in q_budgets:
                best_s = None
                best_auc = -1.0
                for s in strategies:
                    key = f"w={w}|n={np_}|Q={Q}|{s}"
                    pos = np.array(raw[key]["pos"])
                    hc = np.array(raw[key]["H_comp"])
                    hu = np.array(raw[key]["H_unrel"])
                    hr = np.array(raw[key]["H_rand"])
                    h_null = np.concatenate([hu, hr])
                    au_c = exact_auc(pos, hc)
                    au_u = exact_auc(pos, hu)
                    au_r = exact_auc(pos, hr)
                    mean_auc = (au_c + au_u + au_r) / 3.0
                    if mean_auc > best_auc:
                        best_auc = mean_auc
                        best_s = s
                    summary[key] = {
                        "mean_retained_rows": round(float(np.mean(retained_counts[f"Q={Q}|{s}"])), 1),
                        "auc_vs_comp": round(au_c, 4),
                        "auc_vs_unrel": round(au_u, 4),
                        "auc_vs_rand": round(au_r, 4),
                        "mean_auc_3ctrl": round(mean_auc, 4),
                        "tpr05_vs_null": tpr_at_fpr_05(pos, h_null),
                    }
                if best_s is not None:
                    win_counts[best_s] += 1

    out = {
        "meta": {
            "n_blocks": n_blocks,
            "widths": list(widths),
            "n_probes": list(n_probes),
            "q_budgets": list(q_budgets),
            "strategies": list(strategies),
            "winner_counts_mean_auc_over_30_cells": win_counts,
            "elapsed_s": round(time.time() - t0, 2),
            "numpy_version": np.__version__,
        },
        "summary": summary,
    }
    print(json.dumps(out, ensure_ascii=False, indent=2))
    print("QUERY_BUDGET_PARETO_DONE")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
