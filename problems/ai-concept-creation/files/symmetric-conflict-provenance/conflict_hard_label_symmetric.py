#!/usr/bin/env python3
"""Standalone Symmetric Selector-Conflict Follow-Up to `hard-label-conflict-provenance`.

Tests whether enforcing SYMMETRIC selector-conflict filtering:
  - `conflict_AB_sym`: (A != B) & (x1 != x2) & (x4 != x5)
eliminates the asymmetric difficulty bias observed with `conflict_AB_x1_ne_x2`,
where filtering only A's inputs slashed `comp_fp` at w=64, n=64 (22/32 -> 11/32)
but inflated `unrel_fp` (4/32 -> 22/32) and `rand_fp` (1/32 -> 17/32).

Uses the exact same 32 paired blocks, 2 widths {64, 256}, 4 probe budgets
{16, 64, 256, 1024}, threshold 0.10, and seed scheme (310001 + blk) as
`conflict_hard_label_provenance.py` so every number is directly comparable.
Self-contained pure NumPy implementation (zero local imports).
"""

from __future__ import annotations

import json
import math
import time
from typing import Dict, Tuple

import numpy as np


def make_dataset(rng: np.random.Generator, n_total: int = 4096) -> Tuple[np.ndarray, Dict[str, np.ndarray]]:
    X = rng.choice([-1.0, 1.0], size=(n_total, 12))
    A = np.where(X[:, 0] > 0, X[:, 1], X[:, 2])
    B = np.where(X[:, 3] > 0, X[:, 4], X[:, 5])
    C = np.where(X[:, 6] > 0, X[:, 7], X[:, 8])
    labels = {
        "A": A,
        "B": B,
        "C": C,
        "x1": X[:, 1],
        "x2": X[:, 2],
        "x9": X[:, 9],
    }
    return X, labels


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
        xb = X[idx]
        yb = Y[idx]
        pre = xb @ W1
        h = np.maximum(0.0, pre)
        pred = h @ W2
        err = (pred - yb) * (2.0 / batch_size)
        gW2 = h.T @ err
        dh = err @ W2.T
        dpre = dh * (pre > 0.0)
        gW1 = xb.T @ dpre

        m1 = b1 * m1 + (1 - b1) * gW1
        v1 = b2 * v1 + (1 - b2) * (gW1 * gW1)
        m2 = b1 * m2 + (1 - b1) * gW2
        v2 = b2 * v2 + (1 - b2) * (gW2 * gW2)
        c1 = 1 - b1 ** t
        c2 = 1 - b2 ** t
        W1 -= lr * (m1 / c1) / (np.sqrt(v1 / c2) + eps)
        W2 -= lr * (m2 / c1) / (np.sqrt(v2 / c2) + eps)
    return W1


def fit_ridge_hard_acc(
    H_tr: np.ndarray,
    y_tr: np.ndarray,
    H_te: np.ndarray,
    y_te: np.ndarray,
    lam: float = 1e-3,
) -> np.ndarray:
    n, d = H_tr.shape
    if n < d:
        K = H_tr @ H_tr.T + (n * lam) * np.eye(n)
        alpha = np.linalg.solve(K, y_tr)
        scores = H_te @ (H_tr.T @ alpha)
    else:
        A_mat = H_tr.T @ H_tr + (n * lam) * np.eye(d)
        w = np.linalg.solve(A_mat, H_tr.T @ y_tr)
        scores = H_te @ w
    preds = np.where(scores >= 0.0, 1.0, -1.0)
    return (preds == y_te).astype(np.float64)


def decide(acc_a: float, acc_b: float, thresh: float = 0.10) -> str:
    if acc_a - acc_b >= thresh:
        return "A"
    if acc_b - acc_a >= thresh:
        return "B"
    return "unresolved"


def run_symmetric(
    n_blocks: int = 32,
    widths: Tuple[int, ...] = (64, 256),
    n_probes: Tuple[int, ...] = (16, 64, 256, 1024),
) -> Dict:
    t0 = time.time()
    histories = ("H_A", "H_B", "H_comp", "H_unrel", "H_rand")
    protocols = ("uniform", "conflict_AB", "conflict_AB_x1_ne_x2", "conflict_AB_sym")
    thresh = 0.10

    stats: Dict = {}
    G_acc: Dict = {}
    for w in widths:
        for np_ in n_probes:
            for pr in protocols:
                key = f"w={w}|n={np_}|{pr}"
                stats[key] = {
                    h: {"A": 0, "B": 0, "unresolved": 0, "accA_sum": 0.0, "accB_sum": 0.0}
                    for h in histories
                }
                G_acc[key] = []

    mask_counts = {pr: [] for pr in protocols}

    for blk in range(n_blocks):
        seed = 310001 + blk
        rng = np.random.default_rng(seed)
        X_all, lab = make_dataset(rng, n_total=4096)
        X_pre = X_all[:1024]
        X_prb = X_all[1024:2560]
        X_tst = X_all[2560:]

        y_pre = {k: v[:1024] for k, v in lab.items()}
        y_prb = {k: v[1024:2560] for k, v in lab.items()}
        y_tst = {k: v[2560:] for k, v in lab.items()}
        x4_tst = X_tst[:, 4]
        x5_tst = X_tst[:, 5]

        m_unif = np.ones(len(X_tst), dtype=bool)
        m_conf_ab = y_tst["A"] != y_tst["B"]
        m_conf_asym = m_conf_ab & (y_tst["x1"] != y_tst["x2"])
        m_conf_sym = m_conf_asym & (x4_tst != x5_tst)
        assert m_conf_sym.sum() > 80

        masks = {
            "uniform": m_unif,
            "conflict_AB": m_conf_ab,
            "conflict_AB_x1_ne_x2": m_conf_asym,
            "conflict_AB_sym": m_conf_sym,
        }
        for pr in protocols:
            mask_counts[pr].append(int(masks[pr].sum()))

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
                nrm = np.where(nrm > 1e-12, nrm, 1.0)
                return H / nrm

            H_prb_map = {h: norm_h(X_prb, W_map[h]) for h in histories}
            H_tst_map = {h: norm_h(X_tst, W_map[h]) for h in histories}

            for np_ in n_probes:
                p_idx = slice(0, np_)
                ra_vals: Dict = {}
                rb_vals: Dict = {}
                for h in histories:
                    hits_A = fit_ridge_hard_acc(H_prb_map[h][p_idx], y_prb["A"][p_idx], H_tst_map[h], y_tst["A"])
                    hits_B = fit_ridge_hard_acc(H_prb_map[h][p_idx], y_prb["B"][p_idx], H_tst_map[h], y_tst["B"])
                    for pr in protocols:
                        mk = masks[pr]
                        acc_a = float(hits_A[mk].mean())
                        acc_b = float(hits_B[mk].mean())
                        key = f"w={w}|n={np_}|{pr}"
                        st = stats[key][h]
                        st[decide(acc_a, acc_b, thresh)] += 1
                        st["accA_sum"] += acc_a
                        st["accB_sum"] += acc_b
                        if h in ("H_A", "H_B"):
                            ra_vals.setdefault(pr, {})[h] = acc_a
                            rb_vals.setdefault(pr, {})[h] = acc_b

                for pr in protocols:
                    key = f"w={w}|n={np_}|{pr}"
                    g = 0.5 * (
                        (ra_vals[pr]["H_A"] - rb_vals[pr]["H_A"])
                        + (rb_vals[pr]["H_B"] - ra_vals[pr]["H_B"])
                    )
                    G_acc[key].append(g)

    summary = {}
    for w in widths:
        for np_ in n_probes:
            for pr in protocols:
                key = f"w={w}|n={np_}|{pr}"
                st = stats[key]
                direct_ok = st["H_A"]["A"] + st["H_B"]["B"]
                direct_unres = st["H_A"]["unresolved"] + st["H_B"]["unresolved"]
                comp_fp = st["H_comp"]["A"] + st["H_comp"]["B"]
                unrel_fp = st["H_unrel"]["A"] + st["H_unrel"]["B"]
                rand_fp = st["H_rand"]["A"] + st["H_rand"]["B"]
                g_mean = float(np.mean(G_acc[key]))
                summary[key] = {
                    "G_mean": round(g_mean, 4),
                    "direct_correct": f"{direct_ok}/{2*n_blocks}",
                    "direct_correct_rate": round(direct_ok / (2 * n_blocks), 4),
                    "direct_unresolved": f"{direct_unres}/{2*n_blocks}",
                    "comp_fp": f"{comp_fp}/{n_blocks}",
                    "comp_fp_rate": round(comp_fp / n_blocks, 4),
                    "unrel_fp": f"{unrel_fp}/{n_blocks}",
                    "rand_fp": f"{rand_fp}/{n_blocks}",
                    "H_A_accA_mean": round(st["H_A"]["accA_sum"] / n_blocks, 4),
                    "H_A_accB_mean": round(st["H_A"]["accB_sum"] / n_blocks, 4),
                    "H_comp_accA_mean": round(st["H_comp"]["accA_sum"] / n_blocks, 4),
                    "H_comp_accB_mean": round(st["H_comp"]["accB_sum"] / n_blocks, 4),
                    "H_unrel_accA_mean": round(st["H_unrel"]["accA_sum"] / n_blocks, 4),
                    "H_unrel_accB_mean": round(st["H_unrel"]["accB_sum"] / n_blocks, 4),
                }

    return {
        "meta": {
            "n_blocks": n_blocks,
            "widths": list(widths),
            "n_probes": list(n_probes),
            "threshold": thresh,
            "mean_mask_sizes": {k: round(float(np.mean(v)), 1) for k, v in mask_counts.items()},
            "relation": "3-input balanced MUX (non-parity): A=x1 if x0==1 else x2; B=x4 if x3==1 else x5",
            "elapsed_s": round(time.time() - t0, 2),
            "numpy_version": np.__version__,
        },
        "summary": summary,
    }


def main() -> int:
    rep = run_symmetric(n_blocks=32, widths=(64, 256), n_probes=(16, 64, 256, 1024))
    print(json.dumps(rep, ensure_ascii=False, indent=2))
    print("CONFLICT_HARD_LABEL_SYM_DONE")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
