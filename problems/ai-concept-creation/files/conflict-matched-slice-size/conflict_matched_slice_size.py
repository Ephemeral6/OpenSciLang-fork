#!/usr/bin/env python3
"""Matched-Sample-Size Slice Separation Test (Pure NumPy CPU).

Directly answers the Open Problem of `conflict-roc-recalibration`:
  "Hold the evaluated slice size STRICTLY EQUAL at 1,536 rows for BOTH
   `uniform` and `conflict_AB_sym` (drawing a large held-out test pool of
   16,384 rows per block) to cleanly separate inherent slice information
   value from the 8x sample-size penalty."

Uses the exact same 32 paired blocks (310001..310032), widths {64, 256},
4 probe budgets {16, 64, 256, 1024}, and 5 shared-init 1-hidden-layer ReLU
histories. Compares `uniform (1536 rows)` vs `conflict_AB_sym (1536 rows)` vs
`conflict_AB_sym (189 rows, downsampled control matching prior study)` on
exact Mann-Whitney ROC-AUC and TPR@5%FPR.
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
        pred = h @ W2
        err = (pred - yb) * (2.0 / batch_size)
        gW2 = h.T @ err
        dpre = (err @ W2.T) * (pre > 0.0)
        gW1 = xb.T @ dpre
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
        alpha = np.linalg.solve(K, y_tr)
        scores = H_te @ (H_tr.T @ alpha)
    else:
        A_mat = H_tr.T @ H_tr + (n * lam) * np.eye(d)
        w = np.linalg.solve(A_mat, H_tr.T @ y_tr)
        scores = H_te @ w
    return (np.where(scores >= 0.0, 1.0, -1.0) == y_te).astype(np.float64)


def exact_auc(pos: np.ndarray, neg: np.ndarray) -> float:
    diff = pos[:, None] - neg[None, :]
    return float(((diff > 1e-12).astype(np.float64) + 0.5 * (np.abs(diff) <= 1e-12).astype(np.float64)).mean())


def tpr_at_fpr_05(pos: np.ndarray, neg: np.ndarray) -> Tuple[float, float]:
    neg_sorted = np.sort(neg)
    k_allow = int(math.floor(0.05 * len(neg)))
    tau = float(neg_sorted[len(neg) - 1 - k_allow])
    tpr = float((pos > tau + 1e-12).mean())
    return round(tpr, 4), round(tau, 4)


def main() -> int:
    t0 = time.time()
    n_blocks = 32
    widths = (64, 256)
    n_probes = (16, 64, 256, 1024)
    histories = ("H_A", "H_B", "H_comp", "H_unrel", "H_rand")
    protocols = ("uniform_1536", "sym_189", "sym_1536")
    # Pretrain=1024, probe=1536, test_pool=16384 (~2048 sym rows -> slice exact 1536!)
    n_total = 1024 + 1536 + 16384

    raw: Dict[str, Dict[str, List[float]]] = {}
    for w in widths:
        for np_ in n_probes:
            for pr in protocols:
                raw[f"w={w}|n={np_}|{pr}"] = {h: [] for h in ("pos", "H_comp", "H_unrel", "H_rand")}

    min_sym_avail = 10**9
    for blk in range(n_blocks):
        seed = 310001 + blk
        rng = np.random.default_rng(seed)
        X_all, lab = make_dataset(rng, n_total=n_total)
        X_pre, X_prb, X_tst = X_all[:1024], X_all[1024:2560], X_all[2560:]
        y_pre = {k: v[:1024] for k, v in lab.items()}
        y_prb = {k: v[1024:2560] for k, v in lab.items()}
        y_tst = {k: v[2560:] for k, v in lab.items()}

        sym_idx = np.flatnonzero(
            (y_tst["A"] != y_tst["B"])
            & (y_tst["x1"] != y_tst["x2"])
            & (X_tst[:, 4] != X_tst[:, 5])
        )
        min_sym_avail = min(min_sym_avail, int(len(sym_idx)))
        assert len(sym_idx) >= 1536, f"block {blk} had only {len(sym_idx)} sym rows"

        # Fixed index sets (exact 1536 rows vs exact 189 rows)
        idx_map = {
            "uniform_1536": np.arange(1536),
            "sym_189": sym_idx[:189],
            "sym_1536": sym_idx[:1536],
        }
        # Only evaluate union of needed rows to stay fast
        eval_rows = np.unique(np.concatenate([idx_map["uniform_1536"], idx_map["sym_1536"]]))
        row_to_local = {int(r): i for i, r in enumerate(eval_rows)}
        loc_map = {k: np.array([row_to_local[int(r)] for r in v], dtype=np.int64) for k, v in idx_map.items()}
        X_ev = X_tst[eval_rows]
        y_ev_A = y_tst["A"][eval_rows]
        y_ev_B = y_tst["B"][eval_rows]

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
            H_ev = {h: norm_h(X_ev, W_map[h]) for h in histories}

            for np_ in n_probes:
                sl = slice(0, np_)
                for h in histories:
                    hits_A = fit_ridge_hard_acc(H_prb[h][sl], y_prb["A"][sl], H_ev[h], y_ev_A)
                    hits_B = fit_ridge_hard_acc(H_prb[h][sl], y_prb["B"][sl], H_ev[h], y_ev_B)
                    for pr in protocols:
                        lc = loc_map[pr]
                        ga = float(hits_A[lc].mean())
                        gb = float(hits_B[lc].mean())
                        key = f"w={w}|n={np_}|{pr}"
                        if h == "H_A":
                            raw[key]["pos"].append(ga - gb)
                        elif h == "H_B":
                            raw[key]["pos"].append(gb - ga)
                        else:
                            raw[key][h].append(abs(ga - gb))

    summary = {}
    for w in widths:
        for np_ in n_probes:
            for pr in protocols:
                key = f"w={w}|n={np_}|{pr}"
                pos = np.array(raw[key]["pos"])
                hc = np.array(raw[key]["H_comp"])
                hu = np.array(raw[key]["H_unrel"])
                hr = np.array(raw[key]["H_rand"])
                h_null = np.concatenate([hu, hr])
                tpr_c, tau_c = tpr_at_fpr_05(pos, hc)
                tpr_n, tau_n = tpr_at_fpr_05(pos, h_null)
                summary[key] = {
                    "auc_vs_comp": round(exact_auc(pos, hc), 4),
                    "auc_vs_unrel": round(exact_auc(pos, hu), 4),
                    "auc_vs_rand": round(exact_auc(pos, hr), 4),
                    "tpr05_vs_comp": tpr_c,
                    "tau05_comp": tau_c,
                    "tpr05_vs_null": tpr_n,
                    "tau05_null": tau_n,
                    "pos_mean": round(float(pos.mean()), 4),
                    "comp_mean": round(float(hc.mean()), 4),
                }

    out = {
        "meta": {
            "n_blocks": n_blocks,
            "widths": list(widths),
            "n_probes": list(n_probes),
            "protocols": list(protocols),
            "test_pool_size": 16384,
            "min_sym_available": min_sym_avail,
            "elapsed_s": round(time.time() - t0, 2),
            "numpy_version": np.__version__,
        },
        "summary": summary,
    }
    print(json.dumps(out, ensure_ascii=False, indent=2))
    print("MATCHED_SLICE_DONE")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
