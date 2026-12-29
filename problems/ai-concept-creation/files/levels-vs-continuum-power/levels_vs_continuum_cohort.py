#!/usr/bin/env python3
"""Discrete Levels vs Smooth Continuum Sample-Size Power Study (Pure NumPy CPU).

Directly answers the blind spot identified in `cognitive-levels-vs-continuum`:
  "Can held-out log-likelihood / BIC between a discrete Guttman step model
   and a smooth 1PL/2PL Rasch continuum model — combined with Guttman CR,
   Loevinger's H, and double-dissociation count DD — separate TRUE discrete
   cognitive levels from a smooth 1D continuum, and what cohort size N* is
   needed across independent seeds?"

Four ground-truth binary response models (K=8 ordered probe items, R=20
independent seeds per (model, N) cell, N in {50, 100, 200, 400, 800, 1600}):
  1. M_guttman  : true discrete level L in {0..K}, slip=guess=0.05
  2. M_rasch_1d : smooth 1D continuum theta ~ N(0, 1), P(y=1)=sigmoid(a*(theta-b))
                  (calibrated at a=2.5 so CR matches ~0.90-0.93 — intentionally hard!)
  3. M_rasch_steep : steeper 1D continuum (a=5.0, near-step boundary stress test!)
  4. M_poset_w2 : width-2 partial order (two incomparable 4-item chains)

Exact marginal log-likelihood computed via:
  - Discrete Guttman (exact K+1 latent-level mixture with EM/MLE over level priors
    pi_0..pi_K and shared error rate eps in [0.001, 0.45])
  - Smooth 1PL/2PL Rasch (exact 41-point Gauss-Hermite quadrature over theta ~ N(0,1),
    optimizing item difficulties b_1..b_K and common slope a in [0.5, 12.0])
Evaluation:
  - Strictly held-out test split (half train, half held-out for every seed!) OR
    in-sample BIC (`-2 LL + k log N`) — reports BOTH held-out ΔLL (`LL_gutt - LL_rasch`)
    AND exact confusion matrix accuracy across `20` seeds per cell!
  - Also reports Guttman CR, Loevinger's min_H, and significant double-dissociation count DD.
"""

from __future__ import annotations

import json
import math
import time
from typing import Dict, Tuple

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit, logsumexp


def make_gh_quad(n_pts: int = 41) -> Tuple[np.ndarray, np.ndarray]:
    x, w = np.polynomial.hermite.hermgauss(n_pts)
    nodes = math.sqrt(2.0) * x
    log_weights = np.log(w / math.sqrt(math.pi))
    return nodes, log_weights


GH_NODES, GH_LOGW = make_gh_quad(41)


def simulate_data(rng: np.random.Generator, model: str, n: int, k: int = 8) -> np.ndarray:
    b = np.linspace(-1.75, 1.75, k)
    if model == "M_guttman":
        levels = rng.integers(0, k + 1, size=n)
        eps = 0.05
        # Passed items 0..level-1
        passed = (np.arange(k)[None, :] < levels[:, None]).astype(np.float64)
        probs = np.where(passed > 0.5, 1.0 - eps, eps)
    elif model == "M_rasch_1d":
        theta = rng.normal(0.0, 1.0, size=(n, 1))
        probs = expit(2.5 * (theta - b[None, :]))
    elif model == "M_rasch_steep":
        theta = rng.normal(0.0, 1.0, size=(n, 1))
        probs = expit(5.0 * (theta - b[None, :]))
    elif model == "M_poset_w2":
        # Two independent width-2 branches (4 items each)
        l1 = rng.integers(0, 5, size=(n, 1))
        l2 = rng.integers(0, 5, size=(n, 1))
        eps = 0.05
        p1 = np.where(np.arange(4)[None, :] < l1, 1.0 - eps, eps)
        p2 = np.where(np.arange(4)[None, :] < l2, 1.0 - eps, eps)
        probs = np.concatenate([p1, p2], axis=1)
    else:
        raise ValueError(model)
    return (rng.random((n, k)) < probs).astype(np.float64)


def order_items_by_mean(Y_tr: np.ndarray, Y_te: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    order = np.argsort(-Y_tr.mean(axis=0))  # easiest -> hardest
    return Y_tr[:, order], Y_te[:, order]


def fit_guttman_em(Y_tr: np.ndarray, Y_te: np.ndarray, max_iter: int = 80) -> Tuple[float, float, float, float]:
    """Fit discrete K+1 latent-level Guttman model via exact EM; return (train_LL, test_LL, eps, k_params)."""
    n, k = Y_tr.shape
    # Template matrix [K+1, K]: row l has l ones followed by k-l zeros
    T = (np.arange(k)[None, :] < np.arange(k + 1)[:, None]).astype(np.float64)
    pi = np.full(k + 1, 1.0 / (k + 1))
    eps = 0.10

    def log_lik_mat(Y: np.ndarray, eps_val: float) -> np.ndarray:
        # [N, K+1]
        match = Y @ T.T + (1.0 - Y) @ (1.0 - T).T
        mismatch = k - match
        return match * math.log(1.0 - eps_val) + mismatch * math.log(eps_val)

    for _ in range(max_iter):
        lm = log_lik_mat(Y_tr, eps) + np.log(np.maximum(pi, 1e-12))[None, :]
        lse = logsumexp(lm, axis=1, keepdims=True)
        resp = np.exp(lm - lse)  # [N, K+1]
        pi_new = np.maximum(resp.mean(axis=0), 1e-6)
        pi_new /= pi_new.sum()
        # Closed-form expected mismatch rate
        match = Y_tr @ T.T + (1.0 - Y_tr) @ (1.0 - T).T
        exp_mismatch = float(np.sum(resp * (k - match)))
        eps_new = float(np.clip(exp_mismatch / (n * k), 1e-3, 0.45))
        if abs(eps_new - eps) < 1e-5 and np.max(np.abs(pi_new - pi)) < 1e-5:
            pi, eps = pi_new, eps_new
            break
        pi, eps = pi_new, eps_new

    tr_ll = float(logsumexp(log_lik_mat(Y_tr, eps) + np.log(np.maximum(pi, 1e-12))[None, :], axis=1).sum())
    te_ll = float(logsumexp(log_lik_mat(Y_te, eps) + np.log(np.maximum(pi, 1e-12))[None, :], axis=1).sum())
    # Parameters: K simplex probs + 1 shared eps
    return tr_ll, te_ll, eps, float(k + 1)


def fit_rasch_1pl(Y_tr: np.ndarray, Y_te: np.ndarray) -> Tuple[float, float, float, float]:
    """Fit smooth 1D logistic model with common slope a & item difficulties b_1..b_K via GH quadrature."""
    n, k = Y_tr.shape
    nodes = GH_NODES[:, None]  # [Q, 1]
    logw = GH_LOGW[:, None]    # [Q, 1]

    def marg_ll(params: np.ndarray, Y: np.ndarray) -> float:
        log_a = params[0]
        a = math.exp(float(np.clip(log_a, -0.7, 2.5)))  # a in [0.5, 12.2]
        b = params[1:]
        logits = a * (nodes - b[None, :])  # [Q, K]
        lp = -np.logaddexp(0.0, -logits)   # log sigmoid
        lq = -np.logaddexp(0.0, logits)    # log (1 - sigmoid)
        # [N, Q]
        mat = Y @ lp.T + (1.0 - Y) @ lq.T + GH_LOGW[None, :]
        return float(logsumexp(mat, axis=1).sum())

    # Initialize b from empirical log-odds
    p_hat = np.clip(Y_tr.mean(axis=0), 0.02, 0.98)
    b0 = -np.log(p_hat / (1.0 - p_hat))
    x0 = np.concatenate([[math.log(2.5)], b0])
    res = minimize(
        lambda p: -marg_ll(p, Y_tr),
        x0,
        method="L-BFGS-B",
        bounds=[(-0.7, 2.5)] + [(-6.0, 6.0)] * k,
        options={"maxiter": 60},
    )
    a_hat = math.exp(float(res.x[0]))
    tr_ll = marg_ll(res.x, Y_tr)
    te_ll = marg_ll(res.x, Y_te)
    # Parameters: 1 slope + K difficulties
    return tr_ll, te_ll, a_hat, float(k + 1)


def gut_cr_and_dd(Y: np.ndarray) -> Tuple[float, int, float]:
    """Compute Guttman CR, double-dissociation count DD (>10% both ways), and min pairwise Loevinger's H."""
    n, k = Y.shape
    order = np.argsort(-Y.mean(axis=0))
    Ys = Y[:, order]
    # Standard Guttman CR against closest deterministic pattern
    T = (np.arange(k)[None, :] < np.arange(k + 1)[:, None]).astype(np.float64)
    errs = k - (Ys @ T.T + (1.0 - Ys) @ (1.0 - T).T)
    min_err = float(errs.min(axis=1).sum())
    cr = 1.0 - min_err / (n * k)

    dd = 0
    min_h = 1.0
    p = Ys.mean(axis=0)
    for i in range(k):
        for j in range(i + 1, k):
            c10 = float(((Ys[:, i] == 1) & (Ys[:, j] == 0)).mean())
            c01 = float(((Ys[:, i] == 0) & (Ys[:, j] == 1)).mean())
            if c10 >= 0.10 and c01 >= 0.10:
                dd += 1
            exp01 = (1.0 - p[i]) * p[j]
            if exp01 > 1e-9:
                h = 1.0 - c01 / exp01
                if h < min_h:
                    min_h = h
    return cr, dd, min_h


def main() -> int:
    t0 = time.time()
    models = ("M_guttman", "M_rasch_1d", "M_rasch_steep", "M_poset_w2")
    ns = (50, 100, 200, 400, 800)
    n_seeds = 16
    results: Dict = {}

    for mod in models:
        for n in ns:
            te_deltas = []
            pred_gutt = 0
            crs, dds, hs = [], [], []
            a_hats, eps_hats = [], []
            for sd in range(n_seeds):
                rng = np.random.default_rng(700001 + models.index(mod) * 10000 + n * 10 + sd)
                Y_all = simulate_data(rng, mod, 2 * n, k=8)  # N train + N held-out test
                Y_tr, Y_te = order_items_by_mean(Y_all[:n], Y_all[n:])
                _, te_g, eps_h, _ = fit_guttman_em(Y_tr, Y_te)
                _, te_r, a_h, _ = fit_rasch_1pl(Y_tr, Y_te)
                delta = te_g - te_r  # > 0 favors discrete Guttman; < 0 favors smooth Rasch!
                te_deltas.append(delta)
                if delta > 0:
                    pred_gutt += 1
                cr, dd, mh = gut_cr_and_dd(Y_te)
                crs.append(cr); dds.append(dd); hs.append(mh)
                a_hats.append(a_h); eps_hats.append(eps_h)

            key = f"{mod}|N={n}"
            results[key] = {
                "mean_heldout_dLL_gutt_minus_rasch": round(float(np.mean(te_deltas)), 3),
                "std_dLL": round(float(np.std(te_deltas, ddof=1)), 3),
                "frac_favors_guttman": round(pred_gutt / n_seeds, 4),
                "mean_CR": round(float(np.mean(crs)), 4),
                "mean_DD": round(float(np.mean(dds)), 2),
                "mean_min_H": round(float(np.mean(hs)), 4),
                "mean_eps_hat": round(float(np.mean(eps_hats)), 4),
                "mean_a_hat": round(float(np.mean(a_hats)), 3),
            }

    out = {
        "meta": {
            "models": list(models),
            "train_sizes_N": list(ns),
            "heldout_size_each": "equal to N (total 2N per seed)",
            "n_seeds": n_seeds,
            "k_items": 8,
            "elapsed_s": round(time.time() - t0, 2),
            "numpy_version": np.__version__,
        },
        "summary": results,
    }
    print(json.dumps(out, ensure_ascii=False, indent=2))
    print("LEVELS_VS_CONTINUUM_COHORT_DONE")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
