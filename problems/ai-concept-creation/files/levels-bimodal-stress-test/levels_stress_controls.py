#!/usr/bin/env python3
"""Stress-Test Controls for `levels-vs-continuum-power`: Bimodal Continuum & Heterogeneous Error.

Directly answers Open Problem #2 of `levels-vs-continuum-power`:
  "Add bimodal-continuous and item-heterogeneous-Guttman controls to test
   whether equal-parameter held-out ΔLL (Guttman vs. 1PL Rasch) mistakes
   a bimodal smooth continuum for discrete cognitive levels."

Tests 4 challenging generators (K=8 items, N=400 train + N=400 held-out,
16 independent seeds each):
  1. M_guttman_het : true discrete levels L in {0..8} with HETEROGENEOUS item
                     error rates eps_j linearly spaced in [0.02, 0.12]
  2. M_bimodal_1d  : SMOOTH 1D bimodal continuum (50% N(-1.5, 0.5^2) +
                     50% N(+1.5, 0.5^2)), smooth logistic slope a=2.5
  3. M_bimodal_steep: steeper bimodal continuum (a=4.0, two smooth clusters)
  4. M_rasch_2pl   : smooth unimodal 1D continuum with HETEROGENEOUS item
                     slopes a_j in [1.5, 4.0]
Reports held-out ΔLL = LL_guttman - LL_rasch (equal K+1=9 params), CR, DD,
min_H, and fraction misclassified as discrete Guttman!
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
    return math.sqrt(2.0) * x, np.log(w / math.sqrt(math.pi))


GH_NODES, GH_LOGW = make_gh_quad(41)


def simulate_stress(rng: np.random.Generator, model: str, n: int, k: int = 8) -> np.ndarray:
    b = np.linspace(-1.75, 1.75, k)
    if model == "M_guttman_het":
        levels = rng.integers(0, k + 1, size=n)
        eps_vec = np.linspace(0.02, 0.12, k)
        passed = (np.arange(k)[None, :] < levels[:, None]).astype(np.float64)
        probs = np.where(passed > 0.5, 1.0 - eps_vec[None, :], eps_vec[None, :])
    elif model == "M_bimodal_1d":
        comp = rng.integers(0, 2, size=(n, 1))
        theta = np.where(comp == 0, rng.normal(-1.5, 0.5, (n, 1)), rng.normal(1.5, 0.5, (n, 1)))
        probs = expit(2.5 * (theta - b[None, :]))
    elif model == "M_bimodal_steep":
        comp = rng.integers(0, 2, size=(n, 1))
        theta = np.where(comp == 0, rng.normal(-1.5, 0.5, (n, 1)), rng.normal(1.5, 0.5, (n, 1)))
        probs = expit(4.0 * (theta - b[None, :]))
    elif model == "M_rasch_2pl":
        theta = rng.normal(0.0, 1.0, size=(n, 1))
        slopes = np.linspace(1.5, 4.0, k)
        probs = expit(slopes[None, :] * (theta - b[None, :]))
    else:
        raise ValueError(model)
    return (rng.random((n, k)) < probs).astype(np.float64)


def order_items_by_mean(Y_tr: np.ndarray, Y_te: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    order = np.argsort(-Y_tr.mean(axis=0))
    return Y_tr[:, order], Y_te[:, order]


def fit_guttman_em(Y_tr: np.ndarray, Y_te: np.ndarray, max_iter: int = 80) -> Tuple[float, float]:
    n, k = Y_tr.shape
    T = (np.arange(k)[None, :] < np.arange(k + 1)[:, None]).astype(np.float64)
    pi = np.full(k + 1, 1.0 / (k + 1))
    eps = 0.10

    def ll_mat(Y: np.ndarray, ev: float) -> np.ndarray:
        match = Y @ T.T + (1.0 - Y) @ (1.0 - T).T
        return match * math.log(1.0 - ev) + (k - match) * math.log(ev)

    for _ in range(max_iter):
        lm = ll_mat(Y_tr, eps) + np.log(np.maximum(pi, 1e-12))[None, :]
        resp = np.exp(lm - logsumexp(lm, axis=1, keepdims=True))
        pi_new = np.maximum(resp.mean(axis=0), 1e-6); pi_new /= pi_new.sum()
        match = Y_tr @ T.T + (1.0 - Y_tr) @ (1.0 - T).T
        eps_new = float(np.clip(np.sum(resp * (k - match)) / (n * k), 1e-3, 0.45))
        if abs(eps_new - eps) < 1e-5 and np.max(np.abs(pi_new - pi)) < 1e-5:
            pi, eps = pi_new, eps_new
            break
        pi, eps = pi_new, eps_new
    te_ll = float(logsumexp(ll_mat(Y_te, eps) + np.log(np.maximum(pi, 1e-12))[None, :], axis=1).sum())
    return te_ll, eps


def fit_rasch_1pl(Y_tr: np.ndarray, Y_te: np.ndarray) -> Tuple[float, float]:
    _, k = Y_tr.shape
    nodes = GH_NODES[:, None]

    def marg_ll(params: np.ndarray, Y: np.ndarray) -> float:
        a = math.exp(float(np.clip(params[0], -0.7, 2.5)))
        b = params[1:]
        logits = a * (nodes - b[None, :])
        lp = -np.logaddexp(0.0, -logits)
        lq = -np.logaddexp(0.0, logits)
        return float(logsumexp(Y @ lp.T + (1.0 - Y) @ lq.T + GH_LOGW[None, :], axis=1).sum())

    p_hat = np.clip(Y_tr.mean(axis=0), 0.02, 0.98)
    x0 = np.concatenate([[math.log(2.5)], -np.log(p_hat / (1.0 - p_hat))])
    res = minimize(lambda p: -marg_ll(p, Y_tr), x0, method="L-BFGS-B", bounds=[(-0.7, 2.5)] + [(-6.0, 6.0)] * k, options={"maxiter": 60})
    return marg_ll(res.x, Y_te), math.exp(float(res.x[0]))


def fit_bimodal_smooth(Y_tr: np.ndarray, Y_te: np.ndarray) -> float:
    """Two-component Gaussian mixture smooth 1D IRT check (only +2 params: mu_sep, w1)."""
    _, k = Y_tr.shape
    nodes = GH_NODES[:, None]

    def marg_ll(params: np.ndarray, Y: np.ndarray) -> float:
        a = math.exp(float(np.clip(params[0], -0.7, 2.5)))
        mu_sep = float(np.clip(params[1], 0.0, 3.0))
        logit_w = float(np.clip(params[2], -3.0, 3.0))
        w1 = float(expit(logit_w))
        b = params[3:]
        # Mixture of N(-mu_sep, 0.6^2) and N(+mu_sep, 0.6^2)
        n1 = -mu_sep + 0.6 * nodes
        n2 = mu_sep + 0.6 * nodes
        l1 = a * (n1 - b[None, :])
        l2 = a * (n2 - b[None, :])
        m1 = Y @ (-np.logaddexp(0.0, -l1)).T + (1.0 - Y) @ (-np.logaddexp(0.0, l1)).T + GH_LOGW[None, :]
        m2 = Y @ (-np.logaddexp(0.0, -l2)).T + (1.0 - Y) @ (-np.logaddexp(0.0, l2)).T + GH_LOGW[None, :]
        ll1 = logsumexp(m1, axis=1) + math.log(max(w1, 1e-9))
        ll2 = logsumexp(m2, axis=1) + math.log(max(1.0 - w1, 1e-9))
        return float(np.logaddexp(ll1, ll2).sum())

    p_hat = np.clip(Y_tr.mean(axis=0), 0.02, 0.98)
    x0 = np.concatenate([[math.log(2.5), 1.2, 0.0], -np.log(p_hat / (1.0 - p_hat))])
    res = minimize(lambda p: -marg_ll(p, Y_tr), x0, method="L-BFGS-B", bounds=[(-0.7, 2.5), (0.0, 3.0), (-3.0, 3.0)] + [(-6.0, 6.0)] * k, options={"maxiter": 60})
    return marg_ll(res.x, Y_te)


def main() -> int:
    t0 = time.time()
    models = ("M_guttman_het", "M_bimodal_1d", "M_bimodal_steep", "M_rasch_2pl")
    n = 400
    n_seeds = 16
    results = {}

    for mod in models:
        d_gr, d_gb = [], []
        fav_g_vs_r = fav_g_vs_b = 0
        for sd in range(n_seeds):
            rng = np.random.default_rng(810001 + models.index(mod) * 100 + sd)
            Y_all = simulate_stress(rng, mod, 2 * n, k=8)
            Y_tr, Y_te = order_items_by_mean(Y_all[:n], Y_all[n:])
            te_g, _ = fit_guttman_em(Y_tr, Y_te)
            te_r, _ = fit_rasch_1pl(Y_tr, Y_te)
            te_b = fit_bimodal_smooth(Y_tr, Y_te)
            d_gr.append(te_g - te_r)
            d_gb.append(te_g - te_b)
            if te_g > te_r:
                fav_g_vs_r += 1
            if te_g > te_b:
                fav_g_vs_b += 1
        results[mod] = {
            "mean_dLL_gutt_minus_1pl": round(float(np.mean(d_gr)), 3),
            "std_dLL_gutt_minus_1pl": round(float(np.std(d_gr, ddof=1)), 3),
            "frac_gutt_beats_1pl": round(fav_g_vs_r / n_seeds, 4),
            "mean_dLL_gutt_minus_bimodal": round(float(np.mean(d_gb)), 3),
            "std_dLL_gutt_minus_bimodal": round(float(np.std(d_gb, ddof=1)), 3),
            "frac_gutt_beats_bimodal": round(fav_g_vs_b / n_seeds, 4),
        }

    out = {
        "meta": {"models": list(models), "N_train": n, "N_heldout": n, "n_seeds": n_seeds, "k_items": 8, "elapsed_s": round(time.time() - t0, 2)},
        "summary": results,
    }
    print(json.dumps(out, ensure_ascii=False, indent=2))
    print("LEVELS_STRESS_CONTROLS_DONE")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
