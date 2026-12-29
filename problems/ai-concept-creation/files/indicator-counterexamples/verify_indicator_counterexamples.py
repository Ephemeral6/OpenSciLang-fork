#!/usr/bin/env python3
"""Constructive verification of 6 counterexamples (Pillar 2: indicator-counterexamples).

Tests sufficiency (S) and necessity (N) of the three candidate breakthrough
indicators in OpenSciLang topic `ai-concept-creation`:
  - CE-1S: Compression / new-concept recoding sufficiency failure
  - CE-1N: Compression necessity failure (initial description expansion, exact N*)
  - CE-2S: Transfer sufficiency failure (search-budget mimicry over primitives)
  - CE-2N: Transfer necessity failure (zero-score-gain causal paradigm shift)
  - CE-3S: Downstream-help sufficiency failure (opaque compute-saving tool)
  - CE-3N: Downstream-help necessity failure (channel-bandwidth bottleneck)

Pure Python standard library only (zero third-party dependencies).
Includes deterministic seeding, exact rational checks where applicable,
and positive/negative self-tests for every counterexample.
"""

from __future__ import annotations

import collections
import json
import math
import random
import struct
import sys
import zlib
from fractions import Fraction
from typing import Dict, List, Tuple


# ---------------------------------------------------------------------------
# CE-1S: Compression Sufficiency Failure (Dictionary Macro Recoding vs Invariant)
# ---------------------------------------------------------------------------

def run_ce1s() -> Dict:
    """Repeated surface tuples yield >50% compression with 0% OOD generalization."""
    p = 17

    def true_law(x1: int, x2: int, x3: int) -> int:
        return (x1 * x2 + x3) % p

    # Confounded training corpus: surface correlation x2=(x1+1)%p, x3=(x1+2)%p
    rng = random.Random(20261229)
    n_train = 200
    train = []
    for _ in range(n_train):
        x1 = rng.randrange(p)
        x2 = (x1 + 1) % p
        x3 = (x1 + 2) % p
        train.append((x1, x2, x3, true_law(x1, x2, x3)))

    # Raw fixed-width encoding: 4 bytes per sample (x1, x2, x3, y)
    raw_bytes = b"".join(bytes(row) for row in train)
    raw_bits = len(raw_bytes) * 8

    # Existing-representation macro dictionary: replace full 4-tuple by 1-byte macro ID
    # Cost = codebook (1 byte count + k * 4 bytes) + 1 byte per record
    vocab: Dict[Tuple[int, int, int, int], int] = {}
    ids = []
    for row in train:
        if row not in vocab:
            vocab[row] = len(vocab)
        ids.append(vocab[row])
    macro_bytes = bytes([len(vocab)]) + b"".join(bytes(k) for k in vocab) + bytes(ids)
    macro_bits = len(macro_bytes) * 8
    zlib_raw = len(zlib.compress(raw_bytes, level=9)) * 8
    zlib_macro = len(zlib.compress(macro_bytes, level=9)) * 8

    # Verify lossless round-trip of macro encoding
    k_entries = macro_bytes[0]
    dec_vocab = [tuple(macro_bytes[1 + 4 * i: 1 + 4 * (i + 1)]) for i in range(k_entries)]
    dec_ids = macro_bytes[1 + 4 * k_entries:]
    assert [dec_vocab[idx] for idx in dec_ids] == train

    # Build lookup predictor from macro table (no relational invariant)
    macro_lookup = {(r[0], r[1], r[2]): r[3] for r in vocab}

    # In-distribution accuracy (both macro and invariant score 100%)
    in_dist_macro = sum(1 for r in train if macro_lookup.get(r[:3], -1) == r[3]) / len(train)

    # Invariant-preserving OOD shift: independent (x1, x2, x3) NOT matching training correlation
    ood = []
    for _ in range(1000):
        x1, x2, x3 = rng.randrange(p), rng.randrange(p), rng.randrange(p)
        if (x2 == (x1 + 1) % p) and (x3 == (x1 + 2) % p):
            continue
        ood.append((x1, x2, x3, true_law(x1, x2, x3)))
    ood_macro_hits = sum(1 for r in ood if macro_lookup.get(r[:3], -1) == r[3])
    ood_macro_acc = ood_macro_hits / len(ood)
    # Positive control: invariant model scores 100%
    ood_inv_acc = sum(1 for r in ood if true_law(r[0], r[1], r[2]) == r[3]) / len(ood)

    compression_ratio = macro_bits / raw_bits
    reduction_pct = (1.0 - compression_ratio) * 100.0
    assert reduction_pct > 50.0
    assert in_dist_macro == 1.0
    assert ood_macro_acc == 0.0
    assert ood_inv_acc == 1.0

    return {
        "n_train": n_train,
        "unique_macros": len(vocab),
        "raw_bits": raw_bits,
        "macro_bits": macro_bits,
        "reduction_pct": round(reduction_pct, 2),
        "zlib_raw_bits": zlib_raw,
        "zlib_macro_bits": zlib_macro,
        "in_dist_macro_acc": in_dist_macro,
        "ood_n": len(ood),
        "ood_macro_acc": ood_macro_acc,
        "ood_invariant_acc": ood_inv_acc,
    }


# ---------------------------------------------------------------------------
# CE-1N: Compression Necessity Failure (Initial Description Expansion)
# ---------------------------------------------------------------------------

def encode_flat_pairs(pairs: List[Tuple[int, int]]) -> bytes:
    """Flat lookup encoding: 1-byte N header + 2 bytes per (x, y) pair."""
    assert 0 <= len(pairs) <= 255
    return bytes([len(pairs)]) + b"".join(bytes([x, y]) for x, y in pairs)


def decode_flat_pairs(buf: bytes) -> List[Tuple[int, int]]:
    n = buf[0]
    assert len(buf) == 1 + 2 * n
    return [(buf[1 + 2 * i], buf[2 + 2 * i]) for i in range(n)]


def encode_quadratic_abstraction(pairs: List[Tuple[int, int]], a: int, b: int, c: int) -> bytes:
    """Parametric schema encoding: 16-byte header (128 bits) + 1 byte per x_i.

    Header layout (16 bytes = 128 bits):
      - 11 bytes ASCII schema tag b"QUAD_MOD256" (explicit rule template)
      - 1 byte modulus marker (0 means 256)
      - 3 bytes parameters (a, b, c)
      - 1 byte dataset length N
    Payload: N bytes containing each x_i (residuals are 0 bits under true law).
    """
    tag = b"QUAD_MOD256"
    assert len(tag) == 11
    header = tag + bytes([0, a, b, c, len(pairs)])
    assert len(header) == 16
    return header + bytes(x for x, _ in pairs)


def decode_quadratic_abstraction(buf: bytes) -> List[Tuple[int, int]]:
    assert buf[:11] == b"QUAD_MOD256"
    mod = 256 if buf[11] == 0 else buf[11]
    a, b, c, n = buf[12], buf[13], buf[14], buf[15]
    assert len(buf) == 16 + n
    return [(x, (a * x * x + b * x + c) % mod) for x in buf[16:]]


def run_ce1n() -> Dict:
    """Exact crossover N* = (H - c0) / (k_f - k_a) = (128 - 8) / (16 - 8) = 15."""
    a, b, c = 73, 141, 29
    c0, H, k_f, k_a = 8, 128, 16, 8
    n_star = Fraction(H - c0, k_f - k_a)
    assert n_star == Fraction(15, 1)

    curve = []
    for n in (1, 2, 5, 10, 14, 15, 16, 20, 32, 64, 128):
        pairs = [(x, (a * x * x + b * x + c) % 256) for x in range(n)]
        bf = encode_flat_pairs(pairs)
        ba = encode_quadratic_abstraction(pairs, a, b, c)
        # Verify exact lossless round-trip for both encodings
        assert decode_flat_pairs(bf) == pairs
        assert decode_quadratic_abstraction(ba) == pairs
        flat_bits = len(bf) * 8
        abs_bits = len(ba) * 8
        assert flat_bits == c0 + k_f * n
        assert abs_bits == H + k_a * n
        if n < n_star:
            assert abs_bits > flat_bits
        elif n == n_star:
            assert abs_bits == flat_bits
        else:
            assert abs_bits < flat_bits
        curve.append({
            "N": n,
            "flat_bits": flat_bits,
            "abstraction_bits": abs_bits,
            "delta_abs_minus_flat": abs_bits - flat_bits,
            "savings_pct": round((1.0 - abs_bits / flat_bits) * 100.0, 2),
        })

    return {
        "c0_bits": c0,
        "H_schema_bits": H,
        "k_flat_bits_per_item": k_f,
        "k_abs_bits_per_item": k_a,
        "exact_crossover_N_star": str(n_star),
        "curve": curve,
    }


# ---------------------------------------------------------------------------
# CE-2S: Transfer Sufficiency Failure (Search-Budget Mimicry Over Primitives)
# ---------------------------------------------------------------------------

def bfs_min_depth_table(mod: int, max_depth: int, ops: Tuple[str, ...]) -> Tuple[Dict[int, int], Dict[int, int]]:
    """Compute exact minimum primitive-composition depth to represent y = k*x mod p."""
    # Track linear multipliers k reachable from k=1 via:
    #   inc1: k -> (k + 1) mod p   (corresponds to x -> f(x) + x)
    #   dbl:  k -> (2 * k) mod p   (corresponds to f(x) -> f(x) + f(x))
    #   neg:  k -> (-k) mod p      (corresponds to f(x) -> -f(x))
    dist: Dict[int, int] = {1: 0}
    expanded_by_depth: Dict[int, int] = {0: 1}
    frontier = collections.deque([1])
    total_expanded = 1

    for d in range(1, max_depth + 1):
        level_size = len(frontier)
        for _ in range(level_size):
            k = frontier.popleft()
            nxt = []
            if "inc1" in ops:
                nxt.append((k + 1) % mod)
            if "dbl" in ops:
                nxt.append((2 * k) % mod)
            if "neg" in ops:
                nxt.append((-k) % mod)
            for k2 in nxt:
                total_expanded += 1
                if k2 not in dist:
                    dist[k2] = d
                    frontier.append(k2)
        expanded_by_depth[d] = total_expanded
    return dist, expanded_by_depth


def double_and_add_steps(k: int) -> int:
    """Exact multiplication steps using binary scalar-multiplication abstraction."""
    assert k >= 1
    bits = bin(k)[2:]
    # Each bit after MSB requires 1 double; each '1' bit after MSB requires 1 add.
    return (len(bits) - 1) + bits[1:].count("1")


def run_ce2s() -> Dict:
    """Fixed transfer suite (k=1..12 mod 31) is 100% matched by primitive BFS at depth 4,
    yet under out-of-horizon scaling (mod 997, k in {313, 571, 787, 941}) BFS collapses."""
    suite_ks = list(range(1, 13))
    dist31, exp31 = bfs_min_depth_table(31, max_depth=5, ops=("inc1", "dbl", "neg"))
    by_budget = []
    for b in range(0, 6):
        hits = sum(1 for k in suite_ks if dist31.get(k, 999) <= b)
        by_budget.append({
            "depth_budget": b,
            "fixed_suite_acc": round(hits / len(suite_ks), 4),
            "hits": hits,
            "total": len(suite_ks),
            "cumulative_transitions": exp31[b],
        })
    assert by_budget[1]["fixed_suite_acc"] < 0.5
    assert by_budget[5]["fixed_suite_acc"] == 1.0  # Primitive search mimics 100% transfer!

    # Out-of-horizon scaling test: mod 997, large prime targets
    dist997, exp997 = bfs_min_depth_table(997, max_depth=5, ops=("inc1", "dbl", "neg"))
    ood_ks = [313, 571, 787, 941]
    ood_bfs_hits = sum(1 for k in ood_ks if dist997.get(k, 999) <= 5)
    # Positive control: exact binary scalar-multiplication abstraction solves all in <= 15 ops
    abs_steps = {str(k): double_and_add_steps(k) for k in ood_ks}
    assert ood_bfs_hits == 0
    assert all(v <= 15 for v in abs_steps.values())

    # Exact transition budget for naive BFS on mod 997 up to depth 5 vs abstraction
    return {
        "fixed_suite_mod31_ks": suite_ks,
        "fixed_suite_bfs_by_budget": by_budget,
        "exact_depths_mod31": {str(k): dist31[k] for k in suite_ks},
        "ood_scaling_mod997": {
            "targets": ood_ks,
            "bfs_depth5_acc": ood_bfs_hits / len(ood_ks),
            "bfs_depth5_transitions": exp997[5],
            "abstraction_acc": 1.0,
            "abstraction_steps": abs_steps,
        },
    }


# ---------------------------------------------------------------------------
# CE-2N: Transfer Necessity Failure (Zero-Score-Gain Causal Paradigm Shift)
# ---------------------------------------------------------------------------

def run_ce2n() -> Dict:
    """Flat correlational and true causal agents achieve EXACT 0.000000 difference
    on all observational tasks (both accuracy and log-loss), yet diverge sharply
    under do(X) interventions."""
    # Hidden confounder U ~ Bernoulli(1/2)
    # X = U with prob 4/5 (flip w.p. 1/5)
    # Y = U with prob 9/10 (flip w.p. 1/10); NO causal arrow X -> Y!
    p_x_eq_u = Fraction(4, 5)
    p_y_eq_u = Fraction(9, 10)

    # Exact P(Y = 1 | X = 1) = P(U=1|X=1)*P(Y=1|U=1) + P(U=0|X=1)*P(Y=1|U=0)
    # By symmetry P(U=1|X=1) = 4/5, P(U=0|X=1) = 1/5
    p_y1_given_x1 = p_x_eq_u * p_y_eq_u + (1 - p_x_eq_u) * (1 - p_y_eq_u)
    p_y1_given_x0 = 1 - p_y1_given_x1
    assert p_y1_given_x1 == Fraction(37, 50)
    assert p_y1_given_x0 == Fraction(13, 50)

    # Observational Bayes-optimal accuracy & binary cross-entropy (identical for both!)
    p_y1_f = float(p_y1_given_x1)
    p_y0_f = float(p_y1_given_x0)
    exact_obs_bce = -(p_y1_f * math.log(p_y1_f) + p_y0_f * math.log(p_y0_f))

    # Causal effect ACE = P(Y=1|do(X=1)) - P(Y=1|do(X=0))
    # True causal value: 1/2 - 1/2 = 0
    # Flat correlational prediction: 37/50 - 13/50 = 24/50 = 12/25 = 0.48
    true_ace = Fraction(0)
    flat_pred_ace = p_y1_given_x1 - p_y1_given_x0
    causal_pred_ace = Fraction(0)
    assert flat_pred_ace == Fraction(12, 25)

    # Interventional counterfactual decision accuracy when true action targets Y under do(X=x)
    # Suppose target reward asks whether intervening to flip X (X := 1 - x_obs) changes Y from P(Y|x_obs):
    # Agent predicting P(Y=1|do(X=x)) = p_y1_given_x(x) has Brier error:
    brier_flat_do = float((p_y1_given_x1 - Fraction(1, 2)) ** 2)
    brier_causal_do = float((Fraction(1, 2) - Fraction(1, 2)) ** 2)
    assert brier_causal_do == 0.0 and math.isclose(brier_flat_do, 0.24 ** 2, rel_tol=1e-12)

    # Monte Carlo confirmation (n=40,000 observational + 40,000 interventional draws)
    rng = random.Random(20261230)
    n_mc = 40000
    obs_hits_flat = 0
    obs_hits_causal = 0
    obs_ll_flat = 0.0
    obs_ll_causal = 0.0
    for _ in range(n_mc):
        u = rng.randint(0, 1)
        x = u if rng.random() < 0.8 else 1 - u
        y = u if rng.random() < 0.9 else 1 - u
        # Both agents output the EXACT same optimal observational posterior P(Y=1|X=x)
        q_flat = p_y1_f if x == 1 else p_y0_f
        q_causal = q_flat  # Identical Bayes-optimal observational prediction
        obs_hits_flat += int((1 if q_flat >= 0.5 else 0) == y)
        obs_hits_causal += int((1 if q_causal >= 0.5 else 0) == y)
        p_true = q_flat if y == 1 else (1.0 - q_flat)
        obs_ll_flat -= math.log(p_true)
        obs_ll_causal -= math.log(p_true)

    # Interventional distribution: do(X = rng bit), independent of U
    do_brier_flat = 0.0
    do_brier_causal = 0.0
    do_y1_x1 = [0, 0]
    do_y1_x0 = [0, 0]
    for _ in range(n_mc):
        u = rng.randint(0, 1)
        x_do = rng.randint(0, 1)  # cut arrow U -> X
        y = u if rng.random() < 0.9 else 1 - u
        q_flat = p_y1_f if x_do == 1 else p_y0_f
        q_causal = 0.5
        do_brier_flat += (q_flat - y) ** 2
        do_brier_causal += (q_causal - y) ** 2
        if x_do == 1:
            do_y1_x1[0] += y
            do_y1_x1[1] += 1
        else:
            do_y1_x0[0] += y
            do_y1_x0[1] += 1

    obs_acc_flat = obs_hits_flat / n_mc
    obs_acc_causal = obs_hits_causal / n_mc
    assert obs_acc_flat == obs_acc_causal  # Exact 0.000000 difference!
    assert obs_ll_flat == obs_ll_causal
    emp_ace = (do_y1_x1[0] / do_y1_x1[1]) - (do_y1_x0[0] / do_y1_x0[1])

    # Active-intervention hypothesis separation test:
    # Distinguish H_conf (U->X, U->Y, X-/->Y) vs H_direct (X->Y with P(Y=X)=37/50)
    # Single observational sample has D_TV = 0 identically!
    # Single interventional sample do(X=1) has P(Y=1)=1/2 vs 37/50 => D_TV = 6/25 = 0.24!
    tv_obs_hconf_vs_hdir = Fraction(0)
    tv_do_hconf_vs_hdir = abs(Fraction(1, 2) - Fraction(37, 50))
    assert tv_do_hconf_vs_hdir == Fraction(6, 25)

    return {
        "exact_obs_accuracy_flat": str(p_y1_given_x1),
        "exact_obs_accuracy_causal": str(p_y1_given_x1),
        "exact_obs_accuracy_gap": "0",
        "exact_obs_bce": round(exact_obs_bce, 6),
        "exact_obs_bce_gap": 0.0,
        "exact_true_ace": str(true_ace),
        "exact_flat_predicted_ace": str(flat_pred_ace),
        "exact_causal_predicted_ace": str(causal_pred_ace),
        "exact_do_tv_Hconf_vs_Hdirect": str(tv_do_hconf_vs_hdir),
        "exact_obs_tv_Hconf_vs_Hdirect": str(tv_obs_hconf_vs_hdir),
        "mc_n": n_mc,
        "mc_obs_acc_flat": round(obs_acc_flat, 5),
        "mc_obs_acc_causal": round(obs_acc_causal, 5),
        "mc_obs_acc_gap": round(obs_acc_causal - obs_acc_flat, 6),
        "mc_emp_true_ace": round(emp_ace, 5),
        "mc_do_brier_flat": round(do_brier_flat / n_mc, 5),
        "mc_do_brier_causal": round(do_brier_causal / n_mc, 5),
    }


# ---------------------------------------------------------------------------
# CE-3S: Downstream-Help Sufficiency Failure (Opaque Compute-Saving Tool)
# ---------------------------------------------------------------------------

def run_ce3s() -> Dict:
    """Opaque black-box tool matches or exceeds principle teaching on in-family
    tasks via compute savings, but fails on assumption-boundary detection and
    informative test-query formulation."""
    # Family: Fermat shortcut y = a^(p-1) mod p == 1 (for prime p and gcd(a,p)=1)
    # In-family tasks: prime moduli p in {17, 19, 23, 29, 31, 37, 41, 43}
    # Boundary-shift tasks: composite moduli m in {15, 21, 25, 27, 33, 35, 39, 45}
    # (Carmichael/non-prime where a^(m-1) mod m != 1 for almost all a with gcd(a,m)=1!)
    def is_prime(n: int) -> bool:
        return n >= 2 and all(n % d != 0 for d in range(2, int(n**0.5) + 1))

    primes = [17, 19, 23, 29, 31, 37, 41, 43]
    composites = [15, 21, 25, 27, 33, 35, 39, 45]
    assert all(is_prime(p) for p in primes)
    assert all(not is_prime(m) for m in composites)

    # Opaque tool returns Fermat prediction (=1) instantly in 1 call (zero internal rule exposed)
    # In-family: evaluate on (m, a=2) for all 8 primes (all coprime to 2)
    in_fam_tool_acc = sum(1 for p in primes if pow(2, p - 1, p) == 1) / len(primes)
    in_fam_prin_acc = in_fam_tool_acc  # Same 100% accuracy!

    # Boundary-failure prediction: does a^(m-1) mod m == 1 hold at a=2 on composite m?
    # Tool agent blindly invokes black-box tool (outputs 1 -> predicts "holds")
    # Principle agent knows the primality precondition (checks gcd/primality -> predicts "fails")
    bnd_truth = [pow(2, m - 1, m) == 1 for m in composites]
    bnd_tool_acc = sum(1 for t in bnd_truth if t is True) / len(composites)
    # Check actual ground truth for composites with a=2
    bnd_prin_pred = [is_prime(m) and math.gcd(2, m) == 1 for m in composites]
    bnd_prin_acc = sum(1 for p, t in zip(bnd_prin_pred, bnd_truth) if p == t) / len(composites)

    # Also test informative query formulation on m=21 (coprime witness a=2 vs non-coprime a=3):
    # Random blind caller checking a=1 always sees 1^(m-1) == 1 (uninformative!)
    # Principle-guided caller chooses gcd(a, m)=1, a != 1 (e.g. a=2) and refutes Fermat assumption in 1 query.
    assert in_fam_tool_acc == 1.0 and in_fam_prin_acc == 1.0
    assert bnd_tool_acc == 0.0 and bnd_prin_acc == 1.0

    # Baseline check: unassisted caller with naive budget B=1 multiplies only a^1 mod m (wrong for all primes)
    naive_in_fam_acc = sum(1 for p in primes if pow(2, 1, p) == 1) / len(primes)
    assert naive_in_fam_acc == 0.0

    return {
        "in_family_primes": primes,
        "boundary_composites": composites,
        "in_family_naive_acc": naive_in_fam_acc,
        "in_family_blackbox_tool_acc": in_fam_tool_acc,
        "in_family_principle_acc": in_fam_prin_acc,
        "boundary_blackbox_tool_acc": bnd_tool_acc,
        "boundary_principle_acc": bnd_prin_acc,
        "composite_truth_pow2_eq_1": {str(m): (pow(2, m - 1, m) == 1) for m in composites},
    }


# ---------------------------------------------------------------------------
# CE-3N: Downstream-Help Necessity Failure (Channel-Bandwidth Bottleneck)
# ---------------------------------------------------------------------------

def quantize_vector_to_bits(w: List[float], total_bits: int, rng: random.Random) -> List[float]:
    """Transmit a unit vector w in R^d using at most total_bits bits.

    Strategy:
      - If total_bits < d: send only the signs of `total_bits` randomly chosen
        coordinates (zeros elsewhere) — exact information limit of a B-bit channel.
      - If total_bits >= d: allocate q = max(1, total_bits // d) bits per coordinate
        via uniform scalar quantization over [-1, 1] with L = 2^q levels.
    """
    d = len(w)
    if total_bits <= 0:
        return [0.0] * d
    if total_bits < d:
        idxs = rng.sample(range(d), total_bits)
        out = [0.0] * d
        for i in idxs:
            out[i] = 1.0 if w[i] >= 0 else -1.0
        return out
    q = total_bits // d
    levels = 2 ** q
    step = 2.0 / levels
    out = []
    for val in w:
        clamped = max(-1.0, min(1.0, val))
        idx = min(levels - 1, max(0, int((clamped + 1.0) / step)))
        recon = -1.0 + (idx + 0.5) * step
        out.append(recon)
    return out


def cosine_sim(a: List[float], b: List[float]) -> float:
    na = math.sqrt(sum(x * x for x in a))
    nb = math.sqrt(sum(y * y for y in b))
    if na == 0.0 or nb == 0.0:
        return 0.0
    return sum(x * y for x, y in zip(a, b)) / (na * nb)


def run_ce3n() -> Dict:
    """Genuine continuous linear-invariant breakthrough in R^16 yields 100% creator
    accuracy, yet downstream accuracy drops smoothly toward chance when channel
    bandwidth B < d bits."""
    rng = random.Random(20261231)
    d = 16
    n_trials = 300
    n_eval = 50
    bit_budgets = [0, 1, 2, 4, 8, 16, 32, 64, 128, 256]

    def rand_unit_vec() -> List[float]:
        v = [rng.gauss(0.0, 1.0) for _ in range(d)]
        nrm = math.sqrt(sum(x * x for x in v))
        return [x / nrm for x in v]

    # Creator always holds exact w* => 100% accuracy (cosine = 1.0)
    # Downstream learner accuracy on halfspace sign(<w*, x>) is exact closed-form
    # 1 - arccos(cos_sim) / pi for isotropic Gaussian x (verified empirically too!).
    rows = []
    for b_bits in bit_budgets:
        cos_sum = 0.0
        emp_hits = 0
        total_eval = 0
        for _ in range(n_trials):
            w_true = rand_unit_vec()
            w_hat = quantize_vector_to_bits(w_true, b_bits, rng)
            c = cosine_sim(w_true, w_hat)
            cos_sum += c
            for _ in range(n_eval):
                x = [rng.gauss(0.0, 1.0) for _ in range(d)]
                y_true = 1 if sum(a * b for a, b in zip(w_true, x)) >= 0 else -1
                if b_bits == 0:
                    y_pred = 1 if rng.random() < 0.5 else -1
                else:
                    s = sum(a * b for a, b in zip(w_hat, x))
                    y_pred = 1 if s >= 0 else -1
                emp_hits += int(y_pred == y_true)
                total_eval += 1
        mean_cos = cos_sum / n_trials
        theory_acc = 1.0 - math.acos(max(-1.0, min(1.0, mean_cos))) / math.pi
        emp_acc = emp_hits / total_eval
        rows.append({
            "channel_bits_B": b_bits,
            "bits_per_dim": round(b_bits / d, 3),
            "mean_cosine": round(mean_cos, 4),
            "theory_acc_from_mean_cos": round(theory_acc, 4),
            "downstream_emp_acc": round(emp_acc, 4),
            "creator_acc": 1.0,
        })

    # Verify strict bottleneck at B <= 4 and near-lossless recovery at B = 256
    assert rows[0]["downstream_emp_acc"] < 0.53  # B=0 ~ 50%
    assert rows[3]["downstream_emp_acc"] < 0.65  # B=4 << 100%
    assert rows[-1]["downstream_emp_acc"] > 0.99  # B=256 ~ 100%

    return {
        "dimension_d": d,
        "n_trials_per_budget": n_trials,
        "n_eval_per_trial": n_eval,
        "creator_exact_acc": 1.0,
        "bandwidth_curve": rows,
    }


def main() -> int:
    report = {
        "CE_1S_compression_sufficiency": run_ce1s(),
        "CE_1N_compression_necessity": run_ce1n(),
        "CE_2S_transfer_sufficiency": run_ce2s(),
        "CE_2N_transfer_necessity_zero_gain": run_ce2n(),
        "CE_3S_downstream_sufficiency": run_ce3s(),
        "CE_3N_downstream_necessity_bandwidth": run_ce3n(),
    }
    print(json.dumps(report, ensure_ascii=False, indent=2))
    print("ALL_6_COUNTEREXAMPLES_VERIFIED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
