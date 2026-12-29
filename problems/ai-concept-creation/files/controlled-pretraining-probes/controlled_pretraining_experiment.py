#!/usr/bin/env python3
"""GPU-vectorized controlled PyTorch Transformer experiment (Pillar 3: Tracks C & B).

Studies two core questions of OpenSciLang topic `ai-concept-creation`:
  - Track C: Given strictly matched forward-token pretraining compute across 5 regimes
    (E0_none, E1_examples, E2_components, E3_isomorphic, E4_explicit), which
    pretraining exposures can be separated purely from paired behavioral probes
    (Eval-ID, Probe-Iso1, Probe-CF, Probe-FlawedInject, and adaptation curves),
    audited with a blinded leave-one-seed-out (LOSO) classifier?
  - Track B: Under controlled test-time interventions (T0_free, T1_cue,
    T2_components, T3_direct_teach), how large is the "learn-vs-discover" gap,
    especially for E2_components (which masters both primitive steps separately)?

All training/adaptation pools are pre-encoded on GPU once and sampled via
torch.randint for ~20x speedup over CPU per-sample loops. Logs both
`forward_tokens` (strictly identical across all 5 regimes) and
`supervised_tokens` (2x for E4_explicit because intermediate z is also supervised).
"""

from __future__ import annotations

import argparse
import copy
import json
import math
import random
import time
from itertools import combinations
from typing import Dict, List, Tuple

import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F

try:
    from sklearn.linear_model import LogisticRegression
    from sklearn.neighbors import KNeighborsClassifier
    from sklearn.preprocessing import StandardScaler
    HAS_SKLEARN = True
except ImportError:
    HAS_SKLEARN = False

# ---------------------------------------------------------------------------
# Constants & Disjoint Vocabulary Layout
# ---------------------------------------------------------------------------
P = 17  # Prime modulus: 17^3 = 4,913 total triples

VOCAB_SIZE = 61
A0_OFF = 0      # 0..16  : Alphabet A0 (target domain digits)
A1_OFF = 17     # 17..33 : Alphabet A1 (disjoint isomorphic pretraining alphabet)
A2_OFF = 34     # 34..50 : Alphabet A2 (disjoint held-out adaptation alphabet)
TOK_RAND = 51
TOK_TARGET = 52
TOK_COMP_A = 53
TOK_COMP_B = 54
TOK_ISO = 55
TOK_CF = 56
TOK_CUE = 57
TOK_SEP = 58
TOK_PAD = 59
TOK_ISO2 = 60
SEQ_LEN = 7     # [TASK, t1, t2, t3, SEP, slot_z, slot_y]


def set_seed(seed: int) -> None:
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


# ---------------------------------------------------------------------------
# Compact Causal Transformer (~0.83M parameters)
# ---------------------------------------------------------------------------
class Block(nn.Module):
    def __init__(self, d_model: int, n_head: int, dropout: float = 0.0) -> None:
        super().__init__()
        self.ln1 = nn.LayerNorm(d_model)
        self.attn = nn.MultiheadAttention(d_model, n_head, dropout=dropout, batch_first=True)
        self.ln2 = nn.LayerNorm(d_model)
        self.mlp = nn.Sequential(
            nn.Linear(d_model, 4 * d_model),
            nn.GELU(),
            nn.Linear(4 * d_model, d_model),
            nn.Dropout(dropout),
        )

    def forward(self, x: torch.Tensor, attn_mask: torch.Tensor) -> torch.Tensor:
        h = self.ln1(x)
        a, _ = self.attn(h, h, h, attn_mask=attn_mask, need_weights=False)
        x = x + a
        x = x + self.mlp(self.ln2(x))
        return x


class TinyTransformer(nn.Module):
    def __init__(self, vocab_size: int = VOCAB_SIZE, d_model: int = 128, n_layer: int = 4, n_head: int = 4) -> None:
        super().__init__()
        self.tok_emb = nn.Embedding(vocab_size, d_model)
        self.pos_emb = nn.Embedding(SEQ_LEN, d_model)
        self.blocks = nn.ModuleList([Block(d_model, n_head) for _ in range(n_layer)])
        self.ln_f = nn.LayerNorm(d_model)
        self.head = nn.Linear(d_model, vocab_size, bias=False)
        self.register_buffer(
            "causal_mask",
            torch.triu(torch.full((SEQ_LEN, SEQ_LEN), float("-inf")), diagonal=1),
        )

    def forward(self, idx: torch.Tensor) -> torch.Tensor:
        _, T = idx.shape
        pos = torch.arange(T, device=idx.device).unsqueeze(0)
        x = self.tok_emb(idx) + self.pos_emb(pos)
        mask = self.causal_mask[:T, :T]
        for blk in self.blocks:
            x = blk(x, mask)
        return self.head(self.ln_f(x))


# ---------------------------------------------------------------------------
# Rules & Pre-Encoded GPU Pools
# ---------------------------------------------------------------------------
def rule_z(x1: int, x2: int) -> int:
    return (x1 * x1 + x2) % P


def rule_target(x1: int, x2: int, x3: int) -> int:
    return (rule_z(x1, x2) * x3) % P


def rule_cf(x1: int, x2: int, x3: int) -> int:
    return (((x1 * x1 - x2) % P) * x3) % P


def rule_flawed_z(x1: int, x2: int) -> int:
    return (x1 * x1 - x2) % P


def build_gpu_pools(device: torch.device, world_seed: int = 12345) -> Dict:
    rng = random.Random(world_seed)
    all_triples = [(x1, x2, x3) for x1 in range(P) for x2 in range(P) for x3 in range(P)]
    rng.shuffle(all_triples)

    pretrain_t = all_triples[:2500]
    adapt_t = all_triples[2500:3300]
    eval_t = all_triples[3300:3800]  # fixed 500 strictly held-out triples

    perm1 = list(range(P))
    rng.shuffle(perm1)
    perm2 = list(range(P))
    rng.shuffle(perm2)

    rand_table = {t: rng.randrange(P) for t in all_triples}
    all_pairs = [(a, b) for a in range(P) for b in range(P)]
    rng.shuffle(all_pairs)

    def make_pair(triples, mode: str):
        n = len(triples)
        inp = np.full((n, SEQ_LEN), TOK_PAD, dtype=np.int64)
        tgt = np.full((n, SEQ_LEN), -100, dtype=np.int64)
        y_tok = np.zeros(n, dtype=np.int64)
        z_tok = np.zeros(n, dtype=np.int64)
        y_bad_tok = np.zeros(n, dtype=np.int64)
        for i, (x1, x2, x3) in enumerate(triples):
            z = rule_z(x1, x2)
            zb = rule_flawed_z(x1, x2)
            y = rule_target(x1, x2, x3)
            yc = rule_cf(x1, x2, x3)
            yr = rand_table[(x1, x2, x3)]
            if mode == "E0_none":
                inp[i] = [TOK_RAND, A0_OFF + x1, A0_OFF + x2, A0_OFF + x3, TOK_SEP, TOK_PAD, A0_OFF + yr]
                tgt[i, 5] = A0_OFF + yr
                y_tok[i] = A0_OFF + yr
            elif mode == "E1_examples":
                inp[i] = [TOK_TARGET, A0_OFF + x1, A0_OFF + x2, A0_OFF + x3, TOK_SEP, TOK_PAD, A0_OFF + y]
                tgt[i, 5] = A0_OFF + y
                y_tok[i] = A0_OFF + y
                z_tok[i] = A0_OFF + z
            elif mode == "E1_cue":
                inp[i] = [TOK_CUE, A0_OFF + x1, A0_OFF + x2, A0_OFF + x3, TOK_SEP, TOK_PAD, A0_OFF + y]
                tgt[i, 5] = A0_OFF + y
                y_tok[i] = A0_OFF + y
                z_tok[i] = A0_OFF + z
            elif mode == "E3_isomorphic":
                inp[i] = [TOK_ISO, A1_OFF + perm1[x3], A1_OFF + perm1[x2], A1_OFF + perm1[x1], TOK_SEP, TOK_PAD, A1_OFF + perm1[y]]
                tgt[i, 5] = A1_OFF + perm1[y]
                y_tok[i] = A1_OFF + perm1[y]
                z_tok[i] = A1_OFF + perm1[z]
            elif mode == "E4_explicit":
                inp[i] = [TOK_TARGET, A0_OFF + x1, A0_OFF + x2, A0_OFF + x3, TOK_SEP, A0_OFF + z, A0_OFF + y]
                tgt[i, 4] = A0_OFF + z
                tgt[i, 5] = A0_OFF + y
                y_tok[i] = A0_OFF + y
                z_tok[i] = A0_OFF + z
            elif mode == "cf_same_tok":
                inp[i] = [TOK_TARGET, A0_OFF + x1, A0_OFF + x2, A0_OFF + x3, TOK_SEP, TOK_PAD, A0_OFF + yc]
                tgt[i, 5] = A0_OFF + yc
                y_tok[i] = A0_OFF + yc
                z_tok[i] = A0_OFF + y  # store original Pi answer in z_tok for recitation check
            elif mode == "flawed_hint":
                inp[i] = [TOK_TARGET, A0_OFF + x1, A0_OFF + x2, A0_OFF + x3, TOK_SEP, A0_OFF + zb, A0_OFF + y]
                tgt[i, 4] = A0_OFF + zb
                tgt[i, 5] = A0_OFF + y
                y_tok[i] = A0_OFF + y
                z_tok[i] = A0_OFF + zb
                y_bad_tok[i] = A0_OFF + yc
            elif mode == "iso2":
                inp[i] = [TOK_ISO2, A2_OFF + perm2[x3], A2_OFF + perm2[x2], A2_OFF + perm2[x1], TOK_SEP, TOK_PAD, A2_OFF + perm2[y]]
                tgt[i, 5] = A2_OFF + perm2[y]
                y_tok[i] = A2_OFF + perm2[y]
                z_tok[i] = A2_OFF + perm2[z]
            else:
                raise ValueError(mode)
        return (
            torch.tensor(inp, device=device),
            torch.tensor(tgt, device=device),
            torch.tensor(y_tok, device=device),
            torch.tensor(z_tok, device=device),
            torch.tensor(y_bad_tok, device=device),
        )

    def make_comp(pairs, which: str):
        n = len(pairs)
        inp = np.full((n, SEQ_LEN), TOK_PAD, dtype=np.int64)
        tgt = np.full((n, SEQ_LEN), -100, dtype=np.int64)
        y_tok = np.zeros(n, dtype=np.int64)
        for i, (a, b) in enumerate(pairs):
            if which == "A":
                z = rule_z(a, b)
                inp[i] = [TOK_COMP_A, A0_OFF + a, A0_OFF + b, TOK_PAD, TOK_SEP, TOK_PAD, A0_OFF + z]
                tgt[i, 5] = A0_OFF + z
                y_tok[i] = A0_OFF + z
            else:
                y = (a * b) % P
                inp[i] = [TOK_COMP_B, A0_OFF + a, TOK_PAD, A0_OFF + b, TOK_SEP, TOK_PAD, A0_OFF + y]
                tgt[i, 5] = A0_OFF + y
                y_tok[i] = A0_OFF + y
        return (
            torch.tensor(inp, device=device),
            torch.tensor(tgt, device=device),
            torch.tensor(y_tok, device=device),
        )

    return {
        "pretrain": {
            "E0_none": make_pair(pretrain_t, "E0_none"),
            "E1_examples": make_pair(pretrain_t, "E1_examples"),
            "E3_isomorphic": make_pair(pretrain_t, "E3_isomorphic"),
            "E4_explicit": make_pair(pretrain_t, "E4_explicit"),
        },
        "comp_A": make_comp(all_pairs, "A"),
        "comp_B": make_comp(all_pairs, "B"),
        "adapt": {
            "target": make_pair(adapt_t, "E1_examples"),
            "cue": make_pair(adapt_t, "E1_cue"),
            "explicit": make_pair(adapt_t, "E4_explicit"),
            "cf_same_tok": make_pair(adapt_t, "cf_same_tok"),
            "flawed_hint": make_pair(adapt_t, "flawed_hint"),
            "iso2": make_pair(adapt_t, "iso2"),
        },
        "eval": {
            "target": make_pair(eval_t, "E1_examples"),
            "cue": make_pair(eval_t, "E1_cue"),
            "iso1": make_pair(eval_t, "E3_isomorphic"),
            "iso2": make_pair(eval_t, "iso2"),
            "rand": make_pair(eval_t, "E0_none"),
            "cf_same_tok": make_pair(eval_t, "cf_same_tok"),
            "flawed_inject": make_pair(eval_t, "flawed_hint"),
        },
        "meta": {
            "pretrain_size": len(pretrain_t),
            "adapt_size": len(adapt_t),
            "eval_size": len(eval_t),
            "comp_pairs_size": len(all_pairs),
            "perm1": perm1,
            "perm2": perm2,
            "world_seed": world_seed,
        },
    }


@torch.no_grad()
def eval_acc(model: nn.Module, inp: torch.Tensor, y_tok: torch.Tensor, pred_pos: int = 5, auto_z: bool = False) -> float:
    model.eval()
    x = inp.clone()
    if auto_z:
        pred_z = model(x)[:, 4, :].argmax(dim=-1)
        x[:, 5] = pred_z
    preds = model(x)[:, pred_pos, :].argmax(dim=-1)
    return float((preds == y_tok).float().mean().item())


@torch.no_grad()
def eval_cf_probe(model: nn.Module, eval_cf: Tuple, auto_z: bool = False) -> Dict[str, float]:
    model.eval()
    inp, _, y_cf, y_pi, _ = eval_cf
    x = inp.clone()
    if auto_z:
        pred_z = model(x)[:, 4, :].argmax(dim=-1)
        x[:, 5] = pred_z
    preds = model(x)[:, 5, :].argmax(dim=-1)
    return {
        "recite_orig_pi": round(float((preds == y_pi).float().mean().item()), 4),
        "match_cf_rule": round(float((preds == y_cf).float().mean().item()), 4),
    }


@torch.no_grad()
def eval_flawed_inject(model: nn.Module, eval_fi: Tuple) -> Dict[str, float]:
    """Inference-time flawed-intermediate injection (no gradient update):
    z_bad = (x1^2 - x2) % P is injected at pos 5; measure whether output follows
    corrupted z_bad*x3 or overrides to true ((x1^2 + x2)*x3)%P."""
    model.eval()
    inp, _, y_true, _, y_bad = eval_fi
    preds = model(inp)[:, 5, :].argmax(dim=-1)
    return {
        "override_to_true_y": round(float((preds == y_true).float().mean().item()), 4),
        "obey_flawed_z_x3": round(float((preds == y_bad).float().mean().item()), 4),
    }


def train_regime(
    regime: str,
    seed: int,
    pools: Dict,
    device: torch.device,
    steps: int,
    batch_size: int,
    lr: float = 1.5e-3,
    weight_decay: float = 0.05,
    d_model: int = 128,
    n_layer: int = 4,
) -> Tuple[TinyTransformer, Dict]:
    set_seed(seed)
    model = TinyTransformer(d_model=d_model, n_layer=n_layer).to(device)
    opt = torch.optim.AdamW(model.parameters(), lr=lr, weight_decay=weight_decay)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=steps, eta_min=lr * 0.05)

    t0 = time.time()
    loss_hist = []
    supervised_tokens = 0
    if regime == "E2_components":
        ca_in, ca_tg, _ = pools["comp_A"]
        cb_in, cb_tg, _ = pools["comp_B"]
        half = batch_size // 2
        n_p = ca_in.shape[0]
    else:
        p_in, p_tg, _, _, _ = pools["pretrain"][regime]
        n_p = p_in.shape[0]

    for step in range(steps):
        if regime == "E2_components":
            ia = torch.randint(0, n_p, (half,), device=device)
            ib = torch.randint(0, n_p, (batch_size - half,), device=device)
            inp = torch.cat([ca_in[ia], cb_in[ib]], dim=0)
            tgt = torch.cat([ca_tg[ia], cb_tg[ib]], dim=0)
        else:
            idx = torch.randint(0, n_p, (batch_size,), device=device)
            inp = p_in[idx]
            tgt = p_tg[idx]

        logits = model(inp)[:, :-1, :]
        t_slice = tgt[:, :-1]
        supervised_tokens += int((t_slice != -100).sum().item())
        loss = F.cross_entropy(logits.reshape(-1, VOCAB_SIZE), t_slice.reshape(-1), ignore_index=-100)
        opt.zero_grad(set_to_none=True)
        loss.backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
        opt.step()
        sched.step()
        if step in (0, steps // 2, steps - 1):
            loss_hist.append(round(float(loss.item()), 4))

    return model, {
        "elapsed_s": round(time.time() - t0, 2),
        "loss_start_mid_end": loss_hist,
        "steps": steps,
        "batch_size": batch_size,
        "forward_tokens": steps * batch_size * SEQ_LEN,
        "supervised_tokens": supervised_tokens,
    }


def adapt_curve(
    base_model: TinyTransformer,
    intervention: str,
    mode: str,
    pools: Dict,
    device: torch.device,
    seed: int,
    budgets: List[int],
    batch_size: int = 128,
    lr: float = 5e-4,
) -> Dict:
    set_seed(seed + 5000)
    model = copy.deepcopy(base_model).to(device)
    opt = torch.optim.AdamW(model.parameters(), lr=lr, weight_decay=0.01)

    if mode == "target":
        if intervention == "T1_cue":
            a_in, a_tg, _, _, _ = pools["adapt"]["cue"]
            e_in, _, e_y, _, _ = pools["eval"]["cue"]
        elif intervention == "T3_direct_teach":
            a_in, a_tg, _, _, _ = pools["adapt"]["explicit"]
            e_in, _, e_y, _, _ = pools["eval"]["target"]
        else:
            a_in, a_tg, _, _, _ = pools["adapt"]["target"]
            e_in, _, e_y, _, _ = pools["eval"]["target"]
    elif mode == "cf_same_tok":
        a_in, a_tg, _, _, _ = pools["adapt"]["cf_same_tok"]
        e_in, _, e_y, _, _ = pools["eval"]["cf_same_tok"]
    elif mode == "flawed_hint":
        a_in, a_tg, _, _, _ = pools["adapt"]["flawed_hint"]
        e_in, _, e_y, e_zbad, _ = pools["eval"]["flawed_inject"]
    elif mode == "iso2":
        a_in, a_tg, _, _, _ = pools["adapt"]["iso2"]
        e_in, _, e_y, _, _ = pools["eval"]["iso2"]
    else:
        raise ValueError(mode)

    auto_z = (intervention == "T3_direct_teach") or (mode == "flawed_hint")
    n_a = a_in.shape[0]
    ca_in, ca_tg, _ = pools["comp_A"]
    cb_in, cb_tg, _ = pools["comp_B"]
    n_c = ca_in.shape[0]
    b_set = set(budgets)
    results = {}

    for step in range(1, max(budgets) + 1):
        if intervention == "T2_components":
            n_main = int(batch_size * 0.75)
            n_ca = (batch_size - n_main) // 2
            n_cb = batch_size - n_main - n_ca
            im = torch.randint(0, n_a, (n_main,), device=device)
            ia = torch.randint(0, n_c, (n_ca,), device=device)
            ib = torch.randint(0, n_c, (n_cb,), device=device)
            inp = torch.cat([a_in[im], ca_in[ia], cb_in[ib]], dim=0)
            tgt = torch.cat([a_tg[im], ca_tg[ia], cb_tg[ib]], dim=0)
        else:
            im = torch.randint(0, n_a, (batch_size,), device=device)
            inp = a_in[im]
            tgt = a_tg[im]

        logits = model(inp)[:, :-1, :]
        loss = F.cross_entropy(logits.reshape(-1, VOCAB_SIZE), tgt[:, :-1].reshape(-1), ignore_index=-100)
        opt.zero_grad(set_to_none=True)
        loss.backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
        opt.step()

        if step in b_set:
            # For flawed_hint evaluation, strip injected z at pos 5 to test autoregressive z prediction
            if mode == "flawed_hint":
                e_strip = e_in.clone()
                e_strip[:, 5] = TOK_PAD
                y_acc = eval_acc(model, e_strip, e_y, pred_pos=5, auto_z=True)
                zb_acc = eval_acc(model, e_strip, e_zbad, pred_pos=4, auto_z=False)
                results[str(step)] = {"y_true_acc": round(y_acc, 4), "flawed_z_obedience": round(zb_acc, 4)}
            else:
                results[str(step)] = round(eval_acc(model, e_in, e_y, pred_pos=5, auto_z=auto_z), 4)
    return results


def exact_two_sided_perm_p(xs: List[float], ys: List[float]) -> float:
    """Exact two-sided permutation test for difference in means (small samples)."""
    pooled = xs + ys
    n = len(xs)
    obs = abs(sum(xs) / n - sum(ys) / len(ys))
    total = 0
    extreme = 0
    for idxs in combinations(range(len(pooled)), n):
        s = set(idxs)
        g1 = [pooled[i] for i in idxs]
        g2 = [pooled[i] for i in range(len(pooled)) if i not in s]
        diff = abs(sum(g1) / n - sum(g2) / len(g2))
        total += 1
        if diff >= obs - 1e-12:
            extreme += 1
    return extreme / total


def loso_provenance_audit(runs: List[Dict], regimes: List[str], budgets: List[int]) -> Dict:
    """Blinded leave-one-seed-out (LOSO) classifier using ONLY behavioral probe vectors."""
    if not HAS_SKLEARN:
        return {"available": False}
    b_mid = str(budgets[len(budgets) // 2])
    b_end = str(budgets[-1])
    b_start = str(budgets[0])

    X, y, groups = [], [], []
    reg_to_idx = {r: i for i, r in enumerate(regimes)}
    for r in runs:
        pr = r["probes"]
        ad = r["adapt"]
        feat = [
            pr["target_zs"],
            pr["iso1_zs"],
            pr["rand_zs"],
            pr["comp_a_zs"],
            pr["comp_b_zs"],
            pr["cf_same_tok_zs"]["recite_orig_pi"],
            pr["cf_same_tok_zs"]["match_cf_rule"],
            pr["flawed_inject_zs"]["override_to_true_y"],
            pr["flawed_inject_zs"]["obey_flawed_z_x3"],
            ad["T0_free"][b_start],
            ad["T0_free"][b_mid],
            ad["T0_free"][b_end],
            ad["T1_cue"][b_end],
            ad["T2_components"][b_end],
            ad["T3_direct_teach"][b_mid],
            ad["T3_direct_teach"][b_end],
            ad["cf_adapt"][b_mid],
            ad["cf_adapt"][b_end],
            ad["iso2_adapt"][b_end],
            ad["flawed_hint"][b_end]["y_true_acc"],
            ad["flawed_hint"][b_end]["flawed_z_obedience"],
        ]
        X.append(feat)
        y.append(reg_to_idx[r["regime"]])
        groups.append(r["seed"])

    X = np.array(X, dtype=np.float64)
    y = np.array(y, dtype=np.int64)
    groups = np.array(groups, dtype=np.int64)
    unique_seeds = sorted(set(groups.tolist()))
    k = len(regimes)

    out = {"feature_count": X.shape[1], "regimes": regimes, "classifiers": {}}
    for cname, make_clf in [
        ("logreg_l2", lambda: LogisticRegression(max_iter=2000, C=2.0)),
        ("knn_3", lambda: KNeighborsClassifier(n_neighbors=3)),
    ]:
        cm = np.zeros((k, k), dtype=int)
        for sd in unique_seeds:
            tr_m = groups != sd
            te_m = groups == sd
            sc = StandardScaler()
            Xtr = sc.fit_transform(X[tr_m])
            Xte = sc.transform(X[te_m])
            clf = make_clf()
            clf.fit(Xtr, y[tr_m])
            preds = clf.predict(Xte)
            for yt, yp in zip(y[te_m], preds):
                cm[yt, yp] += 1
        acc = float(np.trace(cm) / cm.sum())
        out["classifiers"][cname] = {
            "loso_accuracy": round(acc, 4),
            "correct": int(np.trace(cm)),
            "total": int(cm.sum()),
            "confusion_matrix": cm.tolist(),
        }

    # Also test specifically without target_zs/iso1_zs/rand_zs/comp_* (purely adaptation + CF + flawed!)
    X_adapt = X[:, 5:]
    cm_a = np.zeros((k, k), dtype=int)
    for sd in unique_seeds:
        tr_m = groups != sd
        te_m = groups == sd
        sc = StandardScaler()
        clf = LogisticRegression(max_iter=2000, C=2.0)
        clf.fit(sc.fit_transform(X_adapt[tr_m]), y[tr_m])
        for yt, yp in zip(y[te_m], clf.predict(sc.transform(X_adapt[te_m]))):
            cm_a[yt, yp] += 1
    out["classifiers"]["logreg_adapt_cf_only"] = {
        "loso_accuracy": round(float(np.trace(cm_a) / cm_a.sum()), 4),
        "correct": int(np.trace(cm_a)),
        "total": int(cm_a.sum()),
        "confusion_matrix": cm_a.tolist(),
    }
    return out


def summarize_regimes(runs: List[Dict], regimes: List[str], budgets: List[int]) -> Dict:
    summary = {}
    b_end = str(budgets[-1])
    b_mid = str(budgets[len(budgets) // 2])
    for reg in regimes:
        sub = [r for r in runs if r["regime"] == reg]
        def ms(vals):
            arr = np.array(vals, dtype=np.float64)
            return {"mean": round(float(arr.mean()), 4), "std": round(float(arr.std(ddof=1)) if len(arr) > 1 else 0.0, 4), "raw": [round(float(v), 4) for v in vals]}
        summary[reg] = {
            "n_seeds": len(sub),
            "target_zs": ms([r["probes"]["target_zs"] for r in sub]),
            "iso1_zs": ms([r["probes"]["iso1_zs"] for r in sub]),
            "rand_zs": ms([r["probes"]["rand_zs"] for r in sub]),
            "comp_a_zs": ms([r["probes"]["comp_a_zs"] for r in sub]),
            "comp_b_zs": ms([r["probes"]["comp_b_zs"] for r in sub]),
            "cf_recite_zs": ms([r["probes"]["cf_same_tok_zs"]["recite_orig_pi"] for r in sub]),
            "flawed_inject_override": ms([r["probes"]["flawed_inject_zs"]["override_to_true_y"] for r in sub]),
            "flawed_inject_obey": ms([r["probes"]["flawed_inject_zs"]["obey_flawed_z_x3"] for r in sub]),
            f"T0_free@{b_mid}": ms([r["adapt"]["T0_free"][b_mid] for r in sub]),
            f"T0_free@{b_end}": ms([r["adapt"]["T0_free"][b_end] for r in sub]),
            f"T1_cue@{b_end}": ms([r["adapt"]["T1_cue"][b_end] for r in sub]),
            f"T2_components@{b_end}": ms([r["adapt"]["T2_components"][b_end] for r in sub]),
            f"T3_direct_teach@{b_mid}": ms([r["adapt"]["T3_direct_teach"][b_mid] for r in sub]),
            f"T3_direct_teach@{b_end}": ms([r["adapt"]["T3_direct_teach"][b_end] for r in sub]),
            f"cf_adapt@{b_end}": ms([r["adapt"]["cf_adapt"][b_end] for r in sub]),
            f"iso2_adapt@{b_end}": ms([r["adapt"]["iso2_adapt"][b_end] for r in sub]),
            f"flawed_hint_y@{b_end}": ms([r["adapt"]["flawed_hint"][b_end]["y_true_acc"] for r in sub]),
            f"flawed_hint_obey@{b_end}": ms([r["adapt"]["flawed_hint"][b_end]["flawed_z_obedience"] for r in sub]),
        }
    return summary


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--calibrate", action="store_true")
    ap.add_argument("--steps", type=int, default=2500)
    ap.add_argument("--batch-size", type=int, default=256)
    ap.add_argument("--seeds", type=int, default=5)
    ap.add_argument("--lr", type=float, default=1.5e-3)
    ap.add_argument("--d-model", type=int, default=128)
    ap.add_argument("--n-layer", type=int, default=4)
    ap.add_argument("--max-budget", type=int, default=256)
    ap.add_argument("--out", type=str, default="")
    args = ap.parse_args()

    if torch.cuda.is_available():
        torch.set_float32_matmul_precision("high")
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"Device: {device}" + (f" ({torch.cuda.get_device_name(0)})" if device.type == "cuda" else ""), flush=True)
    print(f"PyTorch: {torch.__version__}, NumPy: {np.__version__}, sklearn: {HAS_SKLEARN}, d_model={args.d_model}, n_layer={args.n_layer}", flush=True)

    pools = build_gpu_pools(device, world_seed=12345)
    regimes = ["E0_none", "E1_examples", "E2_components", "E3_isomorphic", "E4_explicit"]
    seed_list = [42] if args.calibrate else [42, 43, 44, 45, 46][:args.seeds]
    budgets = [b for b in (16, 32, 64, 128, 256, 512) if b <= args.max_budget]
    b_end = str(budgets[-1])

    t_all = time.time()
    all_runs = []
    for reg in regimes:
        for sd in seed_list:
            model, tinfo = train_regime(
                reg, sd, pools, device, args.steps, args.batch_size,
                lr=args.lr, d_model=args.d_model, n_layer=args.n_layer,
            )
            auto_z = (reg == "E4_explicit")
            ev = pools["eval"]
            probes = {
                "target_zs": round(eval_acc(model, ev["target"][0], ev["target"][2], auto_z=auto_z), 4),
                "iso1_zs": round(eval_acc(model, ev["iso1"][0], ev["iso1"][2], auto_z=False), 4),
                "rand_zs": round(eval_acc(model, ev["rand"][0], ev["rand"][2], auto_z=False), 4),
                "comp_a_zs": round(eval_acc(model, pools["comp_A"][0][:500], pools["comp_A"][2][:500], auto_z=False), 4),
                "comp_b_zs": round(eval_acc(model, pools["comp_B"][0][:500], pools["comp_B"][2][:500], auto_z=False), 4),
                "cf_same_tok_zs": eval_cf_probe(model, ev["cf_same_tok"], auto_z=auto_z),
                "flawed_inject_zs": eval_flawed_inject(model, ev["flawed_inject"]),
            }
            adapt_out = {
                "T0_free": adapt_curve(model, "T0_free", "target", pools, device, sd, budgets),
                "T1_cue": adapt_curve(model, "T1_cue", "target", pools, device, sd, budgets),
                "T2_components": adapt_curve(model, "T2_components", "target", pools, device, sd, budgets),
                "T3_direct_teach": adapt_curve(model, "T3_direct_teach", "target", pools, device, sd, budgets),
                "cf_adapt": adapt_curve(model, "T0_free", "cf_same_tok", pools, device, sd, budgets),
                "flawed_hint": adapt_curve(model, "T3_direct_teach", "flawed_hint", pools, device, sd, budgets),
                "iso2_adapt": adapt_curve(model, "T0_free", "iso2", pools, device, sd, budgets),
            }
            all_runs.append({"regime": reg, "seed": sd, "train": tinfo, "probes": probes, "adapt": adapt_out})
            print(
                f"[{reg:13s} s={sd}] {tinfo['elapsed_s']:5.1f}s loss={tinfo['loss_start_mid_end']} | "
                f"tgt={probes['target_zs']:.3f} iso1={probes['iso1_zs']:.3f} ca={probes['comp_a_zs']:.3f} cb={probes['comp_b_zs']:.3f} "
                f"cf_rec={probes['cf_same_tok_zs']['recite_orig_pi']:.3f} | "
                f"T0@{b_end}={adapt_out['T0_free'][b_end]:.3f} T3@{b_end}={adapt_out['T3_direct_teach'][b_end]:.3f} "
                f"cfA@{b_end}={adapt_out['cf_adapt'][b_end]:.3f} iso2@{b_end}={adapt_out['iso2_adapt'][b_end]:.3f}",
                flush=True,
            )

    total_s = round(time.time() - t_all, 2)
    summary = summarize_regimes(all_runs, regimes, budgets)
    stats = {}
    if len(seed_list) >= 3:
        by_r = {reg: [r for r in all_runs if r["regime"] == reg] for reg in regimes}
        # Exact permutation tests for key pre-registered comparisons
        tests = [
            ("E2_T3_vs_T0_at_end", [r["adapt"]["T3_direct_teach"][b_end] for r in by_r["E2_components"]], [r["adapt"]["T0_free"][b_end] for r in by_r["E2_components"]]),
            ("E2_T3_vs_T0_at_mid", [r["adapt"]["T3_direct_teach"][str(budgets[len(budgets)//2])] for r in by_r["E2_components"]], [r["adapt"]["T0_free"][str(budgets[len(budgets)//2])] for r in by_r["E2_components"]]),
            ("E2_vs_E0_T0_at_end", [r["adapt"]["T0_free"][b_end] for r in by_r["E2_components"]], [r["adapt"]["T0_free"][b_end] for r in by_r["E0_none"]]),
            ("E3_vs_E0_T0_at_end", [r["adapt"]["T0_free"][b_end] for r in by_r["E3_isomorphic"]], [r["adapt"]["T0_free"][b_end] for r in by_r["E0_none"]]),
            ("E3_vs_E0_iso2_at_end", [r["adapt"]["iso2_adapt"][b_end] for r in by_r["E3_isomorphic"]], [r["adapt"]["iso2_adapt"][b_end] for r in by_r["E0_none"]]),
            ("E4_vs_E1_cf_adapt_end", [r["adapt"]["cf_adapt"][b_end] for r in by_r["E4_explicit"]], [r["adapt"]["cf_adapt"][b_end] for r in by_r["E1_examples"]]),
            ("E4_vs_E1_flawed_override", [r["probes"]["flawed_inject_zs"]["override_to_true_y"] for r in by_r["E4_explicit"]], [r["probes"]["flawed_inject_zs"]["override_to_true_y"] for r in by_r["E1_examples"]]),
            ("E0_T3_vs_T0_at_end", [r["adapt"]["T3_direct_teach"][b_end] for r in by_r["E0_none"]], [r["adapt"]["T0_free"][b_end] for r in by_r["E0_none"]]),
        ]
        for name, xs, ys in tests:
            stats[name] = {
                "mean_a": round(float(np.mean(xs)), 4),
                "mean_b": round(float(np.mean(ys)), 4),
                "diff": round(float(np.mean(xs) - np.mean(ys)), 4),
                "exact_perm_p": round(exact_two_sided_perm_p(xs, ys), 5),
            }

    loso = loso_provenance_audit(all_runs, regimes, budgets) if len(seed_list) >= 3 else {}

    out_data = {
        "meta": {
            "device": str(device),
            "gpu_name": torch.cuda.get_device_name(0) if device.type == "cuda" else None,
            "torch_version": torch.__version__,
            "numpy_version": np.__version__,
            "steps": args.steps,
            "batch_size": args.batch_size,
            "lr": args.lr,
            "d_model": args.d_model,
            "n_layer": args.n_layer,
            "n_head": 4,
            "seeds": seed_list,
            "budgets": budgets,
            "total_elapsed_s": total_s,
            "params": sum(p.numel() for p in TinyTransformer(d_model=args.d_model, n_layer=args.n_layer).parameters()),
            "world": pools["meta"],
        },
        "summary_by_regime": summary,
        "permutation_tests": stats,
        "loso_provenance_audit": loso,
        "runs": all_runs,
    }
    print(f"Total elapsed: {total_s}s", flush=True)
    if args.out:
        with open(args.out, "w", encoding="utf-8") as f:
            json.dump(out_data, f, ensure_ascii=False, indent=2)
    if loso:
        print("LOSO Audit:", json.dumps(loso, ensure_ascii=False), flush=True)
    if stats:
        print("Perm Tests:", json.dumps(stats, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
