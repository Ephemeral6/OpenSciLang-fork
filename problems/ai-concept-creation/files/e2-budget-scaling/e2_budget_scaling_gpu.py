#!/usr/bin/env python3
"""Controlled E2 Budget-Scaling Study (Wave 4B).

Directly answers Open Problem #1 of `controlled-pretraining-probes`:
  "Extend `T0_free` outcome-only adaptation budget from 256 to 2,048 steps
   across `E0_none`, `E2_components`, and `E3_isomorphic` to test whether
   `E2_components` eventually discovers the composition spontaneously or
   remains stuck far below `T3_direct_teach`."

Uses the exact vocabulary, disjoint data pools (`world_seed=12345`), rules
`z = (x1^2 + x2) mod 17`, `y = (z * x3) mod 17`, and fast explicit SDPA causal
attention. Trains 3 regimes (`E0_none`, `E2_components`, `E3_isomorphic`) x 5
seeds (`42..46`) = 15 Transformers with strictly matched `forward_tokens` and
`supervised_tokens`, then tracks both `T0_free` (outcome-only) up to `2,048`
steps and `T3_direct_teach` reference up to `256` steps.
"""

from __future__ import annotations

import argparse
import copy
import json
import random
import time
from itertools import combinations
from typing import Dict, List, Tuple

import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F

P = 17
VOCAB_SIZE = 61
A0_OFF = 0
A1_OFF = 17
TOK_RAND = 51
TOK_TARGET = 52
TOK_COMP_A = 53
TOK_COMP_B = 54
TOK_ISO = 55
TOK_SEP = 58
TOK_PAD = 59
SEQ_LEN = 7


def set_seed(seed: int) -> None:
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


class Block(nn.Module):
    def __init__(self, d_model: int, n_head: int) -> None:
        super().__init__()
        self.n_head = n_head
        self.head_dim = d_model // n_head
        self.ln1 = nn.LayerNorm(d_model)
        self.qkv = nn.Linear(d_model, 3 * d_model)
        self.proj = nn.Linear(d_model, d_model)
        self.ln2 = nn.LayerNorm(d_model)
        self.mlp = nn.Sequential(
            nn.Linear(d_model, 4 * d_model),
            nn.GELU(),
            nn.Linear(4 * d_model, d_model),
        )

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        bsz, seqlen, d_model = x.shape
        h = self.ln1(x)
        q, k, v = self.qkv(h).chunk(3, dim=-1)
        q = q.view(bsz, seqlen, self.n_head, self.head_dim).transpose(1, 2)
        k = k.view(bsz, seqlen, self.n_head, self.head_dim).transpose(1, 2)
        v = v.view(bsz, seqlen, self.n_head, self.head_dim).transpose(1, 2)
        a = F.scaled_dot_product_attention(q, k, v, is_causal=True)
        a = a.transpose(1, 2).contiguous().view(bsz, seqlen, d_model)
        x = x + self.proj(a)
        x = x + self.mlp(self.ln2(x))
        return x


class TinyTransformer(nn.Module):
    def __init__(self, d_model: int = 96, n_layer: int = 3, n_head: int = 4) -> None:
        super().__init__()
        self.tok_emb = nn.Embedding(VOCAB_SIZE, d_model)
        self.pos_emb = nn.Embedding(SEQ_LEN, d_model)
        self.blocks = nn.ModuleList([Block(d_model, n_head) for _ in range(n_layer)])
        self.ln_f = nn.LayerNorm(d_model)
        self.head = nn.Linear(d_model, VOCAB_SIZE, bias=False)

    def forward(self, idx: torch.Tensor) -> torch.Tensor:
        _, seqlen = idx.shape
        pos = torch.arange(seqlen, device=idx.device).unsqueeze(0)
        x = self.tok_emb(idx) + self.pos_emb(pos)
        for blk in self.blocks:
            x = blk(x)
        return self.head(self.ln_f(x))


def rule_z(x1: int, x2: int) -> int:
    return (x1 * x1 + x2) % P


def rule_target(x1: int, x2: int, x3: int) -> int:
    return (rule_z(x1, x2) * x3) % P


def build_pools(device: torch.device, world_seed: int = 12345) -> Dict:
    rng = random.Random(world_seed)
    all_t = [(x1, x2, x3) for x1 in range(P) for x2 in range(P) for x3 in range(P)]
    rng.shuffle(all_t)
    pre_t = all_t[:2500]
    adapt_t = all_t[2500:3300]
    eval_t = all_t[3300:3800]
    perm1 = list(range(P))
    rng.shuffle(perm1)
    rand_table = {t: rng.randrange(P) for t in all_t}
    all_pairs = [(a, b) for a in range(P) for b in range(P)]
    rng.shuffle(all_pairs)

    def make_pair(triples, mode: str):
        n = len(triples)
        inp = np.full((n, SEQ_LEN), TOK_PAD, dtype=np.int64)
        tgt = np.full((n, SEQ_LEN), -100, dtype=np.int64)
        y_tok = np.zeros(n, dtype=np.int64)
        for i, (x1, x2, x3) in enumerate(triples):
            z = rule_z(x1, x2)
            y = rule_target(x1, x2, x3)
            yr = rand_table[(x1, x2, x3)]
            if mode == "E0_none":
                inp[i] = [TOK_RAND, A0_OFF + x1, A0_OFF + x2, A0_OFF + x3, TOK_SEP, TOK_PAD, A0_OFF + yr]
                tgt[i, 5] = A0_OFF + yr
                y_tok[i] = A0_OFF + yr
            elif mode == "target":
                inp[i] = [TOK_TARGET, A0_OFF + x1, A0_OFF + x2, A0_OFF + x3, TOK_SEP, TOK_PAD, A0_OFF + y]
                tgt[i, 5] = A0_OFF + y
                y_tok[i] = A0_OFF + y
            elif mode == "explicit":
                inp[i] = [TOK_TARGET, A0_OFF + x1, A0_OFF + x2, A0_OFF + x3, TOK_SEP, A0_OFF + z, A0_OFF + y]
                tgt[i, 4] = A0_OFF + z
                tgt[i, 5] = A0_OFF + y
                y_tok[i] = A0_OFF + y
            elif mode == "E3_isomorphic":
                inp[i] = [TOK_ISO, A1_OFF + perm1[x3], A1_OFF + perm1[x2], A1_OFF + perm1[x1], TOK_SEP, TOK_PAD, A1_OFF + perm1[y]]
                tgt[i, 5] = A1_OFF + perm1[y]
                y_tok[i] = A1_OFF + perm1[y]
            else:
                raise ValueError(mode)
        return (
            torch.tensor(inp, device=device),
            torch.tensor(tgt, device=device),
            torch.tensor(y_tok, device=device),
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
            "E0_none": make_pair(pre_t, "E0_none"),
            "E3_isomorphic": make_pair(pre_t, "E3_isomorphic"),
        },
        "comp_A": make_comp(all_pairs, "A"),
        "comp_B": make_comp(all_pairs, "B"),
        "adapt": {
            "target": make_pair(adapt_t, "target"),
            "explicit": make_pair(adapt_t, "explicit"),
        },
        "eval": {
            "target": make_pair(eval_t, "target"),
        },
        "meta": {"pretrain_size": len(pre_t), "adapt_size": len(adapt_t), "eval_size": len(eval_t), "world_seed": world_seed},
    }


@torch.no_grad()
def eval_acc(model: nn.Module, inp: torch.Tensor, y_tok: torch.Tensor, auto_z: bool = False) -> float:
    model.eval()
    x = inp.clone()
    if auto_z:
        x[:, 5] = model(x)[:, 4, :].argmax(dim=-1)
    preds = model(x)[:, 5, :].argmax(dim=-1)
    return float((preds == y_tok).float().mean().item())


def train_regime(
    regime: str,
    seed: int,
    pools: Dict,
    device: torch.device,
    steps: int,
    batch_size: int,
    d_model: int,
    n_layer: int,
) -> Tuple[TinyTransformer, Dict]:
    set_seed(seed)
    model = TinyTransformer(d_model=d_model, n_layer=n_layer).to(device)
    opt = torch.optim.AdamW(model.parameters(), lr=1.5e-3, weight_decay=0.05)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=steps, eta_min=7.5e-5)

    t0 = time.time()
    sup_tokens = 0
    if regime == "E2_components":
        ca_in, ca_tg, _ = pools["comp_A"]
        cb_in, cb_tg, _ = pools["comp_B"]
        half = batch_size // 2
        n_p = ca_in.shape[0]
    else:
        p_in, p_tg, _ = pools["pretrain"][regime]
        n_p = p_in.shape[0]

    for _ in range(steps):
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
        t_sl = tgt[:, :-1]
        sup_tokens += int((t_sl != -100).sum().item())
        loss = F.cross_entropy(logits.reshape(-1, VOCAB_SIZE), t_sl.reshape(-1), ignore_index=-100)
        opt.zero_grad(set_to_none=True)
        loss.backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
        opt.step()
        sched.step()

    return model, {
        "elapsed_s": round(time.time() - t0, 2),
        "forward_tokens": steps * batch_size * SEQ_LEN,
        "supervised_tokens": sup_tokens,
    }


def adapt_curve(
    base: TinyTransformer,
    mode: str,
    pools: Dict,
    device: torch.device,
    seed: int,
    budgets: List[int],
    batch_size: int = 128,
) -> Dict:
    set_seed(seed + 5000)
    model = copy.deepcopy(base).to(device)
    opt = torch.optim.AdamW(model.parameters(), lr=5e-4, weight_decay=0.01)
    a_in, a_tg, _ = pools["adapt"][mode]
    e_in, _, e_y = pools["eval"]["target"]
    auto_z = mode == "explicit"
    b_set = set(budgets)
    curve = {}
    t50 = None
    t90 = None
    for step in range(1, max(budgets) + 1):
        idx = torch.randint(0, a_in.shape[0], (batch_size,), device=device)
        inp, tgt = a_in[idx], a_tg[idx]
        logits = model(inp)[:, :-1, :]
        loss = F.cross_entropy(logits.reshape(-1, VOCAB_SIZE), tgt[:, :-1].reshape(-1), ignore_index=-100)
        opt.zero_grad(set_to_none=True)
        loss.backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
        opt.step()
        if step in b_set:
            acc = eval_acc(model, e_in, e_y, auto_z=auto_z)
            curve[str(step)] = round(acc, 4)
            if t50 is None and acc >= 0.50:
                t50 = step
            if t90 is None and acc >= 0.90:
                t90 = step
    return {"curve": curve, "t_acc_50": t50, "t_acc_90": t90}


def exact_perm_p(xs: List[float], ys: List[float]) -> float:
    pooled = xs + ys
    n = len(xs)
    obs = abs(sum(xs) / n - sum(ys) / len(ys))
    tot = ext = 0
    for idxs in combinations(range(len(pooled)), n):
        s = set(idxs)
        g1 = [pooled[i] for i in idxs]
        g2 = [pooled[i] for i in range(len(pooled)) if i not in s]
        tot += 1
        if abs(sum(g1) / n - sum(g2) / len(g2)) >= obs - 1e-12:
            ext += 1
    return ext / tot


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=1600)
    ap.add_argument("--batch-size", type=int, default=256)
    ap.add_argument("--seeds", type=int, default=5)
    ap.add_argument("--max-budget", type=int, default=2048)
    ap.add_argument("--d-model", type=int, default=96)
    ap.add_argument("--n-layer", type=int, default=3)
    ap.add_argument("--out", type=str, default="")
    args = ap.parse_args()

    if torch.cuda.is_available():
        torch.set_float32_matmul_precision("high")
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"Device: {device} | PyTorch: {torch.__version__} | d={args.d_model}, L={args.n_layer}", flush=True)

    pools = build_pools(device)
    regimes = ["E0_none", "E2_components", "E3_isomorphic"]
    seeds = [42, 43, 44, 45, 46][: args.seeds]
    t0_budgets = [b for b in (32, 64, 128, 256, 512, 1024, 2048) if b <= args.max_budget]
    t3_budgets = [32, 64, 128, 256]
    b_end = str(t0_budgets[-1])

    t0 = time.time()
    runs = []
    for reg in regimes:
        for sd in seeds:
            model, info = train_regime(reg, sd, pools, device, args.steps, args.batch_size, args.d_model, args.n_layer)
            ca = round(eval_acc(model, pools["comp_A"][0], pools["comp_A"][2]), 4)
            cb = round(eval_acc(model, pools["comp_B"][0], pools["comp_B"][2]), 4)
            t0_res = adapt_curve(model, "target", pools, device, sd, t0_budgets)
            t3_res = adapt_curve(model, "explicit", pools, device, sd, t3_budgets)
            rec = {
                "regime": reg,
                "seed": sd,
                "pretrain": info,
                "comp_A_acc": ca,
                "comp_B_acc": cb,
                "T0_free": t0_res,
                "T3_direct_teach": t3_res,
            }
            runs.append(rec)
            print(
                f"[{reg:13s} s={sd}] {info['elapsed_s']:4.1f}s ca={ca:.2f} cb={cb:.2f} | "
                f"T0@256={t0_res['curve'].get('256', -1):.3f} @{b_end}={t0_res['curve'][b_end]:.3f} "
                f"| T3@256={t3_res['curve']['256']:.3f} | gap@256={t3_res['curve']['256']-t0_res['curve'].get('256',0):.3f}",
                flush=True,
            )

    by_r = {r: [x for x in runs if x["regime"] == r] for r in regimes}
    summary = {}
    for r in regimes:
        sub = by_r[r]

        def ms(vals):
            arr = np.array(vals, dtype=float)
            return {"mean": round(float(arr.mean()), 4), "std": round(float(arr.std(ddof=1)) if len(arr) > 1 else 0.0, 4), "raw": [round(float(v), 4) for v in vals]}

        summary[r] = {
            "T0@256": ms([x["T0_free"]["curve"]["256"] for x in sub]),
            f"T0@{b_end}": ms([x["T0_free"]["curve"][b_end] for x in sub]),
            "T3@256": ms([x["T3_direct_teach"]["curve"]["256"] for x in sub]),
            "gap_T3_256_minus_T0_end": ms([x["T3_direct_teach"]["curve"]["256"] - x["T0_free"]["curve"][b_end] for x in sub]),
        }

    stats = {}
    if len(seeds) >= 3:
        for mkey, fn in [
            ("T0@256", lambda x: x["T0_free"]["curve"]["256"]),
            (f"T0@{b_end}", lambda x: x["T0_free"]["curve"][b_end]),
            ("T3@256", lambda x: x["T3_direct_teach"]["curve"]["256"]),
        ]:
            for ra, rb in (("E2_components", "E0_none"), ("E3_isomorphic", "E0_none"), ("E2_components", "E3_isomorphic")):
                xs = [fn(x) for x in by_r[ra]]
                ys = [fn(x) for x in by_r[rb]]
                stats[f"{mkey}:{ra}_vs_{rb}"] = {
                    "mean_a": round(float(np.mean(xs)), 4),
                    "mean_b": round(float(np.mean(ys)), 4),
                    "diff": round(float(np.mean(xs) - np.mean(ys)), 4),
                    "exact_perm_p": round(exact_perm_p(xs, ys), 5),
                }

    out = {
        "meta": {
            "device": str(device),
            "gpu_name": torch.cuda.get_device_name(0) if device.type == "cuda" else None,
            "torch_version": torch.__version__,
            "steps": args.steps,
            "batch_size": args.batch_size,
            "d_model": args.d_model,
            "n_layer": args.n_layer,
            "params": sum(p.numel() for p in TinyTransformer(args.d_model, args.n_layer).parameters()),
            "t0_budgets": t0_budgets,
            "t3_budgets": t3_budgets,
            "seeds": seeds,
            "total_elapsed_s": round(time.time() - t0, 2),
        },
        "summary_by_regime": summary,
        "permutation_tests": stats,
        "runs": runs,
    }
    print(f"Total elapsed: {out['meta']['total_elapsed_s']}s", flush=True)
    if args.out:
        with open(args.out, "w", encoding="utf-8") as f:
            json.dump(out, f, ensure_ascii=False, indent=2)


if __name__ == "__main__":
    main()
