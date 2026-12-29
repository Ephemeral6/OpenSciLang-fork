#!/usr/bin/env python3
"""Controlled Track E Neural GPU Experiment (Pillar 5: framework-next-discovery).

Tests whether receiving a complete structural principle (G_full) versus a
length-matched principle missing a key step (G_ablated) or length-matched
generic advice (G_generic) — ALL with IDENTICAL executable tool access and
matched compute/practice steps — differentially improves:
  1. Tool-Fluency Score (M_fluency): new tasks solvable inside the original
     question space using the shared tool primitive g(x1, x2) = (x1^2 + x2) mod 17.
  2. New-Question / Expressibility Score (M_novel): discovering a novel
     second-order compositional invariant
       y_novel = ((g(x1, x2) + g(x2, x3)) * x1) mod 17
     in a held-out Stage-2 environment under outcome-only adaptation.

Runs 3 randomized groups x 5 independent seeds = 15 Transformers on GPU,
with exact two-sided permutation tests across all group pairs.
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
VOCAB_SIZE = 32
# 0..16: digits mod 17
TOK_TOOL = 17      # executable primitive g(x1, x2) = (x1^2 + x2) mod 17
TOK_STAGE1 = 18    # Stage-1 principle exposure
TOK_GENERIC = 19   # Stage-1 generic advice task
TOK_NOVEL = 20     # Stage-2 novel second-order invariant
TOK_FLUENCY = 21   # Stage-2 fluency check (using tool in original space)
TOK_SEP = 22
TOK_PAD = 23
SEQ_LEN = 7        # [TASK, x1, x2, x3, SEP, slot_mid, slot_y]


def set_seed(seed: int) -> None:
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


class Block(nn.Module):
    def __init__(self, d_model: int, n_head: int) -> None:
        super().__init__()
        self.ln1 = nn.LayerNorm(d_model)
        self.attn = nn.MultiheadAttention(d_model, n_head, batch_first=True)
        self.ln2 = nn.LayerNorm(d_model)
        self.mlp = nn.Sequential(
            nn.Linear(d_model, 4 * d_model),
            nn.GELU(),
            nn.Linear(4 * d_model, d_model),
        )

    def forward(self, x: torch.Tensor, mask: torch.Tensor) -> torch.Tensor:
        h = self.ln1(x)
        a, _ = self.attn(h, h, h, attn_mask=mask, need_weights=False)
        x = x + a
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
        self.register_buffer(
            "causal_mask",
            torch.triu(torch.full((SEQ_LEN, SEQ_LEN), float("-inf")), diagonal=1),
        )

    def forward(self, idx: torch.Tensor) -> torch.Tensor:
        _, T = idx.shape
        pos = torch.arange(T, device=idx.device).unsqueeze(0)
        x = self.tok_emb(idx) + self.pos_emb(pos)
        m = self.causal_mask[:T, :T]
        for blk in self.blocks:
            x = blk(x, m)
        return self.head(self.ln_f(x))


def tool_g(x1: int, x2: int) -> int:
    return (x1 * x1 + x2) % P


def tool_g_ablated(x1: int, x2: int) -> int:
    # Missing/corrupted key step: sign flip in g(x1, x2)
    return (x1 * x1 - x2) % P


def stage1_y(x1: int, x2: int, x3: int) -> int:
    return (tool_g(x1, x2) * x3) % P


def stage2_novel_y(x1: int, x2: int, x3: int) -> int:
    return (((tool_g(x1, x2) + tool_g(x2, x3)) % P) * x1) % P


def stage2_generic_y(x1: int, x2: int, x3: int) -> int:
    return (x1 + x2 + x3) % P


def build_pools(device: torch.device, world_seed: int = 54321) -> Dict:
    rng = random.Random(world_seed)
    all_t = [(x1, x2, x3) for x1 in range(P) for x2 in range(P) for x3 in range(P)]
    rng.shuffle(all_t)
    s1_t = all_t[:2500]
    s2_adapt_t = all_t[2500:3400]
    eval_t = all_t[3400:3900]  # 500 strictly held-out triples
    all_pairs = [(a, b) for a in range(P) for b in range(P)]

    def enc_triples(triples, mode: str):
        n = len(triples)
        inp = np.full((n, SEQ_LEN), TOK_PAD, dtype=np.int64)
        tgt = np.full((n, SEQ_LEN), -100, dtype=np.int64)
        y_tok = np.zeros(n, dtype=np.int64)
        for i, (x1, x2, x3) in enumerate(triples):
            g = tool_g(x1, x2)
            gb = tool_g_ablated(x1, x2)
            y1 = stage1_y(x1, x2, x3)
            yn = stage2_novel_y(x1, x2, x3)
            yg = stage2_generic_y(x1, x2, x3)
            if mode == "G_full":
                inp[i] = [TOK_STAGE1, x1, x2, x3, TOK_SEP, g, y1]
                tgt[i, 4] = g
                tgt[i, 5] = y1
                y_tok[i] = y1
            elif mode == "G_ablated":
                # Identical length & exact same supervised token count, corrupted key step!
                inp[i] = [TOK_STAGE1, x1, x2, x3, TOK_SEP, gb, y1]
                tgt[i, 4] = gb
                tgt[i, 5] = y1
                y_tok[i] = y1
            elif mode == "G_generic":
                # Identical length & exact same supervised token count, generic arithmetic advice!
                inp[i] = [TOK_GENERIC, x1, x2, x3, TOK_SEP, x1, yg]
                tgt[i, 4] = x1
                tgt[i, 5] = yg
                y_tok[i] = yg
            elif mode == "fluency_given_g":
                # Given exact tool output g at pos 5, compute original-space output y1
                inp[i] = [TOK_FLUENCY, x1, x2, x3, TOK_SEP, g, y1]
                tgt[i, 5] = y1
                y_tok[i] = y1
            elif mode == "novel_outcome":
                inp[i] = [TOK_NOVEL, x1, x2, x3, TOK_SEP, TOK_PAD, yn]
                tgt[i, 5] = yn
                y_tok[i] = yn
            elif mode == "novel_with_g":
                # Also test expressibility when tool g(x1, x2) is directly placed in scratchpad
                inp[i] = [TOK_NOVEL, x1, x2, x3, TOK_SEP, g, yn]
                tgt[i, 4] = g
                tgt[i, 5] = yn
                y_tok[i] = yn
            elif mode == "distractor_s1":
                inp[i] = [TOK_NOVEL, x1, x2, x3, TOK_SEP, TOK_PAD, y1]
                y_tok[i] = y1
            else:
                raise ValueError(mode)
        return (
            torch.tensor(inp, device=device),
            torch.tensor(tgt, device=device),
            torch.tensor(y_tok, device=device),
        )

    def enc_tool(pairs):
        n = len(pairs)
        inp = np.full((n, SEQ_LEN), TOK_PAD, dtype=np.int64)
        tgt = np.full((n, SEQ_LEN), -100, dtype=np.int64)
        y_tok = np.zeros(n, dtype=np.int64)
        for i, (a, b) in enumerate(pairs):
            g = tool_g(a, b)
            inp[i] = [TOK_TOOL, a, b, TOK_PAD, TOK_SEP, TOK_PAD, g]
            tgt[i, 5] = g
            y_tok[i] = g
        return (
            torch.tensor(inp, device=device),
            torch.tensor(tgt, device=device),
            torch.tensor(y_tok, device=device),
        )

    return {
        "tool": enc_tool(all_pairs),
        "s1": {g: enc_triples(s1_t, g) for g in ("G_full", "G_ablated", "G_generic")},
        "s2_adapt": {
            "fluency": enc_triples(s2_adapt_t, "fluency_given_g"),
            "novel_outcome": enc_triples(s2_adapt_t, "novel_outcome"),
            "novel_with_g": enc_triples(s2_adapt_t, "novel_with_g"),
        },
        "eval": {
            "fluency": enc_triples(eval_t, "fluency_given_g"),
            "novel_outcome": enc_triples(eval_t, "novel_outcome"),
            "novel_with_g": enc_triples(eval_t, "novel_with_g"),
            "distractor_s1": enc_triples(eval_t, "distractor_s1"),
        },
        "meta": {"s1_size": len(s1_t), "s2_adapt_size": len(s2_adapt_t), "eval_size": len(eval_t), "world_seed": world_seed},
    }


@torch.no_grad()
def eval_acc(model: nn.Module, inp: torch.Tensor, y_tok: torch.Tensor, pred_pos: int = 5, auto_z: bool = False) -> float:
    model.eval()
    x = inp.clone()
    if auto_z:
        x[:, 5] = model(x)[:, 4, :].argmax(dim=-1)
    preds = model(x)[:, pred_pos, :].argmax(dim=-1)
    return float((preds == y_tok).float().mean().item())


def train_stage1(group: str, seed: int, pools: Dict, device: torch.device, steps: int, batch_size: int) -> Tuple[TinyTransformer, Dict]:
    set_seed(seed)
    model = TinyTransformer().to(device)
    opt = torch.optim.AdamW(model.parameters(), lr=1.5e-3, weight_decay=0.05)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=steps, eta_min=1e-4)

    tl_in, tl_tg, _ = pools["tool"]
    s1_in, s1_tg, _ = pools["s1"][group]
    half = batch_size // 2
    t0 = time.time()
    sup_tokens = 0
    losses = []

    for step in range(steps):
        it = torch.randint(0, tl_in.shape[0], (half,), device=device)
        is1 = torch.randint(0, s1_in.shape[0], (batch_size - half,), device=device)
        inp = torch.cat([tl_in[it], s1_in[is1]], dim=0)
        tgt = torch.cat([tl_tg[it], s1_tg[is1]], dim=0)
        logits = model(inp)[:, :-1, :]
        t_sl = tgt[:, :-1]
        sup_tokens += int((t_sl != -100).sum().item())
        loss = F.cross_entropy(logits.reshape(-1, VOCAB_SIZE), t_sl.reshape(-1), ignore_index=-100)
        opt.zero_grad(set_to_none=True)
        loss.backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
        opt.step()
        sched.step()
        if step in (0, steps // 2, steps - 1):
            losses.append(round(float(loss.item()), 4))

    return model, {
        "elapsed_s": round(time.time() - t0, 2),
        "losses": losses,
        "forward_tokens": steps * batch_size * SEQ_LEN,
        "supervised_tokens": sup_tokens,
    }


def stage2_adapt(base: TinyTransformer, task: str, pools: Dict, device: torch.device, seed: int, budgets: List[int], batch_size: int = 128) -> Dict:
    set_seed(seed + 8000)
    model = copy.deepcopy(base).to(device)
    opt = torch.optim.AdamW(model.parameters(), lr=6e-4, weight_decay=0.01)
    a_in, a_tg, _ = pools["s2_adapt"][task]
    e_in, _, e_y = pools["eval"][task]
    auto_z = (task == "novel_with_g")
    b_set = set(budgets)
    out = {}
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
            out[str(step)] = round(eval_acc(model, e_in, e_y, auto_z=auto_z), 4)
    return out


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
    ap.add_argument("--steps", type=int, default=1400)
    ap.add_argument("--batch-size", type=int, default=256)
    ap.add_argument("--seeds", type=int, default=5)
    ap.add_argument("--max-budget", type=int, default=256)
    ap.add_argument("--out", type=str, default="")
    args = ap.parse_args()

    if torch.cuda.is_available():
        torch.set_float32_matmul_precision("high")
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"Device: {device} | PyTorch: {torch.__version__}", flush=True)

    pools = build_pools(device)
    groups = ["G_full", "G_ablated", "G_generic"]
    seeds = [42, 43, 44, 45, 46][:args.seeds]
    budgets = [b for b in (16, 32, 64, 128, 256, 512) if b <= args.max_budget]
    b_end = str(budgets[-1])

    t0 = time.time()
    runs = []
    for grp in groups:
        for sd in seeds:
            model, info = train_stage1(grp, sd, pools, device, args.steps, args.batch_size)
            tool_acc = round(eval_acc(model, pools["tool"][0], pools["tool"][2]), 4)
            flu = stage2_adapt(model, "fluency", pools, device, sd, budgets)
            nov_out = stage2_adapt(model, "novel_outcome", pools, device, sd, budgets)
            nov_g = stage2_adapt(model, "novel_with_g", pools, device, sd, budgets)
            rec = {
                "group": grp,
                "seed": sd,
                "stage1": info,
                "tool_acc_after_s1": tool_acc,
                "stage2": {
                    "fluency_given_g": flu,
                    "novel_outcome": nov_out,
                    "novel_with_g": nov_g,
                },
            }
            runs.append(rec)
            print(
                f"[{grp:9s} s={sd}] {info['elapsed_s']:4.1f}s tool={tool_acc:.3f} | "
                f"flu@{b_end}={flu[b_end]:.3f} novOut@{b_end}={nov_out[b_end]:.3f} novG@{b_end}={nov_g[b_end]:.3f}",
                flush=True,
            )

    by_g = {g: [r for r in runs if r["group"] == g] for g in groups}
    summary = {}
    for g in groups:
        sub = by_g[g]
        def ms(vals):
            arr = np.array(vals, dtype=float)
            return {"mean": round(float(arr.mean()), 4), "std": round(float(arr.std(ddof=1)) if len(arr) > 1 else 0.0, 4), "raw": [round(float(v), 4) for v in vals]}
        summary[g] = {
            "tool_acc_after_s1": ms([r["tool_acc_after_s1"] for r in sub]),
            f"fluency@{b_end}": ms([r["stage2"]["fluency_given_g"][b_end] for r in sub]),
            f"novel_outcome@{b_end}": ms([r["stage2"]["novel_outcome"][b_end] for r in sub]),
            f"novel_with_g@{b_end}": ms([r["stage2"]["novel_with_g"][b_end] for r in sub]),
        }

    stats = {}
    if len(seeds) >= 3:
        for metric_key, extract in [
            ("fluency_end", lambda r: r["stage2"]["fluency_given_g"][b_end]),
            ("novel_outcome_end", lambda r: r["stage2"]["novel_outcome"][b_end]),
            ("novel_with_g_end", lambda r: r["stage2"]["novel_with_g"][b_end]),
        ]:
            for ga, gb in (("G_full", "G_ablated"), ("G_full", "G_generic"), ("G_ablated", "G_generic")):
                xs = [extract(r) for r in by_g[ga]]
                ys = [extract(r) for r in by_g[gb]]
                stats[f"{metric_key}:{ga}_vs_{gb}"] = {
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
            "seeds": seeds,
            "budgets": budgets,
            "total_elapsed_s": round(time.time() - t0, 2),
            "params": sum(p.numel() for p in TinyTransformer().parameters()),
            "world": pools["meta"],
        },
        "summary_by_group": summary,
        "permutation_tests": stats,
        "runs": runs,
    }
    print(f"Total elapsed: {out['meta']['total_elapsed_s']}s", flush=True)
    if args.out:
        with open(args.out, "w", encoding="utf-8") as f:
            json.dump(out, f, ensure_ascii=False, indent=2)


if __name__ == "__main__":
    main()
