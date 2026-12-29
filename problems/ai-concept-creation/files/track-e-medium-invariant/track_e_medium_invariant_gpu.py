#!/usr/bin/env python3
"""Track E Medium-Difficulty Novel Invariant & Extended Budget Study (Wave 4A).

Directly answers Open Problem #1 of `framework-next-discovery`:
  "Test an intermediate-difficulty novel invariant (e.g. `((g(x1,x2)+x3)*x1)%17`)
   and extend Stage-2 budgets to `2,048` steps to see whether `G_full` merely
   accelerates convergence or unlocks qualitatively new discovery once out of
   the floor regime."

Same 3 compute-matched Stage-1 groups (G_full, G_ablated, G_generic) x 5 seeds
(42..46) = 15 Transformers with strictly identical `forward_tokens` and
`supervised_tokens`, identical executable tool `g(x1,x2) = (x1^2 + x2) mod 17`,
using fast explicit SDPA causal attention so 2,048-step Stage-2 curves run fast.
Also tracks a negative control `stage1_distractor` / `fluency_given_g` and reports
exact first-crossing step (`t_acc_50`, `t_acc_90`) per seed to distinguish
"faster convergence" from "qualitatively unlocked breakthrough".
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
TOK_TOOL = 17
TOK_STAGE1 = 18
TOK_GENERIC = 19
TOK_NOVEL = 20
TOK_FLUENCY = 21
TOK_SEP = 22
TOK_PAD = 23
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


def tool_g(x1: int, x2: int) -> int:
    return (x1 * x1 + x2) % P


def tool_g_ablated(x1: int, x2: int) -> int:
    return (x1 * x1 - x2) % P


def stage1_y(x1: int, x2: int, x3: int) -> int:
    return (tool_g(x1, x2) * x3) % P


def stage2_med_novel_y(x1: int, x2: int, x3: int) -> int:
    # Intermediate-difficulty novel invariant (removes second g(x2,x3) lookup)
    return (((tool_g(x1, x2) + x3) % P) * x1) % P


def stage2_generic_y(x1: int, x2: int, x3: int) -> int:
    return (x1 + x2 + x3) % P


def build_pools(device: torch.device, world_seed: int = 54321) -> Dict:
    rng = random.Random(world_seed)
    all_t = [(x1, x2, x3) for x1 in range(P) for x2 in range(P) for x3 in range(P)]
    rng.shuffle(all_t)
    s1_t = all_t[:2500]
    s2_adapt_t = all_t[2500:3400]
    eval_t = all_t[3400:3900]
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
            yn = stage2_med_novel_y(x1, x2, x3)
            yg = stage2_generic_y(x1, x2, x3)
            if mode == "G_full":
                inp[i] = [TOK_STAGE1, x1, x2, x3, TOK_SEP, g, y1]
                tgt[i, 4] = g
                tgt[i, 5] = y1
                y_tok[i] = y1
            elif mode == "G_ablated":
                inp[i] = [TOK_STAGE1, x1, x2, x3, TOK_SEP, gb, y1]
                tgt[i, 4] = gb
                tgt[i, 5] = y1
                y_tok[i] = y1
            elif mode == "G_generic":
                inp[i] = [TOK_GENERIC, x1, x2, x3, TOK_SEP, x1, yg]
                tgt[i, 4] = x1
                tgt[i, 5] = yg
                y_tok[i] = yg
            elif mode == "fluency_given_g":
                inp[i] = [TOK_FLUENCY, x1, x2, x3, TOK_SEP, g, y1]
                tgt[i, 5] = y1
                y_tok[i] = y1
            elif mode == "med_outcome":
                inp[i] = [TOK_NOVEL, x1, x2, x3, TOK_SEP, TOK_PAD, yn]
                tgt[i, 5] = yn
                y_tok[i] = yn
            elif mode == "med_with_g":
                inp[i] = [TOK_NOVEL, x1, x2, x3, TOK_SEP, g, yn]
                tgt[i, 4] = g
                tgt[i, 5] = yn
                y_tok[i] = yn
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
            "med_outcome": enc_triples(s2_adapt_t, "med_outcome"),
            "med_with_g": enc_triples(s2_adapt_t, "med_with_g"),
        },
        "eval": {
            "fluency": enc_triples(eval_t, "fluency_given_g"),
            "med_outcome": enc_triples(eval_t, "med_outcome"),
            "med_with_g": enc_triples(eval_t, "med_with_g"),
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


def stage2_adapt(
    base: TinyTransformer,
    task: str,
    pools: Dict,
    device: torch.device,
    seed: int,
    budgets: List[int],
    batch_size: int = 128,
) -> Dict:
    set_seed(seed + 8000)
    model = copy.deepcopy(base).to(device)
    opt = torch.optim.AdamW(model.parameters(), lr=6e-4, weight_decay=0.01)
    a_in, a_tg, _ = pools["s2_adapt"][task]
    e_in, _, e_y = pools["eval"][task]
    auto_z = task == "med_with_g"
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
    ap.add_argument("--steps", type=int, default=1200)
    ap.add_argument("--batch-size", type=int, default=256)
    ap.add_argument("--seeds", type=int, default=5)
    ap.add_argument("--max-budget", type=int, default=2048)
    ap.add_argument("--out", type=str, default="")
    args = ap.parse_args()

    if torch.cuda.is_available():
        torch.set_float32_matmul_precision("high")
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"Device: {device} | PyTorch: {torch.__version__}", flush=True)

    pools = build_pools(device)
    groups = ["G_full", "G_ablated", "G_generic"]
    seeds = [42, 43, 44, 45, 46][: args.seeds]
    budgets = [b for b in (32, 64, 128, 256, 512, 1024, 2048) if b <= args.max_budget]
    b_mid = "256" if "256" in map(str, budgets) else str(budgets[0])
    b_end = str(budgets[-1])

    t0 = time.time()
    runs = []
    for grp in groups:
        for sd in seeds:
            model, info = train_stage1(grp, sd, pools, device, args.steps, args.batch_size)
            tool_acc = round(eval_acc(model, pools["tool"][0], pools["tool"][2]), 4)
            flu = stage2_adapt(model, "fluency", pools, device, sd, [b for b in budgets if b <= 512])
            med_out = stage2_adapt(model, "med_outcome", pools, device, sd, budgets)
            med_g = stage2_adapt(model, "med_with_g", pools, device, sd, budgets)
            rec = {
                "group": grp,
                "seed": sd,
                "stage1": info,
                "tool_acc_after_s1": tool_acc,
                "stage2": {
                    "fluency_given_g": flu,
                    "med_outcome": med_out,
                    "med_with_g": med_g,
                },
            }
            runs.append(rec)
            print(
                f"[{grp:9s} s={sd}] {info['elapsed_s']:4.1f}s tool={tool_acc:.3f} | "
                f"flu@{b_mid}={flu['curve'][b_mid]:.3f} | "
                f"medOut@{b_mid}={med_out['curve'][b_mid]:.3f} @{b_end}={med_out['curve'][b_end]:.3f} | "
                f"medG@{b_mid}={med_g['curve'][b_mid]:.3f} @{b_end}={med_g['curve'][b_end]:.3f}",
                flush=True,
            )

    by_g = {g: [r for r in runs if r["group"] == g] for g in groups}
    summary = {}
    for g in groups:
        sub = by_g[g]

        def ms(vals):
            arr = np.array(vals, dtype=float)
            return {
                "mean": round(float(arr.mean()), 4),
                "std": round(float(arr.std(ddof=1)) if len(arr) > 1 else 0.0, 4),
                "raw": [round(float(v), 4) for v in vals],
            }

        summary[g] = {
            "tool_acc_after_s1": ms([r["tool_acc_after_s1"] for r in sub]),
            f"fluency@{b_mid}": ms([r["stage2"]["fluency_given_g"]["curve"][b_mid] for r in sub]),
            f"med_outcome@{b_mid}": ms([r["stage2"]["med_outcome"]["curve"][b_mid] for r in sub]),
            f"med_outcome@{b_end}": ms([r["stage2"]["med_outcome"]["curve"][b_end] for r in sub]),
            f"med_with_g@{b_mid}": ms([r["stage2"]["med_with_g"]["curve"][b_mid] for r in sub]),
            f"med_with_g@{b_end}": ms([r["stage2"]["med_with_g"]["curve"][b_end] for r in sub]),
        }

    stats = {}
    if len(seeds) >= 3:
        for metric_key, extract in [
            (f"fluency@{b_mid}", lambda r: r["stage2"]["fluency_given_g"]["curve"][b_mid]),
            (f"med_outcome@{b_mid}", lambda r: r["stage2"]["med_outcome"]["curve"][b_mid]),
            (f"med_outcome@{b_end}", lambda r: r["stage2"]["med_outcome"]["curve"][b_end]),
            (f"med_with_g@{b_mid}", lambda r: r["stage2"]["med_with_g"]["curve"][b_mid]),
            (f"med_with_g@{b_end}", lambda r: r["stage2"]["med_with_g"]["curve"][b_end]),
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
            "novel_rule": "((g(x1,x2) + x3) * x1) mod 17",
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
