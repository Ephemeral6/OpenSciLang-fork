#!/usr/bin/env python3
"""Track E Minimal 1-Operator Transfer & Data-Fraction Boundary Study (Wave 4C).

Follow-up to `framework-next-discovery` and `track-e-medium-invariant`:
Both prior studies left Stage-2 novel invariants at the ~0.09-0.12 floor under
`s2_adapt_size=900` (18.3% of 4,913 triples mod 17), even at 2,048 steps!

This study strips the novel rule down to the MINIMAL 1-operator composition
using the exact shared tool `g(x1,x2) = (x1^2 + x2) mod 17`:
  y_min = (g(x1, x2) + x3) mod 17
and runs a 2x3 factorial across:
  - Stage-1 group: {G_full, G_ablated, G_generic} (strictly compute-matched!)
  - Stage-2 adaptation pool fraction: {900 (18.3%), 2200 (44.8%)}
with 5 seeds (42..46) = 15 Stage-1 models x 2 adaptation pools, logging
`min_outcome` AND `min_with_g` curves across B in [32, 64, 128, 256, 512, 1024]
to locate the exact complexity/data boundary where Stage-1 principles unlock
qualitatively faster or genuinely new operator composition!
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


def build_pools(device: torch.device, world_seed: int = 54321) -> Dict:
    rng = random.Random(world_seed)
    all_t = [(x1, x2, x3) for x1 in range(P) for x2 in range(P) for x3 in range(P)]
    rng.shuffle(all_t)
    s1_t = all_t[:2200]
    s2_900 = all_t[2200:3100]
    s2_2200 = all_t[2200:4400]
    eval_t = all_t[4400:]  # strictly disjoint 513 held-out triples!
    all_pairs = [(a, b) for a in range(P) for b in range(P)]

    def enc_triples(triples, mode: str):
        n = len(triples)
        inp = np.full((n, SEQ_LEN), TOK_PAD, dtype=np.int64)
        tgt = np.full((n, SEQ_LEN), -100, dtype=np.int64)
        y_tok = np.zeros(n, dtype=np.int64)
        for i, (x1, x2, x3) in enumerate(triples):
            g = tool_g(x1, x2)
            gb = (x1 * x1 - x2) % P
            y1 = (g * x3) % P
            ymin = (g + x3) % P
            yg = (x1 + x2 + x3) % P
            if mode == "G_full":
                inp[i] = [TOK_STAGE1, x1, x2, x3, TOK_SEP, g, y1]
                tgt[i, 4] = g; tgt[i, 5] = y1; y_tok[i] = y1
            elif mode == "G_ablated":
                inp[i] = [TOK_STAGE1, x1, x2, x3, TOK_SEP, gb, y1]
                tgt[i, 4] = gb; tgt[i, 5] = y1; y_tok[i] = y1
            elif mode == "G_generic":
                inp[i] = [TOK_GENERIC, x1, x2, x3, TOK_SEP, x1, yg]
                tgt[i, 4] = x1; tgt[i, 5] = yg; y_tok[i] = yg
            elif mode == "min_outcome":
                inp[i] = [TOK_NOVEL, x1, x2, x3, TOK_SEP, TOK_PAD, ymin]
                tgt[i, 5] = ymin; y_tok[i] = ymin
            elif mode == "min_with_g":
                inp[i] = [TOK_NOVEL, x1, x2, x3, TOK_SEP, g, ymin]
                tgt[i, 4] = g; tgt[i, 5] = ymin; y_tok[i] = ymin
            else:
                raise ValueError(mode)
        return torch.tensor(inp, device=device), torch.tensor(tgt, device=device), torch.tensor(y_tok, device=device)

    def enc_tool(pairs):
        n = len(pairs)
        inp = np.full((n, SEQ_LEN), TOK_PAD, dtype=np.int64)
        tgt = np.full((n, SEQ_LEN), -100, dtype=np.int64)
        y_tok = np.zeros(n, dtype=np.int64)
        for i, (a, b) in enumerate(pairs):
            g = tool_g(a, b)
            inp[i] = [TOK_TOOL, a, b, TOK_PAD, TOK_SEP, TOK_PAD, g]
            tgt[i, 5] = g; y_tok[i] = g
        return torch.tensor(inp, device=device), torch.tensor(tgt, device=device), torch.tensor(y_tok, device=device)

    return {
        "tool": enc_tool(all_pairs),
        "s1": {g: enc_triples(s1_t, g) for g in ("G_full", "G_ablated", "G_generic")},
        "s2_900": {m: enc_triples(s2_900, m) for m in ("min_outcome", "min_with_g")},
        "s2_2200": {m: enc_triples(s2_2200, m) for m in ("min_outcome", "min_with_g")},
        "eval": {m: enc_triples(eval_t, m) for m in ("min_outcome", "min_with_g")},
        "meta": {"s1_size": len(s1_t), "s2_small": len(s2_900), "s2_large": len(s2_2200), "eval_size": len(eval_t)},
    }


@torch.no_grad()
def eval_acc(model: nn.Module, inp: torch.Tensor, y_tok: torch.Tensor, auto_z: bool = False) -> float:
    model.eval()
    x = inp.clone()
    if auto_z:
        x[:, 5] = model(x)[:, 4, :].argmax(dim=-1)
    return float((model(x)[:, 5, :].argmax(dim=-1) == y_tok).float().mean().item())


def train_s1(group: str, seed: int, pools: Dict, device: torch.device, steps: int, batch_size: int) -> Tuple[TinyTransformer, Dict]:
    set_seed(seed)
    model = TinyTransformer().to(device)
    opt = torch.optim.AdamW(model.parameters(), lr=1.5e-3, weight_decay=0.05)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=steps, eta_min=1e-4)
    tl_in, tl_tg, _ = pools["tool"]
    s1_in, s1_tg, _ = pools["s1"][group]
    half = batch_size // 2
    t0 = time.time()
    sup = 0
    for _ in range(steps):
        it = torch.randint(0, tl_in.shape[0], (half,), device=device)
        is1 = torch.randint(0, s1_in.shape[0], (batch_size - half,), device=device)
        inp = torch.cat([tl_in[it], s1_in[is1]], dim=0)
        tgt = torch.cat([tl_tg[it], s1_tg[is1]], dim=0)
        logits = model(inp)[:, :-1, :]
        t_sl = tgt[:, :-1]
        sup += int((t_sl != -100).sum().item())
        loss = F.cross_entropy(logits.reshape(-1, VOCAB_SIZE), t_sl.reshape(-1), ignore_index=-100)
        opt.zero_grad(set_to_none=True); loss.backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
        opt.step(); sched.step()
    return model, {"elapsed_s": round(time.time() - t0, 2), "forward_tokens": steps * batch_size * SEQ_LEN, "supervised_tokens": sup}


def adapt_s2(base: TinyTransformer, pool_key: str, mode: str, pools: Dict, device: torch.device, seed: int, budgets: List[int]) -> Dict:
    set_seed(seed + 8500)
    model = copy.deepcopy(base).to(device)
    opt = torch.optim.AdamW(model.parameters(), lr=6e-4, weight_decay=0.01)
    a_in, a_tg, _ = pools[pool_key][mode]
    e_in, _, e_y = pools["eval"][mode]
    auto_z = mode == "min_with_g"
    b_set = set(budgets)
    curve = {}
    t50 = t90 = None
    for step in range(1, max(budgets) + 1):
        idx = torch.randint(0, a_in.shape[0], (128,), device=device)
        logits = model(a_in[idx])[:, :-1, :]
        loss = F.cross_entropy(logits.reshape(-1, VOCAB_SIZE), a_tg[idx, :-1].reshape(-1), ignore_index=-100)
        opt.zero_grad(set_to_none=True); loss.backward()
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
    ap.add_argument("--max-budget", type=int, default=1024)
    ap.add_argument("--out", type=str, default="")
    args = ap.parse_args()

    if torch.cuda.is_available():
        torch.set_float32_matmul_precision("high")
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"Device: {device} | PyTorch: {torch.__version__} | Wave 4C minimal operator (g+x3)%17", flush=True)

    pools = build_pools(device)
    groups = ["G_full", "G_ablated", "G_generic"]
    seeds = [42, 43, 44, 45, 46][: args.seeds]
    budgets = [b for b in (32, 64, 128, 256, 512, 1024) if b <= args.max_budget]
    b_end = str(budgets[-1])
    t0 = time.time()
    runs = []

    for grp in groups:
        for sd in seeds:
            model, info = train_s1(grp, sd, pools, device, args.steps, args.batch_size)
            tool_acc = round(eval_acc(model, pools["tool"][0], pools["tool"][2]), 4)
            s_out = adapt_s2(model, "s2_900", "min_outcome", pools, device, sd, budgets)
            s_g = adapt_s2(model, "s2_900", "min_with_g", pools, device, sd, budgets)
            l_out = adapt_s2(model, "s2_2200", "min_outcome", pools, device, sd, budgets)
            l_g = adapt_s2(model, "s2_2200", "min_with_g", pools, device, sd, budgets)
            runs.append({
                "group": grp, "seed": sd, "stage1": info, "tool_acc": tool_acc,
                "s2_900": {"min_outcome": s_out, "min_with_g": s_g},
                "s2_2200": {"min_outcome": l_out, "min_with_g": l_g},
            })
            print(
                f"[{grp:9s} s={sd}] tool={tool_acc:.3f} | "
                f"900:out@{b_end}={s_out['curve'][b_end]:.3f} g@{b_end}={s_g['curve'][b_end]:.3f} | "
                f"2200:out@{b_end}={l_out['curve'][b_end]:.3f} g@{b_end}={l_g['curve'][b_end]:.3f}",
                flush=True,
            )

    by_g = {g: [r for r in runs if r["group"] == g] for g in groups}
    summary = {}
    for g in groups:
        sub = by_g[g]
        summary[g] = {}
        for pk in ("s2_900", "s2_2200"):
            for mk in ("min_outcome", "min_with_g"):
                vals = [r[pk][mk]["curve"][b_end] for r in sub]
                summary[g][f"{pk}_{mk}@{b_end}"] = {
                    "mean": round(float(np.mean(vals)), 4),
                    "std": round(float(np.std(vals, ddof=1)) if len(vals) > 1 else 0.0, 4),
                    "raw": vals,
                }

    stats = {}
    if len(seeds) >= 3:
        for pk in ("s2_900", "s2_2200"):
            for mk in ("min_outcome", "min_with_g"):
                for ga, gb in (("G_full", "G_ablated"), ("G_full", "G_generic"), ("G_ablated", "G_generic")):
                    xs = [r[pk][mk]["curve"][b_end] for r in by_g[ga]]
                    ys = [r[pk][mk]["curve"][b_end] for r in by_g[gb]]
                    stats[f"{pk}_{mk}@{b_end}:{ga}_vs_{gb}"] = {
                        "mean_a": round(float(np.mean(xs)), 4),
                        "mean_b": round(float(np.mean(ys)), 4),
                        "diff": round(float(np.mean(xs) - np.mean(ys)), 4),
                        "exact_perm_p": round(exact_perm_p(xs, ys), 5),
                    }

    out = {
        "meta": {
            "device": str(device), "torch_version": torch.__version__,
            "steps": args.steps, "batch_size": args.batch_size, "seeds": seeds,
            "budgets": budgets, "rule": "(g(x1,x2)+x3) mod 17", "world": pools["meta"],
            "total_elapsed_s": round(time.time() - t0, 2),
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
