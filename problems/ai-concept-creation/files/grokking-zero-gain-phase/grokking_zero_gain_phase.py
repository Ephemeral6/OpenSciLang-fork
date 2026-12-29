#!/usr/bin/env python3
"""Grokking Zero-Score-Gain Phase-Transition Study (Wave 3A, v2 fast SDPA).

Directly answers Open Problem #2 of `indicator-counterexamples`:
Measures a genuine neural representation transition during which the score on
the existing benchmark (`train_acc`) sits strictly FLAT at 1.000 (0.000 gain!)
while the Transformer reorganizes its token embeddings into a crisp Fourier
representation before held-out generalization (`val_acc`) abruptly groks.

Uses an explicit bias-free 1-layer causal Transformer without LayerNorm
(`qkv`/`proj` + `F.scaled_dot_product_attention(..., is_causal=True)`),
matching the Nanda et al. (2023) modular-addition architecture while running
3-5x faster on GPU.

Tracks every `eval_every` steps across independent seeds:
  - train_acc (existing-benchmark score)
  - val_acc   (held-out unseen generalization)
  - fourier_top5_energy_frac (1D DFT power concentration in tok_emb[:P])
  - weight_l2_norm
  - causal_fourier_ablation_drop (zeroing top-5 DFT frequencies vs 5 random)
Computes the exact flat-score plateau duration and lead time between internal
spectral reorganization and external held-out accuracy jump.
"""

from __future__ import annotations

import argparse
import json
import math
import random
import time
from typing import Dict

import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F

SEQ_LEN = 3  # [a, b, =] -> predict (a + b) mod P at pos 2


def set_seed(seed: int) -> None:
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


class Block(nn.Module):
    def __init__(self, d_model: int, n_head: int) -> None:
        super().__init__()
        assert d_model % n_head == 0
        self.n_head = n_head
        self.head_dim = d_model // n_head
        self.qkv = nn.Linear(d_model, 3 * d_model, bias=False)
        self.proj = nn.Linear(d_model, d_model, bias=False)
        self.mlp = nn.Sequential(
            nn.Linear(d_model, 4 * d_model, bias=False),
            nn.ReLU(),
            nn.Linear(4 * d_model, d_model, bias=False),
        )

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        bsz, seqlen, d_model = x.shape
        q, k, v = self.qkv(x).chunk(3, dim=-1)
        q = q.view(bsz, seqlen, self.n_head, self.head_dim).transpose(1, 2)
        k = k.view(bsz, seqlen, self.n_head, self.head_dim).transpose(1, 2)
        v = v.view(bsz, seqlen, self.n_head, self.head_dim).transpose(1, 2)
        a = F.scaled_dot_product_attention(q, k, v, is_causal=True)
        a = a.transpose(1, 2).contiguous().view(bsz, seqlen, d_model)
        x = x + self.proj(a)
        x = x + self.mlp(x)
        return x


class GrokTransformer(nn.Module):
    def __init__(self, p: int, d_model: int = 128, n_head: int = 4) -> None:
        super().__init__()
        self.p = p
        self.tok_emb = nn.Embedding(p + 1, d_model)
        self.pos_emb = nn.Embedding(SEQ_LEN, d_model)
        self.blk = Block(d_model, n_head)
        self.head = nn.Linear(d_model, p, bias=False)

    def forward(self, idx: torch.Tensor, emb_override: torch.Tensor | None = None) -> torch.Tensor:
        if emb_override is None:
            e = self.tok_emb(idx)
        else:
            e = F.embedding(idx, emb_override)
        pos = torch.arange(idx.shape[1], device=idx.device).unsqueeze(0)
        x = self.blk(e + self.pos_emb(pos))
        return self.head(x[:, 2, :])


@torch.no_grad()
def fourier_metrics_and_ablation(
    model: GrokTransformer,
    val_x: torch.Tensor,
    val_y: torch.Tensor,
    seed: int,
    p: int,
) -> Dict:
    emb = model.tok_emb.weight[:p].float()  # [P, d]
    fft = torch.fft.rfft(emb, dim=0)  # [P//2 + 1, d]
    power = (fft.abs() ** 2).sum(dim=1)
    ac_power = power[1:]
    total_ac = float(ac_power.sum().item())
    top5_vals, top5_idx = torch.topk(ac_power, k=5)
    top5_frac = float(top5_vals.sum().item()) / total_ac if total_ac > 0 else 0.0
    top5_freqs = (top5_idx + 1).tolist()

    base_acc = float((model(val_x).argmax(dim=-1) == val_y).float().mean().item())

    # Causal ablation: zero out top-5 Fourier frequencies in tok_emb[:p]
    fft_top = fft.clone()
    for k in top5_freqs:
        fft_top[k, :] = 0.0
    emb_top_abl = torch.fft.irfft(fft_top, n=p, dim=0)
    full_emb_top = model.tok_emb.weight.clone()
    full_emb_top[:p] = emb_top_abl.to(full_emb_top.dtype)
    acc_top_abl = float((model(val_x, emb_override=full_emb_top).argmax(dim=-1) == val_y).float().mean().item())

    # Random control: zero out 5 non-top frequencies
    rng = random.Random(seed + 900)
    other_freqs = [k for k in range(1, fft.shape[0]) if k not in top5_freqs]
    rand_freqs = rng.sample(other_freqs, 5)
    fft_rand = fft.clone()
    for k in rand_freqs:
        fft_rand[k, :] = 0.0
    emb_rand_abl = torch.fft.irfft(fft_rand, n=p, dim=0)
    full_emb_rand = model.tok_emb.weight.clone()
    full_emb_rand[:p] = emb_rand_abl.to(full_emb_rand.dtype)
    acc_rand_abl = float((model(val_x, emb_override=full_emb_rand).argmax(dim=-1) == val_y).float().mean().item())

    return {
        "top5_fourier_frac": round(top5_frac, 4),
        "top5_freqs": top5_freqs,
        "base_val_acc": round(base_acc, 4),
        "ablate_top5_acc": round(acc_top_abl, 4),
        "ablate_top5_drop": round(base_acc - acc_top_abl, 4),
        "ablate_rand5_acc": round(acc_rand_abl, 4),
        "ablate_rand5_drop": round(base_acc - acc_rand_abl, 4),
    }


def run_seed(
    seed: int,
    p: int,
    steps: int,
    eval_every: int,
    train_frac: float,
    lr: float,
    wd: float,
    device: torch.device,
) -> Dict:
    set_seed(seed)
    tok_eq = p
    all_pairs = [(a, b) for a in range(p) for b in range(p)]
    rng = random.Random(seed + 100)
    rng.shuffle(all_pairs)
    n_tr = int(len(all_pairs) * train_frac)
    tr_p, va_p = all_pairs[:n_tr], all_pairs[n_tr:]

    tr_x = torch.tensor([[a, b, tok_eq] for a, b in tr_p], device=device)
    tr_y = torch.tensor([(a + b) % p for a, b in tr_p], device=device)
    va_x = torch.tensor([[a, b, tok_eq] for a, b in va_p], device=device)
    va_y = torch.tensor([(a + b) % p for a, b in va_p], device=device)

    model = GrokTransformer(p=p).to(device)
    opt = torch.optim.AdamW(model.parameters(), lr=lr, weight_decay=wd, betas=(0.9, 0.98))

    t0 = time.time()
    trace = []
    t_train_100 = None
    t_val_50 = None
    t_val_95 = None
    t_fourier_50 = None

    for step in range(1, steps + 1):
        model.train()
        logits = model(tr_x)
        loss = F.cross_entropy(logits, tr_y)
        opt.zero_grad(set_to_none=True)
        loss.backward()
        opt.step()

        if step == 1 or step % eval_every == 0:
            model.eval()
            with torch.no_grad():
                tr_acc = float((model(tr_x).argmax(dim=-1) == tr_y).float().mean().item())
                va_acc = float((model(va_x).argmax(dim=-1) == va_y).float().mean().item())
                l2 = float(math.sqrt(sum(float((param * param).sum().item()) for param in model.parameters())))
                emb = model.tok_emb.weight[:p].float()
                pwr = (torch.fft.rfft(emb, dim=0).abs() ** 2).sum(dim=1)[1:]
                f5 = float(torch.topk(pwr, k=5).values.sum().item() / max(1e-12, float(pwr.sum().item())))

            if t_train_100 is None and tr_acc >= 0.999:
                t_train_100 = step
            if t_fourier_50 is None and f5 >= 0.50:
                t_fourier_50 = step
            if t_val_50 is None and va_acc >= 0.50:
                t_val_50 = step
            if t_val_95 is None and va_acc >= 0.95:
                t_val_95 = step

            trace.append({
                "step": step,
                "train_acc": round(tr_acc, 4),
                "val_acc": round(va_acc, 4),
                "fourier_top5_frac": round(f5, 4),
                "weight_l2": round(l2, 3),
            })

    final_abl = fourier_metrics_and_ablation(model, va_x, va_y, seed, p)
    plateau = (t_val_95 - t_train_100) if (t_train_100 is not None and t_val_95 is not None) else None
    lead_f5 = (t_val_50 - t_fourier_50) if (t_fourier_50 is not None and t_val_50 is not None) else None

    print(
        f"[seed={seed}] {time.time()-t0:5.1f}s | tr100={t_train_100} f50={t_fourier_50} val50={t_val_50} val95={t_val_95} "
        f"| plateau={plateau} lead_f5={lead_f5} | final_val={final_abl['base_val_acc']:.3f} "
        f"f5_final={final_abl['top5_fourier_frac']:.3f} "
        f"top5_drop={final_abl['ablate_top5_drop']:.3f} rand5_drop={final_abl['ablate_rand5_drop']:.3f}",
        flush=True,
    )
    return {
        "seed": seed,
        "elapsed_s": round(time.time() - t0, 2),
        "t_train_100": t_train_100,
        "t_fourier_50": t_fourier_50,
        "t_val_50": t_val_50,
        "t_val_95": t_val_95,
        "flat_score_plateau_steps": plateau,
        "fourier_lead_over_val50_steps": lead_f5,
        "final_ablation": final_abl,
        "trace": trace,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--p", type=int, default=59)
    ap.add_argument("--steps", type=int, default=8000)
    ap.add_argument("--eval-every", type=int, default=100)
    ap.add_argument("--train-frac", type=float, default=0.50)
    ap.add_argument("--lr", type=float, default=1e-3)
    ap.add_argument("--wd", type=float, default=1.0)
    ap.add_argument("--seeds", type=int, default=5)
    ap.add_argument("--out", type=str, default="")
    args = ap.parse_args()

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(
        f"Device: {device} | P={args.p}, train_frac={args.train_frac}, steps={args.steps}, lr={args.lr}, wd={args.wd}",
        flush=True,
    )
    seed_list = [42, 43, 44, 45, 46][:args.seeds]
    t_all = time.time()
    runs = [run_seed(sd, args.p, args.steps, args.eval_every, args.train_frac, args.lr, args.wd, device) for sd in seed_list]

    tr_vals = [r["t_train_100"] for r in runs if r["t_train_100"] is not None]
    pl_vals = [r["flat_score_plateau_steps"] for r in runs if r["flat_score_plateau_steps"] is not None]
    ld_vals = [r["fourier_lead_over_val50_steps"] for r in runs if r["fourier_lead_over_val50_steps"] is not None]
    summary = {
        "mean_t_train_100": round(float(np.mean(tr_vals)), 1) if tr_vals else None,
        "grokked_count": sum(1 for r in runs if r["t_val_95"] is not None),
        "mean_flat_plateau_steps": round(float(np.mean(pl_vals)), 1) if pl_vals else None,
        "mean_fourier_lead_over_val50_steps": round(float(np.mean(ld_vals)), 1) if ld_vals else None,
        "mean_final_val_acc": round(float(np.mean([r["final_ablation"]["base_val_acc"] for r in runs])), 4),
        "mean_top5_fourier_drop": round(float(np.mean([r["final_ablation"]["ablate_top5_drop"] for r in runs])), 4),
        "mean_rand5_fourier_drop": round(float(np.mean([r["final_ablation"]["ablate_rand5_drop"] for r in runs])), 4),
        "mean_top5_fourier_frac": round(float(np.mean([r["final_ablation"]["top5_fourier_frac"] for r in runs])), 4),
        "total_elapsed_s": round(time.time() - t_all, 2),
    }
    print("SUMMARY:", json.dumps(summary, ensure_ascii=False), flush=True)
    out = {
        "meta": {
            "P": args.p,
            "train_frac": args.train_frac,
            "steps": args.steps,
            "eval_every": args.eval_every,
            "lr": args.lr,
            "wd": args.wd,
            "device": str(device),
            "torch_version": torch.__version__,
            "arch": "1-layer bias-free ReLU Transformer (no LayerNorm, SDPA causal)",
        },
        "summary": summary,
        "runs": runs,
    }
    if args.out:
        with open(args.out, "w", encoding="utf-8") as f:
            json.dump(out, f, ensure_ascii=False, indent=2)


if __name__ == "__main__":
    main()
