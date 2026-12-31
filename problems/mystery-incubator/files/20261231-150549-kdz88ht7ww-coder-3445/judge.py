"""Deterministic Hard Judge for Voynich Cross-Quire MDL Compression."""
import argparse
import importlib.util
import json
import math
import random
from pathlib import Path

ENV_DIR = Path(__file__).resolve().parent
ALPHABET = list("abcdefghijklmnopqrstuvwxyz") + ["<END>"]
ALPHA_SET = set(ALPHABET)


def load_module(path: Path):
    spec = importlib.util.spec_from_file_location("candidate_heuristic", str(path))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def eval_words(model, quires: dict, max_words_per_quire: int = 800):
    total_bits = 0.0
    total_chars = 0
    per_quire = {}
    for q, words in sorted(quires.items()):
        sub = words[:max_words_per_quire]
        q_bits = 0.0
        q_chars = 0
        prev = ""
        for w in sub:
            prefix = ""
            for ch in list(w) + ["<END>"]:
                probs = model.next_char_probs(prefix, prev)
                if not isinstance(probs, dict) or set(probs.keys()) != ALPHA_SET:
                    raise ValueError("next_char_probs must return dict with exact ALPHABET keys")
                s = sum(probs.values())
                if abs(s - 1.0) > 1e-3 or any(v <= 0 for v in probs.values()):
                    raise ValueError(f"Invalid probability distribution: sum={s}")
                q_bits += -math.log2(probs[ch])
                q_chars += 1
                prefix += ch
            prev = w
        per_quire[q] = round(q_bits / max(1, q_chars), 5)
        total_bits += q_bits
        total_chars += q_chars
    return total_bits / max(1, total_chars), per_quire


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidate", required=True)
    ap.add_argument("--split", choices=["dev", "blind_test"], default="dev")
    ap.add_argument("--replay-out", default=None)
    args = ap.parse_args()

    train_q = json.loads((ENV_DIR / "data" / "train" / "quires.json").read_text(encoding="utf-8"))
    eval_q = json.loads((ENV_DIR / "data" / f"{args.split}.json").read_text(encoding="utf-8"))

    mod = load_module(Path(args.candidate))
    model = mod.VoynichModel()
    model.fit(train_q)
    n_params = int(model.n_params())

    real_bpc, per_quire = eval_words(model, eval_q)

    # Deterministic within-word character-shuffled negative control
    rng = random.Random(20261231 if args.split == "dev" else 20270101)
    shuf_q = {}
    for q, words in sorted(eval_q.items()):
        sw = []
        for w in words[:800]:
            chars = list(w)
            rng.shuffle(chars)
            sw.append("".join(chars))
        shuf_q[q] = sw
    null_bpc, _ = eval_words(model, shuf_q)

    mdl_score = round(real_bpc + 1e-5 * n_params, 6)
    gap = round(null_bpc - real_bpc, 5)
    passed_gates = (gap >= 0.40) and (n_params >= 0)

    out = {
        "score": mdl_score,
        "passed_gates": passed_gates,
        "diagnostics": {
            "split": args.split,
            "real_bpc": round(real_bpc, 5),
            "null_shuffled_bpc": round(null_bpc, 5),
            "signal_gap_bits": gap,
            "n_params": n_params,
            "param_penalty": round(1e-5 * n_params, 5),
            "per_quire_bpc": per_quire,
        },
    }

    if args.replay_out and args.split == "dev":
        # Collect top high-surprisal words on dev for concrete replay
        worst_words = []
        for q, words in sorted(eval_q.items()):
            prev = ""
            for w in words[:300]:
                pref = ""
                bits = 0.0
                for ch in list(w) + ["<END>"]:
                    p = model.next_char_probs(pref, prev)[ch]
                    bits += -math.log2(p)
                    pref += ch
                worst_words.append((bits / (len(w) + 1), q, prev, w))
                prev = w
        worst_words.sort(reverse=True)
        lines = [
            f"# Voynich Pure-Code Failure Replay (dev MDL={mdl_score:.5f}, real_bpc={real_bpc:.5f}, null_bpc={null_bpc:.5f}, params={n_params})",
            "",
            "## Per-Quire BPC",
            f"- {per_quire}",
            "",
            "## Top 20 Highest-Surprisal Words on Dev (explicit rule gaps — NO neural nets allowed!)",
        ]
        for bpc, q, prev, w in worst_words[:20]:
            lines.append(f"- Quire `{q}` | prev=`{prev}` -> word=`{w}` | `{bpc:.3f}` bits/char")
        Path(args.replay_out).write_text("\n".join(lines), encoding="utf-8")

    print(json.dumps(out, ensure_ascii=False))


if __name__ == "__main__":
    main()
