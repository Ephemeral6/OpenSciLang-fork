"""Deterministic Hard 4-in-1 Blind Audio Judge for Humpback Whale Song."""
import argparse
import importlib.util
import json
import math
import random
import wave
from collections import Counter
from pathlib import Path
import numpy as np
from scipy.signal import butter, filtfilt

ENV_DIR = Path(__file__).resolve().parent


def load_module(path: Path):
    spec = importlib.util.spec_from_file_location("candidate_heuristic", str(path))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def read_wav_mono(path: Path):
    with wave.open(str(path), "rb") as wf:
        sr = wf.getframerate()
        nch = wf.getnchannels()
        sw = wf.getsampwidth()
        raw = wf.readframes(wf.getnframes())
    if sw == 2:
        arr = np.frombuffer(raw, dtype=np.int16).astype(np.float32) / 32768.0
    elif sw == 3:
        b = np.frombuffer(raw, dtype=np.uint8).reshape(-1, 3)
        vals = (b[:, 0].astype(np.int32) | (b[:, 1].astype(np.int32) << 8) | (b[:, 2].astype(np.int32) << 16))
        vals = np.where(vals >= 0x800000, vals - 0x1000000, vals)
        arr = vals.astype(np.float32) / 8388608.0
    else:
        arr = np.frombuffer(raw, dtype=np.int32).astype(np.float32) / 2147483648.0
    if nch > 1:
        arr = arr.reshape(-1, nch).mean(axis=1)
    return arr, sr


def rle_collapse(seq):
    out = []
    for x in seq:
        if not out or out[-1] != x:
            out.append(int(x))
    return out


def cond_entropy_h2(seq):
    if len(seq) < 4:
        return 0.0
    bi = Counter(zip(seq[:-1], seq[1:]))
    uni = Counter(seq[:-1])
    tot = len(seq) - 1
    h = 0.0
    for (a, b), c in bi.items():
        h -= (c / tot) * math.log2(c / uni[a])
    return h


def valid_no_repeat_perm(seq, rng):
    # Greedy rejection shuffle producing a valid no-adjacent-repeat sequence
    n = len(seq)
    for _ in range(30):
        arr = list(seq)
        rng.shuffle(arr)
        ok = True
        for i in range(1, n):
            if arr[i] == arr[i - 1]:
                # swap with a non-matching later element
                swapped = False
                for j in range(i + 1, n):
                    if arr[j] != arr[i - 1] and (j + 1 == n or arr[j + 1] != arr[i]) and arr[j - 1] != arr[i]:
                        arr[i], arr[j] = arr[j], arr[i]
                        swapped = True
                        break
                if not swapped:
                    ok = False
                    break
        if ok:
            return arr
    return arr


def delta_h2_rle(seq, seed=42, n_perm=80):
    rle = rle_collapse(seq)
    if len(rle) < 15 or len(set(rle)) < 2:
        return 0.0, len(rle), len(set(rle))
    h_real = cond_entropy_h2(rle)
    rng = random.Random(seed)
    nulls = [cond_entropy_h2(valid_no_repeat_perm(rle, rng)) for _ in range(n_perm)]
    return float(np.mean(nulls) - h_real), len(rle), len(set(rle))


def make_synthetic_song(sr=8000, duration_s=60.0, seed=101):
    rng = np.random.default_rng(seed)
    n = int(sr * duration_s)
    y = rng.normal(0, 0.015, size=n).astype(np.float32)
    # 4 distinct tonal chirps arranged in strict deterministic phrase cycle 0-1-2-3-0-1-2-3...
    freqs = [(320, 480), (950, 620), (500, 500), (1400, 1850)]
    t_cur = 0.5
    idx = 0
    while t_cur + 0.6 < duration_s:
        u = idx % 4
        f0, f1 = freqs[u]
        dur = 0.45
        m = int(dur * sr)
        t = np.linspace(0, dur, m, endpoint=False)
        phase = 2 * np.pi * (f0 * t + 0.5 * (f1 - f0) / dur * t * t)
        env = np.hanning(m)
        sig = (0.35 * np.sin(phase) * env).astype(np.float32)
        s0 = int(t_cur * sr)
        y[s0:s0 + m] += sig
        t_cur += 0.85
        idx += 1
    return y, sr


def make_bandlimited_noise(sr=8000, duration_s=60.0, seed=202):
    rng = np.random.default_rng(seed)
    y = rng.normal(0, 0.1, size=int(sr * duration_s)).astype(np.float32)
    b, a = butter(4, [100 / (sr / 2), 3000 / (sr / 2)], btype="band")
    return filtfilt(b, a, y).astype(np.float32), sr


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidate", required=True)
    ap.add_argument("--split", choices=["dev", "blind_test"], default="dev")
    args = ap.parse_args()

    data = ENV_DIR / "data"
    train_clips = [read_wav_mono(data / "train" / "hi01_whale.wav"), read_wav_mono(data / "train" / "hi03_whale.wav")]

    mod = load_module(Path(args.candidate))
    enc = mod.WhaleEncoder()
    enc.fit(train_clips)

    mb_arr, mb_sr = read_wav_mono(data / "dev" / "mb02_02_whale_300s.wav")
    mid = len(mb_arr) // 2
    if args.split == "dev":
        whale_audio, whale_sr = mb_arr[:mid], mb_sr
        amb_audio, amb_sr = read_wav_mono(data / "dev" / "mb02_02_ambient.wav")
    else:
        whale_audio, whale_sr = mb_arr[mid:], mb_sr
        amb_audio, amb_sr = read_wav_mono(data / "blind" / "mb02_01_ambient.wav")

    syn_audio, syn_sr = make_synthetic_song(seed=101 if args.split == "dev" else 303)
    noise_audio, noise_sr = make_bandlimited_noise(seed=202 if args.split == "dev" else 404)

    w_seq = enc.encode_sequence(whale_audio, whale_sr)
    a_seq = enc.encode_sequence(amb_audio, amb_sr)
    s_seq = enc.encode_sequence(syn_audio, syn_sr)
    n_seq = enc.encode_sequence(noise_audio, noise_sr)

    w_dh2, w_rle, w_k = delta_h2_rle(w_seq, seed=11)
    a_dh2, a_rle, _ = delta_h2_rle(a_seq, seed=22)
    s_dh2, s_rle, s_k = delta_h2_rle(s_seq, seed=33)
    n_dh2, n_rle, _ = delta_h2_rle(n_seq, seed=44)

    max_id = max([max(seq) for seq in (w_seq, a_seq, s_seq, n_seq) if seq] + [0])
    k_ok = (max_id < 16) and (w_k >= 4) and (w_rle >= 40)
    pos_ok = (s_dh2 >= 0.40) and (s_rle >= 30)
    amb_ok = (a_rle < 15) or (a_dh2 <= 0.10)
    noise_ok = (n_rle < 15) or (n_dh2 <= 0.08)

    passed_gates = bool(k_ok and pos_ok and amb_ok and noise_ok)
    score = round(w_dh2, 5)

    out = {
        "score": score,
        "passed_gates": passed_gates,
        "diagnostics": {
            "split": args.split,
            "whale_delta_h2": round(w_dh2, 5),
            "whale_rle_units": w_rle,
            "whale_distinct_k": w_k,
            "pos_synth_delta_h2": round(s_dh2, 5),
            "pos_synth_rle_units": s_rle,
            "ambient_delta_h2": round(a_dh2, 5),
            "ambient_rle_units": a_rle,
            "noise_delta_h2": round(n_dh2, 5),
            "noise_rle_units": n_rle,
            "gates": {"k_ok": k_ok, "pos_ok": pos_ok, "amb_ok": amb_ok, "noise_ok": noise_ok},
        },
    }
    print(json.dumps(out, ensure_ascii=False))


if __name__ == "__main__":
    main()
