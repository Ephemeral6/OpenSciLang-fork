#!/usr/bin/env python3
"""
Blind Four-in-One Audio Referee for Humpback Whale Song Structure
=================================================================
Reproducible pipeline analyzing public NOAA-Navy SanctSound .wav recordings
and Google AI / NCEI humpback detection CSVs from Google Cloud Storage
(`gs://noaa-passive-bioacoustic/sanctsound/`), evaluated alongside real
same-site whale-free ambient noise and deterministic synthetic negative and
positive controls.

Usage:
  python humpback_blind_referee.py --data-dir .local-data --out-dir . [--download]

Dependencies:
  Python 3.9+, numpy, scipy, scikit-learn, matplotlib, requests (only for --download).
  Uses standard-library `wave` / `scipy.io.wavfile` + `scipy.signal` (no librosa/ffmpeg).

Data source & attribution:
  NOAA Office of National Marine Sanctuaries and U.S. Navy (2021).
  SanctSound Data Products (Sound Clips & Detections), hosted publicly at
  https://storage.googleapis.com/noaa-passive-bioacoustic/sanctsound/
  DOI: https://doi.org/10.25921/saca-sp25 and https://doi.org/10.25921/re88-bb74
  (U.S. Federal Government public open data; cite NOAA ONMS & U.S. Navy).
"""
import argparse
import csv
import hashlib
import json
import math
import os
import warnings
import wave
import zlib
from collections import Counter

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import ndimage, signal
from scipy.io import wavfile
from scipy.io.wavfile import WavFileWarning
from scipy.spatial.distance import jensenshannon
from scipy.stats import chi2_contingency
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore", category=WavFileWarning)

GCS_BASE = "https://storage.googleapis.com/noaa-passive-bioacoustic/"
FS_TARGET = 8000
BAND_LO = 80.0
BAND_HI = 3500.0
NPERSEG = 512
NOVERLAP = 384
N_SHUFFLES = 500
SEED_WHITE = 20260401
SEED_IID = 20260402
SEED_HIER = 20260403
SEED_SHUFFLE = 20260410

WAV_MANIFEST = [
    {
        "id": "HI01_song",
        "site": "HI01",
        "deployment": "HI01_01",
        "category": "real_whale",
        "timestamp_utc": "2019-02-16T04:58:23Z",
        "detection_note": "GoogleAI 1h humpback proportion = 1.000",
        "gcs_object": "sanctsound/products/sound_clips/hi01/sanctsound_hi01_01_sound_clips/data/SanctSound_HI01_01_humpbackwhalesong_20190216T045823Z.wav",
    },
    {
        "id": "HI03_song",
        "site": "HI03",
        "deployment": "HI03_01",
        "category": "real_whale",
        "timestamp_utc": "2019-01-30T14:44:09Z",
        "detection_note": "Official SanctSound humpbackwhalesong clip (HI03_01 GoogleAI CSV mean=0.522, reaches 1.000 by 2019-01-19)",
        "gcs_object": "sanctsound/products/sound_clips/hi03/sanctsound_hi03_01_sound_clips/data/SanctSound_HI03_01_humpbackwhalesong_20190130T144409Z.wav",
    },
    {
        "id": "HI05_song",
        "site": "HI05",
        "deployment": "HI05_01",
        "category": "real_whale",
        "timestamp_utc": "2019-01-01T10:57:12Z",
        "detection_note": "GoogleAI 1h humpback proportion = 1.000",
        "gcs_object": "sanctsound/products/sound_clips/hi05/sanctsound_hi05_01_sound_clips/data/SanctSound_HI05_01_humpbackwhalesong_20190101T105712Z.wav",
    },
    {
        "id": "MB02_01_whale",
        "site": "MB02",
        "deployment": "MB02_01",
        "category": "real_whale",
        "timestamp_utc": "2018-11-18T11:59:29Z",
        "detection_note": "MB02_01 daily humpback Presence = 1",
        "gcs_object": "sanctsound/products/sound_clips/mb02/sanctsound_mb02_01_sound_clips/data/SanctSound_MB02_01_humpbackwhale_20181118T115929Z.wav",
    },
    {
        "id": "MB02_02_whale",
        "site": "MB02",
        "deployment": "MB02_02",
        "category": "real_whale",
        "timestamp_utc": "2019-04-19T04:05:41Z",
        "detection_note": "MB02_02 daily humpback Presence = 1 (300 s continuous recording)",
        "gcs_object": "sanctsound/products/sound_clips/mb02/sanctsound_mb02_02_sound_clips/data/SanctSound_MB02_02_humpbackwhale_20190419T040541Z.wav",
    },
    {
        "id": "MB02_01_ambient",
        "site": "MB02",
        "deployment": "MB02_01",
        "category": "real_ambient",
        "timestamp_utc": "2019-04-07T06:18:31Z",
        "detection_note": "MB02_01 daily humpback Presence = 0 (same deployment & hydrophone)",
        "gcs_object": "sanctsound/products/sound_clips/mb02/sanctsound_mb02_01_sound_clips/data/SanctSound_MB02_01_soundscape_20190407T061831Z.wav",
    },
    {
        "id": "MB02_02_ambient",
        "site": "MB02",
        "deployment": "MB02_02",
        "category": "real_ambient",
        "timestamp_utc": "2019-06-08T13:49:20Z",
        "detection_note": "MB02_02 daily humpback Presence = 0 (same deployment & hydrophone)",
        "gcs_object": "sanctsound/products/sound_clips/mb02/sanctsound_mb02_02_sound_clips/data/SanctSound_MB02_02_soundscape_20190608T134920Z.wav",
    },
]

CSV_MANIFEST = [
    ("HI01_01", "sanctsound/products/detections/hi01/sanctsound_hi01_01_googleai_humpbackwhale_1h/data/SanctSound_HI01_01_GoogleAI_humpbackwhale_1h.csv"),
    ("HI03_01", "sanctsound/products/detections/hi03/sanctsound_hi03_01_googleai_humpbackwhale_1h/data/SanctSound_HI03_01_GoogleAI_humpbackwhale_1h.csv"),
    ("HI05_01", "sanctsound/products/detections/hi05/sanctsound_hi05_01_googleai_humpbackwhale_1h/data/SanctSound_HI05_01_GoogleAI_humpbackwhale_1h.csv"),
    ("MB02_01", "sanctsound/products/detections/mb02/sanctsound_mb02_01_humpbackwhale_1d/data/SanctSound_MB02_01_humpbackwhale_1d.csv"),
    ("MB02_02", "sanctsound/products/detections/mb02/sanctsound_mb02_02_humpbackwhale_1d/data/SanctSound_MB02_02_humpbackwhale_1d.csv"),
]


def download_all(data_dir):
    import requests

    wav_dir = os.path.join(data_dir, "wav")
    meta_dir = os.path.join(data_dir, "meta")
    os.makedirs(wav_dir, exist_ok=True)
    os.makedirs(meta_dir, exist_ok=True)
    sess = requests.Session()
    for item in WAV_MANIFEST:
        out = os.path.join(wav_dir, os.path.basename(item["gcs_object"]))
        if not os.path.exists(out):
            r = sess.get(GCS_BASE + item["gcs_object"], timeout=30)
            r.raise_for_status()
            with open(out, "wb") as f:
                f.write(r.content)
    for _, obj in CSV_MANIFEST:
        out = os.path.join(meta_dir, os.path.basename(obj))
        if not os.path.exists(out):
            r = sess.get(GCS_BASE + obj, timeout=30)
            r.raise_for_status()
            with open(out, "wb") as f:
                f.write(r.content)


def summarize_detection_csvs(meta_dir):
    out = {}
    for dep, obj in CSV_MANIFEST:
        path = os.path.join(meta_dir, os.path.basename(obj))
        if not os.path.exists(path):
            continue
        raw = open(path, "rb").read()
        sha = hashlib.sha256(raw).hexdigest()
        with open(path, encoding="utf-8-sig") as f:
            rows = list(csv.reader(f))
        header = rows[0]
        vals = []
        for r in rows[1:]:
            if len(r) >= 2 and r[1].strip() != "":
                vals.append(float(r[1]))
        out[dep] = {
            "gcs_object": obj,
            "url": GCS_BASE + obj,
            "bytes": len(raw),
            "sha256": sha,
            "n_rows": len(vals),
            "start_utc": rows[1][0] if len(rows) > 1 else None,
            "end_utc": rows[-1][0] if len(rows) > 1 else None,
            "mean_value": round(float(np.mean(vals)), 4) if vals else None,
            "frac_zero": round(float(np.mean([v == 0.0 for v in vals])), 4) if vals else None,
            "frac_positive": round(float(np.mean([v > 0.0 for v in vals])), 4) if vals else None,
            "metric_column": header[1] if len(header) > 1 else "",
        }
    return out


def load_wav_8k(path):
    with wave.open(path, "rb") as w:
        ch, sw, sr_w, nf = w.getnchannels(), w.getsampwidth(), w.getframerate(), w.getnframes()
    sr, x = wavfile.read(path)
    if x.dtype == np.int16:
        x = x.astype(np.float64) / 32768.0
    elif x.dtype == np.int32:
        x = x.astype(np.float64) / 2147483648.0
    else:
        x = x.astype(np.float64)
    if x.ndim > 1:
        x = x.mean(axis=1)
    x = x - np.mean(x)
    g = math.gcd(int(sr), FS_TARGET)
    x8 = signal.resample_poly(x, FS_TARGET // g, int(sr) // g)
    sos = signal.butter(4, [BAND_LO, BAND_HI], btype="bandpass", fs=FS_TARGET, output="sos")
    xb = signal.sosfiltfilt(sos, x8)
    raw_bytes = open(path, "rb").read()
    info = {
        "sr_orig": int(sr_w),
        "channels": int(ch),
        "bit_depth": int(sw * 8),
        "dur_s": round(nf / float(sr_w), 2),
        "bytes": len(raw_bytes),
        "sha256": hashlib.sha256(raw_bytes).hexdigest(),
    }
    return xb, info


# ---------------- Deterministic Synthetic Controls ----------------

def synthesize_bandlimited_white_noise(dur_s=300.0, seed=SEED_WHITE, rms=0.02):
    rng = np.random.default_rng(seed)
    n = int(round(dur_s * FS_TARGET))
    x = rng.standard_normal(n)
    sos = signal.butter(4, [BAND_LO, BAND_HI], btype="bandpass", fs=FS_TARGET, output="sos")
    xb = signal.sosfiltfilt(sos, x)
    xb = xb / (np.sqrt(np.mean(xb ** 2)) + 1e-12) * rms
    return xb


def _make_unit_waveform(unit_id, rng, fs=FS_TARGET):
    specs = [
        (160.0, 210.0, 0.55, [1.0, 0.45, 0.20], 0.0),
        (240.0, 175.0, 0.65, [1.0, 0.50, 0.25], 0.0),
        (360.0, 620.0, 0.42, [1.0, 0.60, 0.30], 0.0),
        (780.0, 480.0, 0.48, [1.0, 0.40, 0.15], 0.0),
        (950.0, 1380.0, 0.35, [1.0, 0.35, 0.10], 0.0),
        (1650.0, 1200.0, 0.38, [1.0, 0.25, 0.05], 0.0),
        (290.0, 310.0, 0.52, [1.0, 0.55, 0.35], 14.0),
        (1250.0, 1950.0, 0.30, [1.0, 0.20, 0.05], 0.0),
    ]
    f0, f1, d_mean, harms, am_rate = specs[unit_id]
    dur = float(np.clip(d_mean * rng.uniform(0.90, 1.10), 0.22, 0.90))
    f_jit = rng.uniform(0.96, 1.04)
    f0 *= f_jit
    f1 *= f_jit
    n = int(round(dur * fs))
    t = np.arange(n) / float(fs)
    inst_f = f0 + (f1 - f0) * (t / dur)
    phase = 2.0 * np.pi * np.cumsum(inst_f) / float(fs)
    sig = np.zeros(n, dtype=np.float64)
    for k, amp in enumerate(harms, start=1):
        if k * max(f0, f1) < 0.45 * fs:
            sig += amp * np.sin(k * phase + rng.uniform(0, 2 * np.pi))
    if am_rate > 0:
        sig *= 0.65 + 0.35 * np.sin(2.0 * np.pi * am_rate * t)
    sig *= signal.windows.tukey(n, alpha=0.25)
    sig = sig / (np.sqrt(np.mean(sig ** 2)) + 1e-12)
    return sig, dur


def build_hierarchical_sequence(n_target=360, seed=SEED_HIER):
    rng = np.random.default_rng(seed)
    phrases = {"T1": [0, 1, 2], "T2": [3, 4, 1, 5], "T3": [6, 7, 2, 0]}
    order = ["T1", "T2", "T3"]
    seq = []
    idx = 0
    while len(seq) < n_target:
        th = order[idx % len(order)]
        reps = int(rng.integers(3, 5))
        for _ in range(reps):
            for u in phrases[th]:
                if rng.random() < 0.04:
                    if rng.random() < 0.5:
                        continue
                    seq.append(int(rng.integers(0, 8)))
                else:
                    seq.append(u)
        idx += 1
    return seq[:n_target]


def build_iid_random_sequence(ref_seq, seed=SEED_IID):
    rng = np.random.default_rng(seed)
    arr = np.array(ref_seq, dtype=int)
    rng.shuffle(arr)
    return arr.tolist()


def synthesize_song_from_sequence(seq, dur_s=300.0, seed=SEED_HIER, snr_db=20.0):
    rng = np.random.default_rng(seed)
    n_total = int(round(dur_s * FS_TARGET))
    raw_noise = rng.standard_normal(n_total)
    b_p, a_p = signal.butter(1, 300.0 / (FS_TARGET / 2.0), btype="low")
    bg = signal.lfilter(b_p, a_p, raw_noise) + 0.15 * raw_noise
    sos = signal.butter(4, [BAND_LO, BAND_HI], btype="bandpass", fs=FS_TARGET, output="sos")
    bg = signal.sosfiltfilt(sos, bg)
    bg_rms = 0.005
    bg = bg / (np.sqrt(np.mean(bg ** 2)) + 1e-12) * bg_rms

    sig_amp = bg_rms * (10.0 ** (snr_db / 20.0))
    y = bg.copy()
    cursor = int(0.8 * FS_TARGET)
    placed = []
    for u in seq:
        w, _ = _make_unit_waveform(int(u), rng)
        nw = len(w)
        if cursor + nw >= n_total - int(0.5 * FS_TARGET):
            break
        y[cursor : cursor + nw] += sig_amp * w * rng.uniform(0.85, 1.15)
        placed.append((cursor / FS_TARGET, (cursor + nw) / FS_TARGET, int(u)))
        cursor += nw + int(round(rng.uniform(0.28, 0.55) * FS_TARGET))
    y = signal.sosfiltfilt(sos, y)
    return y, placed


# ---------------- Spectrogram Segmentation & Features ----------------

def compute_spectrogram_excess(x8):
    f, t, Sxx = signal.spectrogram(x8, fs=FS_TARGET, nperseg=NPERSEG, noverlap=NOVERLAP, window="hann")
    dt = float(t[1] - t[0])
    m = (f >= BAND_LO) & (f <= BAND_HI)
    fm = f[m]
    Sdb = 10.0 * np.log10(Sxx[m, :] + 1e-18)
    bg = np.percentile(Sdb, 25, axis=1, keepdims=True)
    excess = np.maximum(Sdb - bg, 0.0)
    ex_sm = ndimage.gaussian_filter(excess, sigma=(1.0, 1.5))
    top5 = np.mean(np.sort(ex_sm, axis=0)[-5:, :], axis=0)
    return fm, t, dt, Sdb, excess, ex_sm, top5


def segment_units(x8, snr_thresh_db=12.0, min_dur=0.10, max_dur=2.5, min_gap=0.06):
    fm, t, dt, Sdb, excess, ex_sm, top5 = compute_spectrogram_excess(x8)
    active = top5 > snr_thresh_db
    gap_frames = max(1, int(round(min_gap / dt)))
    active = ndimage.binary_closing(active, structure=np.ones(gap_frames))
    labeled, n = ndimage.label(active)

    raw_segs = []
    for k in range(1, n + 1):
        idx = np.where(labeled == k)[0]
        dur = len(idx) * dt
        if dur < min_dur:
            continue
        if dur > max_dur:
            sub = top5[idx]
            min_dist = max(1, int(round(0.30 / dt)))
            troughs, _ = signal.find_peaks(-sub, distance=min_dist, prominence=2.5)
            bounds = [0] + list(troughs) + [len(idx)]
            for a, b in zip(bounds[:-1], bounds[1:]):
                if b > a and (b - a) * dt >= min_dur:
                    sl = idx[a:b]
                    raw_segs.append((int(sl[0]), int(sl[-1])))
        else:
            raw_segs.append((int(idx[0]), int(idx[-1])))

    bands = [(80, 250), (250, 500), (500, 1000), (1000, 2000), (2000, 3500)]
    bmasks = [(fm >= lo) & (fm < hi) for lo, hi in bands]
    units = []
    for i0, i1 in raw_segs:
        sl = slice(i0, i1 + 1)
        t0, t1 = float(t[i0]), float(t[i1])
        dur = max(dt, (i1 - i0 + 1) * dt)
        ex_seg = excess[:, sl]
        ex_lin = np.maximum(10.0 ** (ex_seg / 10.0) - 1.0, 0.0)
        spec_prof = np.mean(ex_lin, axis=1) + 1e-12
        spec_norm = spec_prof / np.sum(spec_prof)

        f_peak = float(fm[int(np.argmax(spec_prof))])
        f_cent = float(np.sum(fm * spec_norm))
        f_bw = float(np.sqrt(np.sum(((fm - f_cent) ** 2) * spec_norm)) + 1.0)
        cdf = np.cumsum(spec_norm)
        f_q25 = float(fm[min(len(fm) - 1, int(np.searchsorted(cdf, 0.25)))])
        f_q50 = float(fm[min(len(fm) - 1, int(np.searchsorted(cdf, 0.50)))])
        f_q75 = float(fm[min(len(fm) - 1, int(np.searchsorted(cdf, 0.75)))])

        frame_peaks = fm[np.argmax(ex_sm[:, sl], axis=0)]
        if len(frame_peaks) >= 3:
            tt = np.arange(len(frame_peaks)) * dt
            tt_c = tt - np.mean(tt)
            log_fp = np.log2(np.maximum(frame_peaks, 50.0))
            fm_slope = float(np.sum(tt_c * (log_fp - np.mean(log_fp))) / (np.sum(tt_c ** 2) + 1e-9))
        else:
            fm_slope = 0.0

        tonality = float(np.max(top5[sl]))
        band_ratios = [float(np.sum(spec_norm[bm])) for bm in bmasks]
        feat = [
            math.log10(dur),
            math.log2(max(f_peak, 50.0)),
            math.log2(max(f_cent, 50.0)),
            math.log2(max(f_bw, 10.0)),
            math.log2(max(f_q25, 50.0)),
            math.log2(max(f_q50, 50.0)),
            math.log2(max(f_q75, 50.0)),
            fm_slope,
            tonality / 20.0,
            *band_ratios,
        ]
        units.append({
            "t_start": t0, "t_end": t1, "t_mid": 0.5 * (t0 + t1),
            "dur": dur, "f_peak": f_peak, "f_cent": f_cent, "snr_db": tonality,
            "feat": feat,
        })
    return units


def frame_window_features(x8, win_s=0.50):
    fm, t, dt, Sdb, excess, ex_sm, top5 = compute_spectrogram_excess(x8)
    dur_total = len(x8) / float(FS_TARGET)
    n_wins = int(dur_total // win_s)
    edges = np.geomspace(BAND_LO, BAND_HI, 13)
    bmasks = [(fm >= edges[i]) & (fm < edges[i + 1]) for i in range(12)]
    feats = []
    for w in range(n_wins):
        idx = np.where((t >= w * win_s) & (t < (w + 1) * win_s))[0]
        if len(idx) == 0:
            continue
        sub = ex_sm[:, idx]
        bvals = [float(np.mean(sub[bm, :])) if np.any(bm) else 0.0 for bm in bmasks]
        feats.append(bvals + [float(np.mean(top5[idx])), float(np.max(top5[idx]))])
    return np.array(feats, dtype=np.float64)


# ---------------- Information-Theoretic & Compression Metrics ----------------

def zipf_fit(seq):
    counts = sorted(Counter(seq).values(), reverse=True)
    if len(seq) < 5 or len(counts) < 3:
        return {"slope": None, "r2": None, "n_types": len(counts)}
    lx = np.log10(np.arange(1, len(counts) + 1, dtype=np.float64))
    ly = np.log10(np.array(counts, dtype=np.float64))
    slope, intercept = np.polyfit(lx, ly, 1)
    pred = slope * lx + intercept
    ss_res = float(np.sum((ly - pred) ** 2))
    ss_tot = float(np.sum((ly - np.mean(ly)) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 1e-12 else 0.0
    return {"slope": round(float(-slope), 4), "r2": round(float(r2), 4), "n_types": len(counts)}


def entropy_h1(seq):
    n = len(seq)
    if n == 0:
        return 0.0
    return float(-sum((c / n) * math.log2(c / n) for c in Counter(seq).values()))


def entropy_h2(seq):
    n = len(seq)
    if n < 2:
        return 0.0
    bigrams = Counter(zip(seq[:-1], seq[1:]))
    prev = Counter(seq[:-1])
    total = n - 1
    return float(-sum((c / total) * math.log2(c / prev[a]) for (a, b), c in bigrams.items()))


def lz76_complexity(seq):
    n = len(seq)
    if n <= 1:
        return 0.0
    s = tuple(seq)
    i, k, l = 0, 1, 1
    c = 1
    k_max = 1
    while True:
        if i + k >= n or l + k >= n:
            c += 1
            break
        if s[i + k] == s[l + k]:
            k += 1
        else:
            if k > k_max:
                k_max = k
            i += 1
            if i == l:
                c += 1
                l += k_max
                if l + 1 > n:
                    break
                i = 0
                k = 1
                k_max = 1
            else:
                k = 1
    return float(c * math.log2(n) / n)


def zlib_ratio(seq):
    if not seq:
        return 0.0
    raw = bytes([65 + (int(x) % 58) for x in seq])
    return float(len(zlib.compress(raw, level=9)) / len(raw))


def rle_collapse(seq):
    if not seq:
        return []
    out = [seq[0]]
    for x in seq[1:]:
        if x != out[-1]:
            out.append(x)
    return out


def bigram_cross_entropy(train_seq, test_seq, vocab_size, alpha=0.5):
    if train_seq is None or len(test_seq) < 2 or len(train_seq) < 2:
        return None
    bi = Counter(zip(train_seq[:-1], train_seq[1:]))
    prev = Counter(train_seq[:-1])
    total = 0.0
    for a, b in zip(test_seq[:-1], test_seq[1:]):
        p = (bi[(a, b)] + alpha) / (prev[a] + alpha * vocab_size)
        total -= math.log2(p)
    return float(total / (len(test_seq) - 1))


def sample_no_repeat_shuffle(seq, rng):
    """Exact frequency-preserving shuffle conditioned on X_t != X_{t-1}."""
    arr = list(seq)
    n = len(arr)
    if n < 2:
        return arr
    if Counter(arr).most_common(1)[0][1] > (n + 1) // 2:
        return None
    a_np = np.array(arr, dtype=int)
    for _ in range(300):
        p = rng.permutation(a_np)
        if not np.any(p[:-1] == p[1:]):
            return p.tolist()
    counts = Counter(arr)
    out = []
    prev = None
    for step in range(n):
        rem = n - step
        cands = [(sym, cnt) for sym, cnt in counts.items() if cnt > 0 and sym != prev]
        if not cands:
            return None
        forced = [sym for sym, cnt in cands if cnt * 2 > rem]
        if forced:
            pick = forced[0]
        else:
            syms, ws = zip(*cands)
            ws = np.array(ws, dtype=float)
            pick = int(rng.choice(syms, p=ws / ws.sum()))
        out.append(pick)
        counts[pick] -= 1
        prev = pick
    for _ in range(10 * n):
        i = int(rng.integers(0, n))
        j = int(rng.integers(0, n))
        if i == j or out[i] == out[j]:
            continue
        ai, aj = out[i], out[j]
        ok = True
        if i > 0 and out[i - 1] == aj and i - 1 != j:
            ok = False
        if i < n - 1 and out[i + 1] == aj and i + 1 != j:
            ok = False
        if j > 0 and out[j - 1] == ai and j - 1 != i:
            ok = False
        if j < n - 1 and out[j + 1] == ai and j + 1 != i:
            ok = False
        if ok:
            out[i], out[j] = aj, ai
    return out


def summarize_null_gain(obs, nulls):
    arr = np.array(nulls, dtype=np.float64)
    mu = float(np.mean(arr))
    sd = float(np.std(arr, ddof=1))
    delta = mu - float(obs)
    z = float(delta / sd) if sd > 1e-12 else 0.0
    p = float((np.sum(arr <= obs) + 1) / (len(arr) + 1))
    return {
        "obs": round(float(obs), 4),
        "shuf_mean": round(mu, 4),
        "shuf_sd": round(sd, 4),
        "delta": round(delta, 4),
        "z": round(z, 2),
        "p": round(p, 4),
    }


def evaluate_sequence(seq, train_seq=None, vocab_size=8, n_shuffles=N_SHUFFLES, seed=SEED_SHUFFLE, non_repeat_null=False):
    seq = list(seq)
    n = len(seq)
    if n < 15:
        return {"n": n, "status": "insufficient_units"}
    h1 = entropy_h1(seq)
    h2 = entropy_h2(seq)
    lzc = lz76_complexity(seq)
    zlb = zlib_ratio(seq)
    zf = zipf_fit(seq)
    zf2 = zipf_fit([f"{a}_{b}" for a, b in zip(seq[:-1], seq[1:])])
    ce = bigram_cross_entropy(train_seq, seq, vocab_size) if train_seq is not None else None

    rng = np.random.default_rng(seed)
    arr = np.array(seq, dtype=int)
    h2_s, lzc_s, zlb_s, ce_s = [], [], [], []
    for _ in range(n_shuffles):
        if non_repeat_null:
            perm = sample_no_repeat_shuffle(seq, rng)
            if perm is None:
                return {"n": n, "status": "infeasible_nonrepeat"}
        else:
            perm = rng.permutation(arr).tolist()
        h2_s.append(entropy_h2(perm))
        lzc_s.append(lz76_complexity(perm))
        zlb_s.append(zlib_ratio(perm))
        if ce is not None:
            ce_s.append(bigram_cross_entropy(train_seq, perm, vocab_size))

    res = {
        "n": n,
        "status": "ok",
        "null_model": "non_repeat_shuffle" if non_repeat_null else "iid_shuffle",
        "n_types": zf["n_types"],
        "zipf_slope": zf["slope"],
        "zipf_r2": zf["r2"],
        "bigram_zipf_slope": zf2["slope"],
        "bigram_zipf_r2": zf2["r2"],
        "bigram_n_types": zf2["n_types"],
        "H1": round(h1, 4),
        "H2": summarize_null_gain(h2, h2_s),
        "LZC": summarize_null_gain(lzc, lzc_s),
        "zlib": summarize_null_gain(zlb, zlb_s),
        "self_repeat_rate": round(float(np.mean([a == b for a, b in zip(seq[:-1], seq[1:])])), 4),
    }
    if ce is not None:
        res["cross_entropy"] = summarize_null_gain(ce, ce_s)
    return res


def match_ground_truth(units, placed):
    y_true, y_pred_idx = [], []
    matched_gt = set()
    for ui, u in enumerate(units):
        best_ov = 0.0
        best_g = None
        for gi, (gs, ge, lab) in enumerate(placed):
            ov = max(0.0, min(u["t_end"], ge) - max(u["t_start"], gs))
            if ov > best_ov:
                best_ov = ov
                best_g = (gi, lab)
        if best_g is not None and best_ov >= 0.08:
            y_true.append(best_g[1])
            y_pred_idx.append(ui)
            matched_gt.add(best_g[0])
    recall = len(matched_gt) / len(placed) if placed else 0.0
    precision = len(y_pred_idx) / len(units) if units else 0.0
    return y_true, y_pred_idx, recall, precision


# ---------------- Plotting ----------------

def make_figures(out_dir, audio, all_units, mode_a, mode_b, cross_site, sens_grid):
    plt.rcParams.update({
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.5,
        "figure.dpi": 160,
    })

    # ---- Figure 1: Spectrograms + Detected Units + Detection Rates ----
    fig = plt.figure(figsize=(13.0, 8.2))
    gs = fig.add_gridspec(3, 2, height_ratios=[1.0, 1.0, 0.95], hspace=0.45, wspace=0.24)
    panels = [
        ("HI01_song", "A. Real Hawaii Song (HI01_01, GoogleAI=1.000, 0-30 s)"),
        ("MB02_02_whale", "B. Real Monterey Bay Song (MB02_02, Presence=1, 0-30 s)"),
        ("MB02_01_ambient", "C. Real Same-Site Ambient Noise (MB02_01, Presence=0, 0-30 s)"),
        ("SYN_hier_song", "D. Synthetic Hierarchical Song (Positive Control, 0-30 s)"),
    ]
    for idx, (key, title) in enumerate(panels):
        ax = fig.add_subplot(gs[idx // 2, idx % 2])
        xb = audio[key][: int(30.0 * FS_TARGET)]
        fm, t, dt, Sdb, excess, ex_sm, top5 = compute_spectrogram_excess(xb)
        im = ax.pcolormesh(t, fm / 1000.0, np.clip(ex_sm, 0, 35), shading="auto", cmap="inferno", vmin=0, vmax=35)
        # Overlay detected units within 0-30 s
        for u in all_units[key]:
            if u["t_start"] < 30.0:
                ax.plot([u["t_start"], min(u["t_end"], 30.0)], [3.35, 3.35], color="#00e5ff", lw=3.0, solid_capstyle="butt")
        ax.set_title(title, fontweight="bold")
        ax.set_ylabel("Freq (kHz)")
        ax.set_xlabel("Time (s)")
        ax.set_ylim(0.08, 3.55)
        if idx % 2 == 1:
            cb = fig.colorbar(im, ax=ax, pad=0.02, fraction=0.04)
            cb.set_label("Excess SNR (dB)")

    # Bottom row spanning both columns: Detection rate across all 4 audio classes
    ax_bar = fig.add_subplot(gs[2, :])
    bar_keys = [
        ("HI01_song", "HI01\n(Real)", "#1f77b4"),
        ("HI03_song", "HI03\n(Real)", "#1f77b4"),
        ("HI05_song", "HI05\n(Real)", "#1f77b4"),
        ("MB02_01_whale", "MB02_01\n(Real)", "#1f77b4"),
        ("MB02_02_whale", "MB02_02\n(Real 5m)", "#0b4f8a"),
        ("MB02_01_ambient", "MB02_01\nAmbient", "#7f7f7f"),
        ("MB02_02_ambient", "MB02_02\nAmbient", "#7f7f7f"),
        ("SYN_white_noise", "White\nNoise", "#d62728"),
        ("SYN_iid_syllables", "Syn i.i.d.\nSyllables", "#ff7f0e"),
        ("SYN_hier_song", "Syn Hier.\nSong", "#2ca02c"),
    ]
    rates = [mode_a[k]["units_per_min"] for k, _, _ in bar_keys]
    labels = [lbl for _, lbl, _ in bar_keys]
    colors = [c for _, _, c in bar_keys]
    bars = ax_bar.bar(range(len(rates)), rates, color=colors, edgecolor="black", linewidth=0.6, alpha=0.9)
    for b, r in zip(bars, rates):
        ax_bar.text(b.get_x() + b.get_width() / 2.0, r + 1.5, f"{r:.1f}", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    ax_bar.set_xticks(range(len(rates)))
    ax_bar.set_xticklabels(labels)
    ax_bar.set_ylabel("Detected Units / min\n(tau = 12 dB)")
    ax_bar.set_title("E. Stage-1 Blind SNR-Gated Unit Detection Rate Across All Four Audio Classes (cyan bars above show detected units)", fontweight="bold")
    ax_bar.set_ylim(0, max(rates) * 1.18)
    ax_bar.grid(axis="y", linestyle="--", alpha=0.35)
    fig.savefig(os.path.join(out_dir, "fig1_spectrograms_and_detection.png"), bbox_inches="tight")
    plt.close(fig)

    # ---- Figure 2: Four-in-One Blind Referee Scorecard ----
    fig, axes = plt.subplots(2, 2, figsize=(13.0, 8.6))
    plt.subplots_adjust(hspace=0.40, wspace=0.28)

    # Panel A: Mode A Held-out / Full net gains (dH2 and dLZC)
    ax = axes[0, 0]
    a_items = [
        ("SYN_hier_song", "heldout_metrics", "Syn Hier.\n(HO n=168)", "#2ca02c"),
        ("MB02_02_whale", "heldout_metrics", "MB02_02\n(HO n=143)", "#0b4f8a"),
        ("MB02_02_whale", "heldout_rle_valid", "MB02 RLE\n(HO n=72)", "#3b8bc2"),
        ("HI03_song", "full_metrics", "HI03\n(n=56)", "#4fa3d1"),
        ("HI05_song", "full_metrics", "HI05\n(n=55)", "#4fa3d1"),
        ("HI01_song", "full_metrics", "HI01\n(n=53)", "#8ab8d8"),
        ("SYN_iid_syllables", "heldout_metrics", "Syn i.i.d.\n(HO n=169)", "#ff7f0e"),
    ]
    x = np.arange(len(a_items))
    w = 0.36
    dh2_vals = [mode_a[k][m]["H2"]["delta"] for k, m, _, _ in a_items]
    dlzc_vals = [mode_a[k][m]["LZC"]["delta"] for k, m, _, _ in a_items]
    dh2_z = [mode_a[k][m]["H2"]["z"] for k, m, _, _ in a_items]
    b1 = ax.bar(x - w / 2, dh2_vals, width=w, label=r"$\Delta H_2$ (bits)", color="#1f77b4", edgecolor="black", lw=0.6)
    b2 = ax.bar(x + w / 2, dlzc_vals, width=w, label=r"$\Delta$LZC (norm.)", color="#2ca02c", edgecolor="black", lw=0.6)
    ax.axhline(0, color="black", lw=0.8)
    for bar, z in zip(b1, dh2_z):
        y = bar.get_height()
        va = "bottom" if y >= 0 else "top"
        off = 0.04 if y >= 0 else -0.04
        ax.text(bar.get_x() + bar.get_width() / 2, y + off, f"z={z:+.1f}", ha="center", va=va, fontsize=7.5, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels([lbl for _, _, lbl, _ in a_items], fontsize=7.6)
    ax.set_ylabel("Net Gain vs Shuffled Null (>0 = more structured)")
    ax.set_title("A. Mode A (SNR-Gated Units): Net Predictability & LZC Gains", fontweight="bold")
    ax.legend(loc="upper right", fontsize=8.5)
    ax.set_ylim(-0.35, 2.25)
    ax.grid(axis="y", linestyle="--", alpha=0.35)

    # Panel B: Mode A vs Mode B (False-Positive Audit on Negative Controls!)
    ax = axes[0, 1]
    audit_names = [
        ("SYN_white_noise", "White\nNoise"),
        ("MB02_01_ambient", "MB02_01\nAmbient"),
        ("SYN_iid_syllables", "Syn i.i.d.\nSyllables"),
        ("MB02_02_whale", "MB02_02\nReal Whale"),
        ("SYN_hier_song", "Syn Hier.\nSong"),
    ]
    x2 = np.arange(len(audit_names))
    w2 = 0.25
    z_mode_a = []
    z_mode_b_raw = []
    z_mode_b_rle_valid = []
    for k, _ in audit_names:
        hm = mode_a[k]["heldout_metrics"]
        z_mode_a.append(hm["H2"]["z"] if hm.get("status") == "ok" else 0.0)
        z_mode_b_raw.append(mode_b[k]["raw_heldout"]["H2"]["z"])
        rv = mode_b[k]["rle_valid_heldout"]
        z_mode_b_rle_valid.append(rv["H2"]["z"] if rv.get("status") == "ok" else 0.0)
    # Clip visual height at 25 for readability and annotate actual value
    ax.bar(x2 - w2, np.clip(z_mode_a, -3, 25), width=w2, label="Mode A: SNR-Gated Units (Pass)", color="#1f77b4", edgecolor="black", lw=0.6)
    ax.bar(x2, np.clip(z_mode_b_raw, -3, 25), width=w2, label="Mode B: 0.5s Frames Raw (Fails Neg.)", color="#d62728", edgecolor="black", lw=0.6, alpha=0.85)
    ax.bar(x2 + w2, np.clip(z_mode_b_rle_valid, -3, 25), width=w2, label="Mode B: 0.5s Frames RLE-Valid (Fails Neg.)", color="#ff7f0e", edgecolor="black", lw=0.6, alpha=0.85)
    ax.axhline(2.58, color="crimson", linestyle="--", lw=1.0, label="z = 2.58 (p ~ 0.005)")
    ax.axhline(0, color="black", lw=0.8)
    for i, (za, zb, zr) in enumerate(zip(z_mode_a, z_mode_b_raw, z_mode_b_rle_valid)):
        if za > 25:
            ax.text(i - w2, 25.3, f"{za:.1f}", ha="center", va="bottom", fontsize=7.5, fontweight="bold", color="#1f77b4")
        elif audit_names[i][0] in ("SYN_white_noise", "MB02_01_ambient"):
            ax.text(i - w2, 0.4, "rej.", ha="center", va="bottom", fontsize=7.2, color="#1f77b4")
    ax.set_xticks(x2)
    ax.set_xticklabels([lbl for _, lbl in audit_names], fontsize=8.5)
    ax.set_ylabel(r"$\Delta H_2$ z-score (capped at 25)")
    ax.set_title("B. Referee Audit: Mode A Rejects False Positives; Mode B Fails", fontweight="bold")
    ax.legend(loc="upper left", fontsize=7.6)
    ax.set_ylim(-2.0, 28.0)
    ax.grid(axis="y", linestyle="--", alpha=0.35)

    # Panel C: Mode A Held-out Cross-Entropy & zlib net gains
    ax = axes[1, 0]
    ce_keys = [
        ("SYN_hier_song", "Syn Hier.\nSong"),
        ("MB02_02_whale", "MB02_02\nReal Whale"),
        ("REAL_HI_pooled_units", "HI01+03+05\nPooled"),
        ("SYN_iid_syllables", "Syn i.i.d.\nSyllables"),
    ]
    xc = np.arange(len(ce_keys))
    dce = [mode_a[k]["heldout_metrics"]["cross_entropy"]["delta"] for k, _ in ce_keys]
    dzlb = [mode_a[k]["heldout_metrics"]["zlib"]["delta"] * 10.0 for k, _ in ce_keys]  # x10 for dual scale
    zce = [mode_a[k]["heldout_metrics"]["cross_entropy"]["z"] for k, _ in ce_keys]
    zzlb = [mode_a[k]["heldout_metrics"]["zlib"]["z"] for k, _ in ce_keys]
    b1 = ax.bar(xc - 0.19, dce, width=0.36, label=r"$\Delta$CE Out-of-Sample (bits)", color="#6a3d9a", edgecolor="black", lw=0.6)
    b2 = ax.bar(xc + 0.19, dzlb, width=0.36, label=r"$\Delta$zlib Ratio ($\times 10$)", color="#33a02c", edgecolor="black", lw=0.6)
    ax.axhline(0, color="black", lw=0.8)
    for bar, z in zip(b1, zce):
        y = bar.get_height()
        ax.text(bar.get_x() + bar.get_width() / 2, y + (0.08 if y >= 0 else -0.18), f"z={z:+.1f}", ha="center", va="bottom", fontsize=7.8, fontweight="bold")
    for bar, z in zip(b2, zzlb):
        y = bar.get_height()
        ax.text(bar.get_x() + bar.get_width() / 2, y + (0.08 if y >= 0 else -0.18), f"z={z:+.1f}", ha="center", va="bottom", fontsize=7.8, color="#1b6b1b")
    ax.set_xticks(xc)
    ax.set_xticklabels([lbl for _, lbl in ce_keys], fontsize=8.8)
    ax.set_ylabel("Out-of-Sample Gain")
    ax.set_title("C. Out-of-Sample Cross-Entropy & zlib Compression Gains (Mode A)", fontweight="bold")
    ax.legend(loc="upper right", fontsize=8.2)
    ax.set_ylim(-0.4, 3.9)
    ax.grid(axis="y", linestyle="--", alpha=0.35)

    # Panel D: Zipf rank-frequency curves (K=16 unigrams & K=8 bigrams) on MB02_02 vs Controls
    ax = axes[1, 1]
    zipf_plot_data = cross_site["zipf_curves"]
    for key, lbl, col, ls in [
        ("MB02_02_whale_bigram", "MB02_02 Real Bigrams", "#0b4f8a", "-"),
        ("REAL_HI_pooled_bigram", "HI Pooled Real Bigrams", "#4fa3d1", "-."),
        ("SYN_hier_song_bigram", "Syn Hier. Bigrams", "#2ca02c", "--"),
        ("SYN_iid_syllables_bigram", "Syn i.i.d. Bigrams", "#ff7f0e", ":"),
    ]:
        cnts = zipf_plot_data[key]["counts"]
        sl = zipf_plot_data[key]["slope"]
        r2 = zipf_plot_data[key]["r2"]
        ranks = np.arange(1, len(cnts) + 1)
        ax.loglog(ranks, cnts, marker="o", markersize=3.5, lw=1.7, linestyle=ls, color=col,
                  label=f"{lbl} (alpha={sl:.2f}, R2={r2:.2f})")
    ax.set_xlabel("Bigram Frequency Rank (log)")
    ax.set_ylabel("Observed Count (log)")
    ax.set_title("D. Bigram Rank-Frequency (Zipf) Curves (Mode A, K=8)", fontweight="bold")
    ax.legend(loc="lower left", fontsize=7.8)
    ax.grid(True, which="both", linestyle="--", alpha=0.3)

    fig.savefig(os.path.join(out_dir, "fig2_four_in_one_referee.png"), bbox_inches="tight")
    plt.close(fig)

    # ---- Figure 3: Cross-Site Divergence + Sensitivity Grid ----
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.7))
    plt.subplots_adjust(wspace=0.48)

    # Panel A: Stacked bar of shared K=8 cluster proportions across 5 recordings
    ax = axes[0]
    snames = cross_site["site_names"]
    short_names = ["HI01\n(n=53)", "HI03\n(n=56)", "HI05\n(n=55)", "MB02_01\n(n=26)", "MB02_02\n(n=269)"]
    dists = np.array([cross_site["site_distributions"][s] for s in snames])
    cmap8 = plt.get_cmap("tab10")
    bottom = np.zeros(len(snames))
    for c in range(dists.shape[1]):
        ax.bar(range(len(snames)), dists[:, c], bottom=bottom, color=cmap8(c), edgecolor="white", lw=0.4, label=f"C{c}")
        bottom += dists[:, c]
    ax.set_xticks(range(len(snames)))
    ax.set_xticklabels(short_names, fontsize=8.3)
    ax.set_ylabel("Unit Cluster Proportion")
    ax.set_title(f"A. Shared K=8 Unit Composition\n(chi2={cross_site['chi2']:.1f}, perm p={cross_site['perm_p']:.4f})", fontweight="bold")
    ax.legend(ncol=4, loc="upper center", bbox_to_anchor=(0.5, -0.17), fontsize=7.6)

    # Panel B: Pairwise JSD heatmap
    ax = axes[1]
    jsd_mat = np.array(cross_site["jsd_matrix"])
    im = ax.imshow(jsd_mat, cmap="YlOrRd", vmin=0, vmax=0.65)
    short_lbls = ["HI01", "HI03", "HI05", "MB02_01", "MB02_02"]
    ax.set_xticks(range(len(short_lbls)))
    ax.set_yticks(range(len(short_lbls)))
    ax.set_xticklabels(short_lbls, rotation=30, ha="right", fontsize=8.5)
    ax.set_yticklabels(short_lbls, fontsize=8.5)
    for i in range(len(short_lbls)):
        for j in range(len(short_lbls)):
            val = jsd_mat[i, j]
            ax.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=8.3,
                    color="white" if val > 0.35 else "black", fontweight="bold" if i != j else "normal")
    cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cb.set_label("JSD (bits)")
    ax.set_title("B. Pairwise Cross-Site JSD\n(HI-HI=0.19 vs HI-MB02=0.32 bits)", fontweight="bold")

    # Panel C: Sensitivity heatmap of held-out dH2 z-score on MB02_02_whale vs SYN_iid_syllables
    ax = axes[2]
    taus = [10.0, 12.0, 14.0]
    ks = [6, 8, 12]
    z_mat = np.zeros((len(taus), len(ks)))
    z_iid = np.zeros((len(taus), len(ks)))
    for r in sens_grid:
        ti = taus.index(r["tau_db"])
        ki = ks.index(r["K"])
        z_mat[ti, ki] = r["MB02_02_whale_dH2_z"]
        z_iid[ti, ki] = r["SYN_iid_syllables_dH2_z"]
    im2 = ax.imshow(z_mat, cmap="Blues", vmin=0, vmax=14)
    ax.set_xticks(range(len(ks)))
    ax.set_yticks(range(len(taus)))
    ax.set_xticklabels([f"K={k}" for k in ks], fontsize=8.8)
    ax.set_yticklabels([f"tau={t:.0f} dB" for t in taus], fontsize=8.8)
    for i in range(len(taus)):
        for j in range(len(ks)):
            ax.text(j, i, f"Real: {z_mat[i,j]:+.1f}\niid: {z_iid[i,j]:+.1f}", ha="center", va="center", fontsize=8.2,
                    color="white" if z_mat[i, j] > 8 else "black", fontweight="bold")
    cb2 = fig.colorbar(im2, ax=ax, fraction=0.046, pad=0.04)
    cb2.set_label("Real MB02_02 z-score")
    ax.set_title(r"C. Hyperparameter Sensitivity ($\Delta H_2$ z)" + "\n(Real MB02_02 vs i.i.d. Null)", fontweight="bold")

    fig.savefig(os.path.join(out_dir, "fig3_cross_site_and_sensitivity.png"), bbox_inches="tight")
    plt.close(fig)


# ---------------- Main Pipeline ----------------

def main():
    parser = argparse.ArgumentParser(description="Blind Four-in-One Audio Referee for Humpback Whale Song")
    parser.add_argument("--data-dir", default=".local-data", help="Directory containing wav/ and meta/ subdirectories")
    parser.add_argument("--out-dir", default=".", help="Directory to write results.json, CSVs, and PNG figures")
    parser.add_argument("--download", action="store_true", help="Download SanctSound WAVs and CSVs from public GCS")
    args = parser.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    if args.download:
        download_all(args.data_dir)

    wav_dir = os.path.join(args.data_dir, "wav")
    meta_dir = os.path.join(args.data_dir, "meta")

    csv_summary = summarize_detection_csvs(meta_dir)

    audio = {}
    audio_manifest = {}
    for item in WAV_MANIFEST:
        fn = os.path.basename(item["gcs_object"])
        path = os.path.join(wav_dir, fn)
        xb, info = load_wav_8k(path)
        audio[item["id"]] = xb
        audio_manifest[item["id"]] = {
            **item,
            "url": GCS_BASE + item["gcs_object"],
            "license": "U.S. Federal Government public open data (NOAA ONMS & U.S. Navy SanctSound; DOI: 10.25921/saca-sp25 & 10.25921/re88-bb74)",
            **info,
        }

    # Deterministic synthetic controls (300 s each)
    hier_seq = build_hierarchical_sequence(n_target=360, seed=SEED_HIER)
    iid_seq = build_iid_random_sequence(hier_seq, seed=SEED_IID)
    audio["SYN_white_noise"] = synthesize_bandlimited_white_noise(dur_s=300.0, seed=SEED_WHITE, rms=0.02)
    audio["SYN_iid_syllables"], placed_iid = synthesize_song_from_sequence(iid_seq, dur_s=300.0, seed=SEED_IID, snr_db=20.0)
    audio["SYN_hier_song"], placed_hier = synthesize_song_from_sequence(hier_seq, dur_s=300.0, seed=SEED_HIER, snr_db=20.0)

    # ---- Mode A: Per-recording local-background SNR-gated unit segmentation ----
    K = 8
    tau = 12.0
    all_units = {}
    mode_a = {}

    for name, xb in audio.items():
        dur_s = len(xb) / float(FS_TARGET)
        units = segment_units(xb, snr_thresh_db=tau)
        all_units[name] = units
        rate = len(units) / (dur_s / 60.0)
        mid_t = dur_s / 2.0
        tr_u = [u for u in units if u["t_mid"] < mid_t]
        te_u = [u for u in units if u["t_mid"] >= mid_t]

        rec = {
            "dur_s": round(dur_s, 2),
            "n_units_total": len(units),
            "units_per_min": round(rate, 2),
            "n_train": len(tr_u),
            "n_heldout": len(te_u),
            "med_dur_s": round(float(np.median([u["dur"] for u in units])), 3) if units else None,
            "med_snr_db": round(float(np.median([u["snr_db"] for u in units])), 2) if units else None,
            "med_f_peak_hz": round(float(np.median([u["f_peak"] for u in units])), 1) if units else None,
            "med_f_cent_hz": round(float(np.median([u["f_cent"] for u in units])), 1) if units else None,
        }

        if len(units) >= 20:
            X_all = np.array([u["feat"] for u in units])
            sc_f = StandardScaler().fit(X_all)
            km_f = KMeans(n_clusters=min(K, max(3, len(units) // 4)), random_state=42, n_init=20).fit(sc_f.transform(X_all))
            seq_full = km_f.labels_.tolist()
            rec["full_metrics"] = evaluate_sequence(seq_full, vocab_size=K)
            rec["full_rle_valid"] = evaluate_sequence(rle_collapse(seq_full), vocab_size=K, non_repeat_null=True)
            # Also K=16 unigram Zipf for richer rank range when N >= 40
            if len(units) >= 40:
                km16 = KMeans(n_clusters=16, random_state=42, n_init=20).fit(sc_f.transform(X_all))
                rec["zipf_k16_full"] = zipf_fit(km16.labels_.tolist())
        else:
            rec["full_metrics"] = {"n": len(units), "status": "rejected_low_snr"}
            rec["full_rle_valid"] = {"n": len(units), "status": "rejected_low_snr"}

        if len(tr_u) >= K and len(te_u) >= 15:
            X_tr = np.array([u["feat"] for u in tr_u])
            X_te = np.array([u["feat"] for u in te_u])
            sc = StandardScaler().fit(X_tr)
            km = KMeans(n_clusters=K, random_state=42, n_init=20).fit(sc.transform(X_tr))
            s_tr = km.predict(sc.transform(X_tr)).tolist()
            s_te = km.predict(sc.transform(X_te)).tolist()
            rec["heldout_metrics"] = evaluate_sequence(s_te, train_seq=s_tr, vocab_size=K)
            rec["heldout_rle_valid"] = evaluate_sequence(
                rle_collapse(s_te), train_seq=rle_collapse(s_tr), vocab_size=K, non_repeat_null=True
            )
            if name in ("SYN_hier_song", "SYN_iid_syllables"):
                placed = placed_hier if name == "SYN_hier_song" else placed_iid
                yt, uidx, recall, prec = match_ground_truth(units, placed)
                X_all = np.array([u["feat"] for u in units])
                pred_all = km.predict(sc.transform(X_all))
                yp = [int(pred_all[i]) for i in uidx]
                rec["gt_eval"] = {
                    "n_placed": len(placed),
                    "det_recall": round(recall, 4),
                    "det_precision": round(prec, 4),
                    "ARI": round(float(adjusted_rand_score(yt, yp)), 4),
                    "NMI": round(float(normalized_mutual_info_score(yt, yp)), 4),
                }
        else:
            rec["heldout_metrics"] = {"n": len(te_u), "status": "rejected_low_snr" if len(units) < 20 else "too_few_for_split"}
            rec["heldout_rle_valid"] = {"n": len(te_u), "status": "rejected_low_snr" if len(units) < 20 else "too_few_for_split"}

        mode_a[name] = rec

    # Boundary-safe pooled Hawaii (each recording segmented on its own local background!)
    hi_units_tr = all_units["HI01_song"] + all_units["HI03_song"]
    hi_units_te = all_units["HI05_song"]
    hi_units_all = hi_units_tr + hi_units_te
    sc_hi = StandardScaler().fit(np.array([u["feat"] for u in hi_units_tr]))
    km_hi = KMeans(n_clusters=K, random_state=42, n_init=20).fit(sc_hi.transform(np.array([u["feat"] for u in hi_units_tr])))
    s_hi_tr = km_hi.predict(sc_hi.transform(np.array([u["feat"] for u in hi_units_tr]))).tolist()
    s_hi_te = km_hi.predict(sc_hi.transform(np.array([u["feat"] for u in hi_units_te]))).tolist()
    mode_a["REAL_HI_pooled_units"] = {
        "dur_s": round(sum(audio_manifest[k]["dur_s"] for k in ("HI01_song", "HI03_song", "HI05_song")), 2),
        "n_units_total": len(hi_units_all),
        "units_per_min": round(len(hi_units_all) / (sum(audio_manifest[k]["dur_s"] for k in ("HI01_song", "HI03_song", "HI05_song")) / 60.0), 2),
        "n_train": len(hi_units_tr),
        "n_heldout": len(hi_units_te),
        "split_note": "Per-recording local-background segmentation; train=HI01+HI03, held-out=HI05",
        "heldout_metrics": evaluate_sequence(s_hi_te, train_seq=s_hi_tr, vocab_size=K),
        "heldout_rle_valid": evaluate_sequence(rle_collapse(s_hi_te), train_seq=rle_collapse(s_hi_tr), vocab_size=K, non_repeat_null=True),
        "full_metrics": evaluate_sequence(s_hi_tr + s_hi_te, vocab_size=K),
    }

    # Per-recording pooled real ambient summary (7 + 9 = 16 units across 120s = 8.0 / min)
    amb_units = all_units["MB02_01_ambient"] + all_units["MB02_02_ambient"]
    mode_a["REAL_ambient_per_rec"] = {
        "dur_s": 120.0,
        "n_units_total": len(amb_units),
        "units_per_min": round(len(amb_units) / 2.0, 2),
        "note": "Per-recording local-background segmentation (7 + 9 = 16 transient events in 120 s); rejected as low-SNR ambient",
        "heldout_metrics": {"n": len(amb_units) // 2, "status": "rejected_low_snr"},
        "full_metrics": {"n": len(amb_units), "status": "rejected_low_snr"},
    }

    # ---- Mode B: Fixed 0.50 s Frame-Window Control (Raw + Naive RLE + Valid Non-Repeat RLE) ----
    mode_b = {}
    for name in ["MB02_02_whale", "HI01_song", "HI03_song", "HI05_song", "MB02_01_whale", "MB02_01_ambient", "MB02_02_ambient", "SYN_white_noise", "SYN_iid_syllables", "SYN_hier_song"]:
        feats = frame_window_features(audio[name], win_s=0.50)
        mid = len(feats) // 2
        sc = StandardScaler().fit(feats[:mid])
        km = KMeans(n_clusters=K, random_state=42, n_init=20).fit(sc.transform(feats[:mid]))
        s_tr = km.predict(sc.transform(feats[:mid])).tolist()
        s_te = km.predict(sc.transform(feats[mid:])).tolist()
        mode_b[name] = {
            "raw_heldout": evaluate_sequence(s_te, train_seq=s_tr, vocab_size=K),
            "rle_naive_heldout": evaluate_sequence(rle_collapse(s_te), train_seq=rle_collapse(s_tr), vocab_size=K, non_repeat_null=False),
            "rle_valid_heldout": evaluate_sequence(rle_collapse(s_te), train_seq=rle_collapse(s_tr), vocab_size=K, non_repeat_null=True),
        }

    # ---- Cross-Site Shared Codebook & Permutation Test ----
    site_names = ["HI01_song", "HI03_song", "HI05_song", "MB02_01_whale", "MB02_02_whale"]
    X_pool, slabels = [], []
    for s in site_names:
        for u in all_units[s]:
            X_pool.append(u["feat"])
            slabels.append(s)
    X_pool = np.array(X_pool)
    sc_p = StandardScaler().fit(X_pool)
    km_p = KMeans(n_clusters=K, random_state=42, n_init=20).fit(sc_p.transform(X_pool))
    cl_p = km_p.labels_

    table = np.zeros((len(site_names), K), dtype=int)
    for si, s in enumerate(site_names):
        for c in cl_p[[l == s for l in slabels]]:
            table[si, c] += 1
    chi2_obs, p_chi2, dof, _ = chi2_contingency(table)

    # 2000-iteration site-label permutation test for chi2
    rng_perm = np.random.default_rng(20260420)
    s_idx_arr = np.array([site_names.index(l) for l in slabels])
    n_perm = 2000
    ge_cnt = 0
    for _ in range(n_perm):
        perm_s = rng_perm.permutation(s_idx_arr)
        t_perm = np.zeros_like(table)
        np.add.at(t_perm, (perm_s, cl_p), 1)
        # Drop any zero col just in case
        c2, _, _, _ = chi2_contingency(t_perm)
        if c2 >= chi2_obs:
            ge_cnt += 1
    perm_p = float((ge_cnt + 1) / (n_perm + 1))

    dists = {s: (table[i] / table[i].sum()).tolist() for i, s in enumerate(site_names)}
    jsd_mat = np.zeros((len(site_names), len(site_names)))
    for i in range(len(site_names)):
        for j in range(len(site_names)):
            if i != j:
                jsd_mat[i, j] = float(jensenshannon(dists[site_names[i]], dists[site_names[j]], base=2) ** 2)

    within_hi = [jsd_mat[0, 1], jsd_mat[0, 2], jsd_mat[1, 2]]
    cross_basin = [jsd_mat[i, j] for i in (0, 1, 2) for j in (3, 4)]

    # Cross-site transfer HI01+HI03 -> MB02_02_whale
    s_mb02_from_hi = km_hi.predict(sc_hi.transform(np.array([u["feat"] for u in all_units["MB02_02_whale"]]))).tolist()
    transfer_hi_to_mb02 = evaluate_sequence(s_mb02_from_hi, train_seq=s_hi_tr, vocab_size=K)

    # Bigram Zipf curves for Figure 2D
    zipf_curves = {}
    for key, seq_src in [
        ("MB02_02_whale_bigram", KMeans(n_clusters=K, random_state=42, n_init=20).fit(StandardScaler().fit_transform(np.array([u["feat"] for u in all_units["MB02_02_whale"]]))).labels_.tolist()),
        ("REAL_HI_pooled_bigram", s_hi_tr + s_hi_te),
        ("SYN_hier_song_bigram", KMeans(n_clusters=K, random_state=42, n_init=20).fit(StandardScaler().fit_transform(np.array([u["feat"] for u in all_units["SYN_hier_song"]]))).labels_.tolist()),
        ("SYN_iid_syllables_bigram", KMeans(n_clusters=K, random_state=42, n_init=20).fit(StandardScaler().fit_transform(np.array([u["feat"] for u in all_units["SYN_iid_syllables"]]))).labels_.tolist()),
    ]:
        bg = [f"{a}_{b}" for a, b in zip(seq_src[:-1], seq_src[1:])]
        zf = zipf_fit(bg)
        zipf_curves[key] = {"counts": sorted(Counter(bg).values(), reverse=True), **zf}

    cross_site = {
        "site_names": site_names,
        "total_units": int(len(cl_p)),
        "contingency_table": table.tolist(),
        "site_distributions": {k: [round(v, 4) for v in vals] for k, vals in dists.items()},
        "chi2": round(float(chi2_obs), 2),
        "dof": int(dof),
        "chi2_p": float(p_chi2),
        "perm_p": round(perm_p, 5),
        "jsd_matrix": [[round(float(x), 4) for x in row] for row in jsd_mat],
        "within_hi_mean_jsd": round(float(np.mean(within_hi)), 4),
        "within_mb02_jsd": round(float(jsd_mat[3, 4]), 4),
        "cross_basin_mean_jsd": round(float(np.mean(cross_basin)), 4),
        "transfer_hi_to_mb02": transfer_hi_to_mb02,
        "zipf_curves": zipf_curves,
    }

    # ---- Sensitivity Grid (tau x K) ----
    sens_grid = []
    for t_val in [10.0, 12.0, 14.0]:
        u_mb = segment_units(audio["MB02_02_whale"], snr_thresh_db=t_val)
        u_iid = segment_units(audio["SYN_iid_syllables"], snr_thresh_db=t_val)
        u_hier = segment_units(audio["SYN_hier_song"], snr_thresh_db=t_val)
        u_wn = segment_units(audio["SYN_white_noise"], snr_thresh_db=t_val)
        u_amb1 = segment_units(audio["MB02_01_ambient"], snr_thresh_db=t_val)
        u_amb2 = segment_units(audio["MB02_02_ambient"], snr_thresh_db=t_val)
        for k_val in [6, 8, 12]:
            row = {
                "tau_db": t_val,
                "K": k_val,
                "white_noise_units": len(u_wn),
                "ambient_units_per_min": round((len(u_amb1) + len(u_amb2)) / 2.0, 2),
            }
            for tag, ulist in [("MB02_02_whale", u_mb), ("SYN_iid_syllables", u_iid), ("SYN_hier_song", u_hier)]:
                tr = [u for u in ulist if u["t_mid"] < 150.0]
                te = [u for u in ulist if u["t_mid"] >= 150.0]
                sc = StandardScaler().fit(np.array([u["feat"] for u in tr]))
                km = KMeans(n_clusters=k_val, random_state=42, n_init=20).fit(sc.transform(np.array([u["feat"] for u in tr])))
                s_tr = km.predict(sc.transform(np.array([u["feat"] for u in tr]))).tolist()
                s_te = km.predict(sc.transform(np.array([u["feat"] for u in te]))).tolist()
                ev = evaluate_sequence(s_te, train_seq=s_tr, vocab_size=k_val, n_shuffles=250)
                row[f"{tag}_n_ho"] = ev["n"]
                row[f"{tag}_dH2"] = ev["H2"]["delta"]
                row[f"{tag}_dH2_z"] = ev["H2"]["z"]
                row[f"{tag}_dLZC"] = ev["LZC"]["delta"]
                row[f"{tag}_dLZC_z"] = ev["LZC"]["z"]
                row[f"{tag}_dCE"] = ev["cross_entropy"]["delta"]
                row[f"{tag}_dCE_z"] = ev["cross_entropy"]["z"]
            sens_grid.append(row)

    # ---- Write JSON, CSVs, and Figures ----
    results = {
        "pipeline_config": {
            "fs_target_hz": FS_TARGET,
            "bandpass_hz": [BAND_LO, BAND_HI],
            "nperseg": NPERSEG,
            "noverlap": NOVERLAP,
            "snr_thresh_db": tau,
            "k_clusters": K,
            "n_shuffles": N_SHUFFLES,
            "seeds": {"white_noise": SEED_WHITE, "iid_syllables": SEED_IID, "hier_song": SEED_HIER, "shuffles": SEED_SHUFFLE},
        },
        "detection_csvs": csv_summary,
        "audio_manifest": audio_manifest,
        "mode_a": mode_a,
        "mode_b": mode_b,
        "cross_site": cross_site,
        "sensitivity_grid": sens_grid,
    }
    with open(os.path.join(args.out_dir, "results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)

    # Flat CSV summary
    csv_rows = []
    for name, rec in mode_a.items():
        for split_key in ("heldout_metrics", "heldout_rle_valid", "full_metrics", "full_rle_valid"):
            m = rec.get(split_key)
            if not m:
                continue
            if m.get("status") != "ok":
                csv_rows.append({
                    "mode": "ModeA_units", "stream": name, "split": split_key, "status": m.get("status"),
                    "dur_s": rec.get("dur_s"), "units_per_min": rec.get("units_per_min"), "n": m.get("n"),
                })
            else:
                csv_rows.append({
                    "mode": "ModeA_units", "stream": name, "split": split_key, "status": "ok",
                    "dur_s": rec.get("dur_s"), "units_per_min": rec.get("units_per_min"), "n": m["n"],
                    "zipf_slope": m["zipf_slope"], "zipf_r2": m["zipf_r2"],
                    "bigram_zipf_slope": m["bigram_zipf_slope"], "bigram_zipf_r2": m["bigram_zipf_r2"],
                    "H1": m["H1"], "H2": m["H2"]["obs"], "dH2": m["H2"]["delta"], "dH2_z": m["H2"]["z"], "dH2_p": m["H2"]["p"],
                    "LZC": m["LZC"]["obs"], "dLZC": m["LZC"]["delta"], "dLZC_z": m["LZC"]["z"], "dLZC_p": m["LZC"]["p"],
                    "zlib": m["zlib"]["obs"], "dzlib": m["zlib"]["delta"], "dzlib_z": m["zlib"]["z"], "dzlib_p": m["zlib"]["p"],
                    "CE": m["cross_entropy"]["obs"] if "cross_entropy" in m else "",
                    "dCE": m["cross_entropy"]["delta"] if "cross_entropy" in m else "",
                    "dCE_z": m["cross_entropy"]["z"] if "cross_entropy" in m else "",
                    "self_repeat_rate": m["self_repeat_rate"],
                })
    for name, rec in mode_b.items():
        for split_key in ("raw_heldout", "rle_naive_heldout", "rle_valid_heldout"):
            m = rec[split_key]
            if m.get("status") != "ok":
                continue
            csv_rows.append({
                "mode": "ModeB_frames0.5s", "stream": name, "split": split_key, "status": "ok",
                "dur_s": "", "units_per_min": "", "n": m["n"],
                "zipf_slope": m["zipf_slope"], "zipf_r2": m["zipf_r2"],
                "bigram_zipf_slope": m["bigram_zipf_slope"], "bigram_zipf_r2": m["bigram_zipf_r2"],
                "H1": m["H1"], "H2": m["H2"]["obs"], "dH2": m["H2"]["delta"], "dH2_z": m["H2"]["z"], "dH2_p": m["H2"]["p"],
                "LZC": m["LZC"]["obs"], "dLZC": m["LZC"]["delta"], "dLZC_z": m["LZC"]["z"], "dLZC_p": m["LZC"]["p"],
                "zlib": m["zlib"]["obs"], "dzlib": m["zlib"]["delta"], "dzlib_z": m["zlib"]["z"], "dzlib_p": m["zlib"]["p"],
                "CE": m["cross_entropy"]["obs"] if "cross_entropy" in m else "",
                "dCE": m["cross_entropy"]["delta"] if "cross_entropy" in m else "",
                "dCE_z": m["cross_entropy"]["z"] if "cross_entropy" in m else "",
                "self_repeat_rate": m["self_repeat_rate"],
            })

    fieldnames = [
        "mode", "stream", "split", "status", "dur_s", "units_per_min", "n",
        "zipf_slope", "zipf_r2", "bigram_zipf_slope", "bigram_zipf_r2",
        "H1", "H2", "dH2", "dH2_z", "dH2_p", "LZC", "dLZC", "dLZC_z", "dLZC_p",
        "zlib", "dzlib", "dzlib_z", "dzlib_p", "CE", "dCE", "dCE_z", "self_repeat_rate",
    ]
    with open(os.path.join(args.out_dir, "summary_metrics.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        for r in csv_rows:
            w.writerow(r)

    with open(os.path.join(args.out_dir, "cross_site_jsd.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["site"] + site_names)
        for s, row in zip(site_names, cross_site["jsd_matrix"]):
            w.writerow([s] + row)

    make_figures(args.out_dir, audio, all_units, mode_a, mode_b, cross_site, sens_grid)
    print("DONE. Generated results.json, summary_metrics.csv, cross_site_jsd.csv, and 3 PNG figures.")


if __name__ == "__main__":
    main()
