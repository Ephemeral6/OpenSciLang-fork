#!/usr/bin/env python3
"""
Humpback Whale Song Round-3 Referee: Beyond-Markov-1 Phrase Hierarchy,
Passing-Ship False-Positive Audit, and Six-Sanctuary Confounder Disentanglement
===============================================================================
Reproducible analysis of 13 public NOAA-Navy SanctSound .wav recordings across
6 sanctuaries, 2 ocean basins (North Pacific & North Atlantic), and 2019-2020,
coupled with official SanctSound deployment metadata (depth & DATA_QUALITY),
official Google AI / manual humpback detection CSVs, and 5 deterministic
synthetic audio controls (white noise, i.i.d. syllables, empirical Markov-1
bout chain, passing-ship broadband CPA ramp, and 3-layer hierarchical song).

Usage:
  python humpback_hierarchy_and_confounders.py --data-dir .local-data --out-dir . [--download]

Dependencies:
  Python 3.9+, numpy, scipy, scikit-learn, matplotlib, requests (only for --download).

Data source & attribution:
  NOAA Office of National Marine Sanctuaries and U.S. Navy (2020-2021).
  SanctSound Raw Passive Acoustic Data & Data Products, hosted publicly at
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
from scipy import ndimage, signal, stats
from scipy.io import wavfile
from scipy.io.wavfile import WavFileWarning
from scipy.spatial.distance import jensenshannon
from sklearn.cluster import KMeans
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore", category=WavFileWarning)

GCS_BASE = "https://storage.googleapis.com/noaa-passive-bioacoustic/"
FS_TARGET = 8000
NPERSEG = 512
NOVERLAP = 384
N_PERM = 500
SEED_BASE = 20260500

WAV_CORPUS = [
    {
        "id": "MB02_02_clean",
        "sanctuary": "MB",
        "basin": "East_Pacific",
        "site": "MB02",
        "deployment": "MB02_02",
        "category": "real_whale_long",
        "year": 2019,
        "month": 4,
        "timestamp_utc": "2019-04-19T04:05:41Z",
        "detection_verify": "MB02_02 daily Presence = 1",
        "gcs_object": "sanctsound/products/sound_clips/mb02/sanctsound_mb02_02_sound_clips/data/SanctSound_MB02_02_humpbackwhale_20190419T040541Z.wav",
    },
    {
        "id": "MB02_03_shipmasked",
        "sanctuary": "MB",
        "basin": "East_Pacific",
        "site": "MB02",
        "deployment": "MB02_03",
        "category": "real_whale_shipmasked",
        "year": 2019,
        "month": 10,
        "timestamp_utc": "2019-10-26T22:15:08Z",
        "detection_verify": "MB02_03 daily Presence = 1 (humpbackmaskedbyship)",
        "gcs_object": "sanctsound/products/sound_clips/mb02/sanctsound_mb02_03_sound_clips/data/SanctSound_MB02_03_humpbackmaskedbyship_20191026T221508Z.wav",
    },
    {
        "id": "HI01_01_song",
        "sanctuary": "HI",
        "basin": "Central_Pacific",
        "site": "HI01",
        "deployment": "HI01_01",
        "category": "real_whale",
        "year": 2019,
        "month": 2,
        "timestamp_utc": "2019-02-16T04:58:23Z",
        "detection_verify": "HI01_01 GoogleAI 1h = 1.000",
        "gcs_object": "sanctsound/products/sound_clips/hi01/sanctsound_hi01_01_sound_clips/data/SanctSound_HI01_01_humpbackwhalesong_20190216T045823Z.wav",
    },
    {
        "id": "PM02_01_whale",
        "sanctuary": "PM",
        "basin": "Central_Pacific",
        "site": "PM02",
        "deployment": "PM02_01",
        "category": "real_whale",
        "year": 2020,
        "month": 2,
        "timestamp_utc": "2020-02-27T22:00:02Z",
        "detection_verify": "PM02_01 GoogleAI 1h = 1.000",
        "gcs_object": "sanctsound/products/sound_clips/pm02/sanctsound_pm02_01_sound_clips/data/SanctSound_PM02_01_humpbackwhale_20200227T220002Z.wav",
    },
    {
        "id": "CI02_04_song",
        "sanctuary": "CI",
        "basin": "East_Pacific",
        "site": "CI02",
        "deployment": "CI02_04",
        "category": "real_whale",
        "year": 2020,
        "month": 2,
        "timestamp_utc": "2020-02-25T12:31:54Z",
        "detection_verify": "CI02_04 daily Presence = 1",
        "gcs_object": "sanctsound/products/sound_clips/ci02/sanctsound_ci02_04_sound_clips/data/SanctSound_CI02_04_humpbackwhalesong_20200225T123154Z.wav",
    },
    {
        "id": "CI04_04_song",
        "sanctuary": "CI",
        "basin": "East_Pacific",
        "site": "CI04",
        "deployment": "CI04_04",
        "category": "real_whale",
        "year": 2020,
        "month": 2,
        "timestamp_utc": "2020-02-13T12:28:10Z",
        "detection_verify": "CI04_04 daily Presence = 1",
        "gcs_object": "sanctsound/products/sound_clips/ci04/sanctsound_ci04_04_sound_clips/data/SanctSound_CI04_04_humpbackwhalesong_20200213T122810Z.wav",
    },
    {
        "id": "OC02_03_song",
        "sanctuary": "OC",
        "basin": "East_Pacific",
        "site": "OC02",
        "deployment": "OC02_03",
        "category": "real_whale_4khz",
        "year": 2019,
        "month": 12,
        "timestamp_utc": "2019-12-06T02:56:14Z",
        "detection_verify": "Official SanctSound humpbackwhalesong clip (4 kHz)",
        "gcs_object": "sanctsound/products/sound_clips/oc02/sanctsound_oc02_03_sound_clips/data/SanctSound_OC02_03_humpbackwhalesong_20191206T025614Z.wav",
    },
    {
        "id": "OC02_02_shipwhale",
        "sanctuary": "OC",
        "basin": "East_Pacific",
        "site": "OC02",
        "deployment": "OC02_02",
        "category": "real_whale_shipmasked",
        "year": 2019,
        "month": 9,
        "timestamp_utc": "2019-09-26T08:21:21Z",
        "detection_verify": "OC02_02 daily Presence = 1 (humpbackwhaleandship)",
        "gcs_object": "sanctsound/products/sound_clips/oc02/sanctsound_oc02_02_sound_clips/data/SanctSound_OC02_02_humpbackwhaleandship_20190926T082121Z.wav",
    },
    {
        "id": "SB03_05_whale",
        "sanctuary": "SB",
        "basin": "North_Atlantic",
        "site": "SB03",
        "deployment": "SB03_05",
        "category": "real_whale",
        "year": 2019,
        "month": 9,
        "timestamp_utc": "2019-09-09T21:31:08Z",
        "detection_verify": "SB03_05 daily Presence = 1 (North Atlantic)",
        "gcs_object": "sanctsound/products/sound_clips/sb03/sanctsound_sb03_05_sound_clips/data/SanctSound_SB03_05_humpbackwhale_20190909T213108Z.wav",
    },
    {
        "id": "SB03_09_whale",
        "sanctuary": "SB",
        "basin": "North_Atlantic",
        "site": "SB03",
        "deployment": "SB03_09",
        "category": "real_whale",
        "year": 2020,
        "month": 4,
        "timestamp_utc": "2020-04-30T01:43:00Z",
        "detection_verify": "SB03_09 daily Presence = 1 (North Atlantic; upstream filename typo humpackwhale)",
        "gcs_object": "sanctsound/products/sound_clips/sb03/sanctsound_sb03_09_sound_clips/data/SanctSound_SB03_09_humpackwhale_20200430T014300Z.wav",
    },
    {
        "id": "CI05_04_ambient",
        "sanctuary": "CI",
        "basin": "East_Pacific",
        "site": "CI05",
        "deployment": "CI05_04",
        "category": "real_ambient_zero",
        "year": 2020,
        "month": 2,
        "timestamp_utc": "2020-02-07T15:37:47Z",
        "detection_verify": "CI05_04 daily Presence = 0 (verified whale-free)",
        "gcs_object": "sanctsound/products/sound_clips/ci05/sanctsound_ci05_04_sound_clips/data/SanctSound_CI05_04_soundscape_20200207T153747Z.wav",
    },
    {
        "id": "HI06_01_fishchorus",
        "sanctuary": "HI",
        "basin": "Central_Pacific",
        "site": "HI06",
        "deployment": "HI06_01",
        "category": "real_hawaii_summer_bio",
        "year": 2020,
        "month": 6,
        "timestamp_utc": "2020-06-15T03:17:58Z",
        "detection_verify": "HI06_01 GoogleAI 1h = 0.000 (Hawaii summer non-breeding)",
        "gcs_object": "sanctsound/products/sound_clips/hi06/sanctsound_hi06_01_sound_clips/data/SanctSound_HI06_01_fishchorus_20200615T031758Z.wav",
    },
    {
        "id": "HI06_01_shrimp",
        "sanctuary": "HI",
        "basin": "Central_Pacific",
        "site": "HI06",
        "deployment": "HI06_01",
        "category": "real_hawaii_summer_bio",
        "year": 2020,
        "month": 6,
        "timestamp_utc": "2020-06-30T15:15:47Z",
        "detection_verify": "HI06_01 GoogleAI 1h = 0.000 (Hawaii summer non-breeding)",
        "gcs_object": "sanctsound/products/sound_clips/hi06/sanctsound_hi06_01_sound_clips/data/SanctSound_HI06_01_snappingshrimp_20200630T151547Z.wav",
    },
]

META_DEPS = [
    "hi01_01", "hi03_01", "hi05_01", "hi06_01", "pm02_01",
    "mb02_01", "mb02_02", "mb02_03",
    "ci02_04", "ci04_04", "ci05_04",
    "oc02_02", "sb03_05", "sb03_09",
]

DET_CSVS = [
    ("HI01_01", "sanctsound/products/detections/hi01/sanctsound_hi01_01_googleai_humpbackwhale_1h/data/SanctSound_HI01_01_GoogleAI_humpbackwhale_1h.csv"),
    ("HI06_01", "sanctsound/products/detections/hi06/sanctsound_hi06_01_googleai_humpbackwhale_1h/data/SanctSound_HI06_01_GoogleAI_humpbackwhale_1h.csv"),
    ("PM02_01", "sanctsound/products/detections/pm02/sanctsound_pm02_01_googleai_humpbackwhale_1h/data/SanctSound_PM02_01_GoogleAI_humpbackwhale_1h.csv"),
    ("MB02_02", "sanctsound/products/detections/mb02/sanctsound_mb02_02_humpbackwhale_1d/data/SanctSound_MB02_02_humpbackwhale_1d.csv"),
    ("MB02_03", "sanctsound/products/detections/mb02/sanctsound_mb02_03_humpbackwhale_1d/data/SanctSound_MB02_03_humpbackwhale_1d.csv"),
    ("CI02_04", "sanctsound/products/detections/ci02/sanctsound_ci02_04_humpbackwhale_1d/data/SanctSound_CI02_04_humpbackwhale_1d.csv"),
    ("CI04_04", "sanctsound/products/detections/ci04/sanctsound_ci04_04_humpbackwhale_1d/data/SanctSound_CI04_04_humpbackwhale_1d.csv"),
    ("CI05_04", "sanctsound/products/detections/ci05/sanctsound_ci05_04_humpbackwhale_1d/data/SanctSound_CI05_04_humpbackwhale_1d.csv"),
    ("OC02_02", "sanctsound/products/detections/oc02/sanctsound_oc02_02_humpbackwhale_1d/data/SanctSound_OC02_02_humpbackwhale_1d.csv"),
    ("SB03_05", "sanctsound/products/detections/sb03/sanctsound_sb03_05_humpbackwhale_1d/data/SanctSound_SB03_05_humpbackwhale_1d.csv"),
    ("SB03_09", "sanctsound/products/detections/sb03/sanctsound_sb03_09_humpbackwhale_1d/data/SanctSound_SB03_09_humpbackwhale_1d.csv"),
]


def download_corpus(data_dir):
    import requests
    wav_dir = os.path.join(data_dir, "wav")
    meta_dir = os.path.join(data_dir, "meta")
    det_dir = os.path.join(data_dir, "det")
    for d in (wav_dir, meta_dir, det_dir):
        os.makedirs(d, exist_ok=True)
    sess = requests.Session()
    for item in WAV_CORPUS:
        out = os.path.join(wav_dir, os.path.basename(item["gcs_object"]))
        if not os.path.exists(out):
            r = sess.get(GCS_BASE + item["gcs_object"], timeout=30)
            r.raise_for_status()
            with open(out, "wb") as f:
                f.write(r.content)
    for dep in META_DEPS:
        site = dep.split("_")[0]
        obj = f"sanctsound/audio/{site}/sanctsound_{dep}/metadata/SanctSound_{dep.upper()}.json"
        out = os.path.join(meta_dir, os.path.basename(obj))
        if not os.path.exists(out):
            r = sess.get(GCS_BASE + obj, timeout=30)
            r.raise_for_status()
            with open(out, "wb") as f:
                f.write(r.content)
    for _, obj in DET_CSVS:
        out = os.path.join(det_dir, os.path.basename(obj))
        if not os.path.exists(out):
            r = sess.get(GCS_BASE + obj, timeout=30)
            r.raise_for_status()
            with open(out, "wb") as f:
                f.write(r.content)


def load_wav_band(path, band_lo=80.0, band_hi=3500.0):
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
    eff_hi = min(band_hi, 0.45 * min(sr, FS_TARGET))
    if sr != FS_TARGET:
        g = math.gcd(int(sr), FS_TARGET)
        x8 = signal.resample_poly(x, FS_TARGET // g, int(sr) // g)
    else:
        x8 = x
    sos = signal.butter(4, [band_lo, eff_hi], btype="bandpass", fs=FS_TARGET, output="sos")
    xb = signal.sosfiltfilt(sos, x8)
    raw = open(path, "rb").read()
    info = {
        "sr_orig": int(sr_w),
        "channels": int(ch),
        "bit_depth": int(sw * 8),
        "dur_s": round(nf / float(sr_w), 2),
        "bytes": len(raw),
        "sha256": hashlib.sha256(raw).hexdigest(),
        "eff_hi_hz": round(float(eff_hi), 1),
    }
    return xb, info


def compute_spectrogram_bg(x8, band_lo=80.0, band_hi=3500.0, use_local_bg=True, local_win_s=15.0):
    f, t, Sxx = signal.spectrogram(x8, fs=FS_TARGET, nperseg=NPERSEG, noverlap=NOVERLAP, window="hann")
    dt = float(t[1] - t[0])
    m = (f >= band_lo) & (f <= band_hi)
    fm = f[m]
    Sdb = 10.0 * np.log10(Sxx[m, :] + 1e-18)
    if use_local_bg:
        blk = max(1, int(round(0.5 / dt)))
        n_t = Sdb.shape[1]
        n_b = max(1, int(math.ceil(n_t / blk)))
        blk_t = np.zeros(n_b)
        blk_q = np.zeros((Sdb.shape[0], n_b))
        for b in range(n_b):
            i0 = b * blk
            i1 = min(n_t, (b + 1) * blk)
            blk_t[b] = 0.5 * (t[i0] + t[i1 - 1])
            blk_q[:, b] = np.percentile(Sdb[:, i0:i1], 25, axis=1)
        win_b = max(3, int(round(local_win_s / 0.5)))
        if win_b % 2 == 0:
            win_b += 1
        blk_bg = ndimage.percentile_filter(blk_q, percentile=25, size=(1, win_b), mode="reflect")
        bg = np.empty_like(Sdb)
        for fi in range(Sdb.shape[0]):
            bg[fi, :] = np.interp(t, blk_t, blk_bg[fi, :])
    else:
        bg = np.percentile(Sdb, 25, axis=1, keepdims=True)
    excess = np.maximum(Sdb - bg, 0.0)
    ex_sm = ndimage.gaussian_filter(excess, sigma=(1.0, 1.5))
    top5 = np.mean(np.sort(ex_sm, axis=0)[-5:, :], axis=0)
    med_ex = np.median(ex_sm, axis=0)
    tonal_top5 = np.maximum(top5 - med_ex, 0.0)
    frame_med_db = np.median(Sdb, axis=0)
    return fm, t, dt, Sdb, excess, ex_sm, top5, tonal_top5, frame_med_db


def segment_units(
    x8, band_lo=80.0, band_hi=3500.0, snr_thresh_db=12.0,
    use_local_bg=True, local_win_s=15.0, max_flatness=0.55,
    min_dur=0.10, max_dur=2.5, min_gap=0.06,
):
    fm, t, dt, Sdb, excess, ex_sm, top5, tonal_top5, frame_med_db = compute_spectrogram_bg(
        x8, band_lo=band_lo, band_hi=band_hi, use_local_bg=use_local_bg, local_win_s=local_win_s
    )
    use_tonal = max_flatness < 0.999
    active = (top5 > snr_thresh_db) & (tonal_top5 > (snr_thresh_db - 2.0)) if use_tonal else (top5 > snr_thresh_db)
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
            sub = tonal_top5[idx] if use_tonal else top5[idx]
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
        geo_mean = float(np.exp(np.mean(np.log(spec_prof + 1e-12))))
        arith_mean = float(np.mean(spec_prof + 1e-12))
        flatness = geo_mean / (arith_mean + 1e-12)
        if use_tonal and flatness > max_flatness:
            continue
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
        tonality = float(np.max(tonal_top5[sl])) if use_tonal else float(np.max(top5[sl]))
        band_ratios = [float(np.sum(spec_norm[bm])) if np.any(bm) else 0.0 for bm in bmasks]
        feat = [
            math.log10(dur), math.log2(max(f_peak, 50.0)), math.log2(max(f_cent, 50.0)),
            math.log2(max(f_bw, 10.0)), math.log2(max(f_q25, 50.0)), math.log2(max(f_q50, 50.0)),
            math.log2(max(f_q75, 50.0)), fm_slope, tonality / 20.0, *band_ratios,
        ]
        units.append({
            "t_start": t0, "t_end": t1, "t_mid": 0.5 * (t0 + t1), "dur": dur,
            "f_peak": f_peak, "f_cent": f_cent, "f_bw": f_bw, "snr_db": tonality,
            "flatness": flatness, "fm_slope": fm_slope, "feat": feat,
        })
    return units, {"t": t, "fm": fm, "ex_sm": ex_sm, "frame_med_db": frame_med_db}


# ---------------- Deterministic Synthetic Controls ----------------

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
    dur = float(np.clip(d_mean * rng.uniform(0.92, 1.08), 0.25, 0.85))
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
    return sig


def build_hier_seq_14s(n_target=210, seed=20260503):
    """3-layer synthetic humpback song with realistic ~14-15 s phrase period:
    8-unit phrases (each ~1.8 s step -> ~14.4 s phrase cycle), 5 reps/theme, 4% noise."""
    rng = np.random.default_rng(seed)
    phrases = {
        "T1": [0, 0, 1, 2, 3, 2, 1, 4],
        "T2": [5, 5, 6, 7, 4, 7, 6, 2],
        "T3": [1, 3, 5, 7, 6, 4, 2, 0],
    }
    order = ["T1", "T2", "T3"]
    seq = []
    idx = 0
    while len(seq) < n_target:
        th = order[idx % len(order)]
        reps = 5
        for _ in range(reps):
            for u in phrases[th]:
                seq.append(int(rng.integers(0, 8)) if rng.random() < 0.04 else u)
        idx += 1
    return seq[:n_target]


def synth_song(seq, dur_s=300.0, seed=20260501, snr_db=20.0, gap_range=(1.10, 1.45)):
    rng = np.random.default_rng(seed)
    n_total = int(round(dur_s * FS_TARGET))
    raw = rng.standard_normal(n_total)
    b_p, a_p = signal.butter(1, 300.0 / (FS_TARGET / 2.0), btype="low")
    bg = signal.lfilter(b_p, a_p, raw) + 0.15 * raw
    sos = signal.butter(4, [80.0, 3500.0], btype="bandpass", fs=FS_TARGET, output="sos")
    bg = signal.sosfiltfilt(sos, bg)
    bg_rms = 0.005
    bg = bg / (np.sqrt(np.mean(bg ** 2)) + 1e-12) * bg_rms
    sig_amp = bg_rms * (10.0 ** (snr_db / 20.0))
    y = bg.copy()
    cursor = int(1.0 * FS_TARGET)
    for u in seq:
        w = _make_unit_waveform(int(u), rng)
        nw = len(w)
        if cursor + nw >= n_total - int(0.5 * FS_TARGET):
            break
        y[cursor : cursor + nw] += sig_amp * w * rng.uniform(0.85, 1.15)
        cursor += nw + int(round(rng.uniform(*gap_range) * FS_TARGET))
    return signal.sosfiltfilt(sos, y)


def synth_passing_ship(dur_s=180.0, seed=20260504, peak_gain_db=14.0):
    rng = np.random.default_rng(seed)
    n = int(round(dur_s * FS_TARGET))
    t = np.arange(n) / float(FS_TARGET)
    sos = signal.butter(4, [80.0, 3500.0], btype="bandpass", fs=FS_TARGET, output="sos")
    bg = signal.sosfiltfilt(sos, rng.standard_normal(n))
    bg = bg / (np.sqrt(np.mean(bg ** 2)) + 1e-12) * 0.005
    env_db = peak_gain_db * np.exp(-0.5 * ((t - 105.0) / 32.0) ** 2)
    flutter = 1.0 + 0.35 * np.sin(2 * np.pi * 1.15 * t) * np.exp(-0.5 * ((t - 105.0) / 38.0) ** 2)
    amp = (10.0 ** (env_db / 20.0) - 1.0) * np.maximum(flutter, 0.2)
    ship_lo = signal.sosfiltfilt(signal.butter(4, [80.0, 1200.0], btype="bandpass", fs=FS_TARGET, output="sos"), rng.standard_normal(n))
    ship_hi = signal.sosfiltfilt(signal.butter(4, [800.0, 3500.0], btype="bandpass", fs=FS_TARGET, output="sos"), rng.standard_normal(n))
    ship_lo /= np.sqrt(np.mean(ship_lo ** 2)) + 1e-12
    ship_hi /= np.sqrt(np.mean(ship_hi ** 2)) + 1e-12
    hf_weight = np.exp(-0.5 * ((t - 105.0) / 22.0) ** 2)
    ship = 0.005 * amp * (0.75 * ship_lo + 0.85 * hf_weight * ship_hi)
    return signal.sosfiltfilt(sos, bg + ship)


# ---------------- Beyond-Markov-1 Hierarchy & SSM Analytics ----------------

def entropy_h2(seq):
    n = len(seq)
    if n < 2:
        return 0.0
    bi = Counter(zip(seq[:-1], seq[1:]))
    pr = Counter(seq[:-1])
    tot = n - 1
    return float(-sum((c / tot) * math.log2(c / pr[a]) for (a, b), c in bi.items()))


def sample_markov1_chain(seq, rng, n_out=None):
    n = len(seq) if n_out is None else n_out
    trans = {}
    for a, b in zip(seq[:-1], seq[1:]):
        trans.setdefault(a, []).append(b)
    all_syms = list(seq)
    cur = int(rng.choice(all_syms))
    out = [cur]
    for _ in range(n - 1):
        nxt = trans.get(cur)
        cur = int(nxt[int(rng.integers(0, len(nxt)))]) if nxt else int(all_syms[int(rng.integers(0, len(all_syms)))])
        out.append(cur)
    return out


def timelag_recurrence_curve(Xn, t_mids, bins_s):
    S = Xn @ Xn.T
    t = np.asarray(t_mids, dtype=np.float64)
    dt_mat = np.abs(t[:, None] - t[None, :])
    iu = np.triu_indices(len(t), k=2)
    dts = dt_mat[iu]
    sims = S[iu]
    vals = []
    for a, b in zip(bins_s[:-1], bins_s[1:]):
        m = (dts >= a) & (dts < b)
        vals.append(float(np.mean(sims[m])) if np.sum(m) >= 5 else np.nan)
    return np.array(vals, dtype=np.float64), S


def foote_novelty(S_mat, L=18):
    n = S_mat.shape[0]
    if n <= 2 * L + 2:
        return np.zeros(n)
    g = np.exp(-0.5 * (np.linspace(-2, 2, 2 * L) ** 2))
    G = np.outer(g, g)
    K = np.ones((2 * L, 2 * L))
    K[:L, L:] = -1.0
    K[L:, :L] = -1.0
    K *= G
    K /= np.sum(np.abs(K))
    nov = np.zeros(n)
    for i in range(L, n - L):
        nov[i] = float(np.sum(S_mat[i - L : i + L, i - L : i + L] * K))
    return nov


def evaluate_hierarchy_referee(units, name, n_perm=N_PERM, seed=20260510):
    if len(units) < 25:
        return {"name": name, "n": len(units), "status": "rejected_or_insufficient"}
    feats = np.array([u["feat"] for u in units], dtype=np.float64)
    t_mids = np.array([u["t_mid"] for u in units], dtype=np.float64)
    dur_span = float(t_mids[-1] - t_mids[0])
    X = StandardScaler().fit_transform(feats)
    Xn = X / (np.linalg.norm(X, axis=1, keepdims=True) + 1e-12)
    K = min(8, max(3, len(units) // 10))
    km = KMeans(n_clusters=K, random_state=42, n_init=20).fit(X)
    seq = km.labels_.tolist()

    rng = np.random.default_rng(seed)
    h2_obs = entropy_h2(seq)
    h2_iid = [entropy_h2(rng.permutation(seq).tolist()) for _ in range(n_perm)]
    dh2 = float(np.mean(h2_iid) - h2_obs)
    zh2 = dh2 / (float(np.std(h2_iid, ddof=1)) + 1e-12)
    ph2 = float((np.sum(np.array(h2_iid) <= h2_obs) + 1) / (n_perm + 1))

    max_dt = min(58.0, 0.5 * dur_span)
    bins = np.arange(6.0, max_dt + 0.1, 2.0)
    dt_centers = 0.5 * (bins[:-1] + bins[1:])
    obs_r, S_obs = timelag_recurrence_curve(Xn, t_mids, bins)
    valid = ~np.isnan(obs_r)
    if int(np.sum(valid)) < 8:
        return {"name": name, "n": len(units), "status": "short_span"}

    slope_obs, intercept_obs = np.polyfit(dt_centers[valid], obs_r[valid], 1)
    det_obs = obs_r[valid] - (slope_obs * dt_centers[valid] + intercept_obs)
    obs_det_peak = float(np.max(det_obs))
    obs_det_peak_t = float(dt_centers[valid][int(np.argmax(det_obs))])

    m_phrase = (dt_centers >= 8.0) & (dt_centers <= min(40.0, max_dt)) & valid
    obs_raw_peak = float(np.max(obs_r[m_phrase]))
    obs_raw_peak_t = float(dt_centers[m_phrase][int(np.argmax(obs_r[m_phrase]))])

    fft_pow = np.abs(np.fft.rfft(det_obs - np.mean(det_obs))) ** 2
    fft_freqs = np.fft.rfftfreq(len(det_obs), d=2.0)
    band_f = (fft_freqs >= 1.0 / 40.0) & (fft_freqs <= 1.0 / 6.0)
    obs_fft_peak = float(np.max(fft_pow[band_f])) if np.any(band_f) else 0.0
    obs_fft_period = float(1.0 / fft_freqs[band_f][int(np.argmax(fft_pow[band_f]))]) if np.any(band_f) else 0.0

    # Unit-lag continuous SSM (lag 2..16)
    max_ulag = min(16, len(units) - 6)
    ulag_obs = [float(np.mean(np.diag(S_obs, k=l))) for l in range(2, max_ulag + 1)]
    obs_ulag_peak = max(ulag_obs)
    obs_ulag_best = 2 + int(np.argmax(ulag_obs))

    # Foote checkerboard novelty for long clips (n >= 100)
    do_foote = len(units) >= 100
    nov_obs = foote_novelty(S_obs, L=18) if do_foote else None
    obs_nov_peak = float(np.max(nov_obs)) if do_foote else None
    obs_nov_t = float(t_mids[int(np.argmax(nov_obs))]) if do_foote else None

    # Markov-1 feature resampling surrogate null (N_PERM realizations)
    crows = {k: np.where(km.labels_ == k)[0] for k in range(K)}
    null_curves = []
    null_raw, null_det, null_fft, null_ulag, null_nov = [], [], [], [], []
    for _ in range(n_perm):
        ms = sample_markov1_chain(seq, rng)
        midx = [int(rng.choice(crows[s])) for s in ms]
        Xnm = Xn[midx]
        mr, Sm = timelag_recurrence_curve(Xnm, t_mids, bins)
        mv = ~np.isnan(mr)
        if int(np.sum(mv)) < 8:
            continue
        null_curves.append(mr)
        sl, ic = np.polyfit(dt_centers[mv], mr[mv], 1)
        mdet = mr[mv] - (sl * dt_centers[mv] + ic)
        null_det.append(float(np.max(mdet)))
        mp_m = (dt_centers >= 8.0) & (dt_centers <= min(40.0, max_dt)) & mv
        if np.any(mp_m):
            null_raw.append(float(np.max(mr[mp_m])))
        mpow = np.abs(np.fft.rfft(mdet - np.mean(mdet))) ** 2
        if np.any(band_f) and len(mpow) == len(fft_freqs):
            null_fft.append(float(np.max(mpow[band_f])))
        null_ulag.append(max(float(np.mean(np.diag(Sm, k=l))) for l in range(2, max_ulag + 1)))
        if do_foote:
            null_nov.append(float(np.max(foote_novelty(Sm, L=18))))

    def stat_pack(obs, arr):
        a = np.asarray(arr, dtype=np.float64)
        mu, sd = float(np.mean(a)), float(np.std(a, ddof=1))
        z = (obs - mu) / (sd + 1e-12)
        p = (float(np.sum(a >= obs)) + 1.0) / (len(a) + 1.0)
        return {"obs": round(float(obs), 4), "null_mean": round(mu, 4), "null_sd": round(sd, 4), "z": round(float(z), 2), "p": round(float(p), 4)}

    null_mat = np.array(null_curves, dtype=np.float64)
    curve_q05 = np.nanpercentile(null_mat, 5, axis=0)
    curve_q50 = np.nanpercentile(null_mat, 50, axis=0)
    curve_q95 = np.nanpercentile(null_mat, 95, axis=0)

    out = {
        "name": name,
        "n": len(units),
        "status": "ok",
        "median_flatness": round(float(np.median([u["flatness"] for u in units])), 3),
        "median_f_cent": round(float(np.median([u["f_cent"] for u in units])), 1),
        "self_repeat_rate": round(float(np.mean([a == b for a, b in zip(seq[:-1], seq[1:])])), 4),
        "H2_iid": {"obs": round(h2_obs, 4), "delta": round(dh2, 4), "z": round(zh2, 2), "p": round(ph2, 4)},
        "ssm_slope_per_10s": round(float(slope_obs * 10.0), 4),
        "raw_timelag_M1": {**stat_pack(obs_raw_peak, null_raw), "peak_t_s": round(obs_raw_peak_t, 1)},
        "detrend_timelag_M1": {**stat_pack(obs_det_peak, null_det), "peak_t_s": round(obs_det_peak_t, 1)},
        "fft_comb_M1": {**stat_pack(obs_fft_peak, null_fft), "peak_period_s": round(obs_fft_period, 1)},
        "unitlag_ssm_M1": {**stat_pack(obs_ulag_peak, null_ulag), "peak_lag": int(obs_ulag_best)},
        "curve_dt_s": [round(float(x), 1) for x in dt_centers],
        "curve_obs": [None if np.isnan(x) else round(float(x), 4) for x in obs_r],
        "curve_q05": [None if np.isnan(x) else round(float(x), 4) for x in curve_q05],
        "curve_q50": [None if np.isnan(x) else round(float(x), 4) for x in curve_q50],
        "curve_q95": [None if np.isnan(x) else round(float(x), 4) for x in curve_q95],
        "fft_periods_s": [round(float(1.0 / f), 2) for f in fft_freqs[band_f]],
        "fft_power": [round(float(p), 5) for p in fft_pow[band_f]],
        "_S_obs": S_obs,
        "_t_mids": t_mids,
    }
    if do_foote:
        out["foote_theme_novelty_M1"] = {**stat_pack(obs_nov_peak, null_nov), "peak_t_s": round(obs_nov_t, 1)}
    return out


def cliff_delta(a, b):
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    diff = a[:, None] - b[None, :]
    return float((np.sum(diff > 0) - np.sum(diff < 0)) / (len(a) * len(b)))


# ---------------- Plotting (compact, <350 KB/PNG) ----------------

def make_figures(out_dir, audio_map, meta_map, ref_global, ref_local, ship_profile, conf_res, sens_grid, jsd_info):
    plt.rcParams.update({
        "font.size": 8.6,
        "axes.titlesize": 9.3,
        "axes.labelsize": 8.6,
        "figure.dpi": 112,
    })

    # ---- Figure 1: Passing-Ship False-Positive Trap & Local+Tonal Defense ----
    fig = plt.figure(figsize=(12.2, 7.6))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 1.0], hspace=0.40, wspace=0.30)

    # Panel A: MB02_03_shipmasked 0-180s spectrogram + Global vs Local+Tonal detections
    ax = fig.add_subplot(gs[0, 0])
    xb_ship = audio_map["MB02_03_shipmasked"]
    u_g, sg = segment_units(xb_ship, 80.0, 3500.0, use_local_bg=False, max_flatness=1.0)
    u_l, _ = segment_units(xb_ship, 80.0, 3500.0, use_local_bg=True, max_flatness=0.55)
    # Downsample spectrogram in time for clean lightweight rendering
    step = max(1, len(sg["t"]) // 600)
    im = ax.pcolormesh(sg["t"][::step], sg["fm"] / 1000.0, np.clip(sg["ex_sm"][:, ::step], 0, 32),
                       shading="auto", cmap="inferno", vmin=0, vmax=32)
    for u in u_g:
        ax.plot([u["t_start"], u["t_end"]], [3.40, 3.40], color="#ff5252", lw=3.0, solid_capstyle="butt")
    for u in u_l:
        ax.plot([u["t_start"], u["t_end"]], [3.22, 3.22], color="#00e676", lw=3.0, solid_capstyle="butt")
    ax.axvspan(90, 150, color="white", alpha=0.12)
    ax.text(120, 2.75, "Ship CPA\n(+12.9 dB floor)\nGlobal: 72 fake\nLocal+Tonal: 1", color="white",
            ha="center", va="top", fontsize=7.8, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.25", fc="black", alpha=0.65))
    ax.set_title("A. Ship-Masked MB02_03 (180 s): Red=GlobalBG, Green=Local+Tonal", fontweight="bold")
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("Freq (kHz)")
    ax.set_ylim(0.08, 3.55)

    # Panel B: 30s Noise Floor & Unit Detection Trajectory (MB02_03 vs MB02_02)
    ax = fig.add_subplot(gs[0, 1])
    bins30 = [r["t_mid"] for r in ship_profile["MB02_03_shipmasked"]]
    fl_s = [r["floor_db"] for r in ship_profile["MB02_03_shipmasked"]]
    ng_s = [r["n_global"] for r in ship_profile["MB02_03_shipmasked"]]
    nl_s = [r["n_local"] for r in ship_profile["MB02_03_shipmasked"]]
    ax.bar(np.array(bins30) - 4.5, ng_s, width=8.5, color="#d62728", alpha=0.82, edgecolor="black", lw=0.5, label="Global-BG units / 30 s (Trap)")
    ax.bar(np.array(bins30) + 4.5, nl_s, width=8.5, color="#2ca02c", alpha=0.88, edgecolor="black", lw=0.5, label="Local+Tonal units / 30 s (Clean)")
    ax.set_xlabel("Time Window Midpoint in MB02_03_shipmasked (s)")
    ax.set_ylabel("Detected Units per 30 s")
    ax.set_ylim(0, 48)
    ax.grid(axis="y", linestyle="--", alpha=0.35)
    ax2 = ax.twinx()
    ax2.plot(bins30, fl_s, color="#1f77b4", marker="o", lw=2.0, label="Broadband Floor (dB)")
    ax2.set_ylabel("Median Broadband Floor (dB rel.)", color="#1f77b4")
    ax2.tick_params(axis="y", labelcolor="#1f77b4")
    ax2.set_ylim(-95, -75)
    lines1, labels1 = ax.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax.legend(lines1 + lines2, labels1 + labels2, loc="upper left", fontsize=7.6)
    ax.set_title("B. CPA Floor Rise (+12.9 dB) Triggers 72 Global-BG False Units", fontweight="bold")

    # Panel C: Negative & Real Control Detection Rate Comparison (Global vs Local+Tonal)
    ax = fig.add_subplot(gs[1, 0])
    ctrl_items = [
        ("SYN_white_noise", "White\nNoise", 300.0),
        ("SYN_passing_ship", "Syn\nShip", 180.0),
        ("CI05_04_ambient", "CI05\nAmb.", 60.0),
        ("HI06_01_fishchorus", "HI06\nFish", 5.1),
        ("HI06_01_shrimp", "HI06\nShrimp", 5.1),
        ("MB02_03_shipmasked", "MB02_03\nShipMask", 180.0),
        ("MB02_02_clean", "MB02_02\nClean", 300.0),
        ("HI01_01_song", "HI01\nSong", 60.9),
    ]
    x = np.arange(len(ctrl_items))
    w = 0.36
    rg = [ref_global[k]["n"] / (d / 60.0) for k, _, d in ctrl_items]
    rl = [ref_local[k]["n"] / (d / 60.0) for k, _, d in ctrl_items]
    ax.bar(x - w / 2, rg, width=w, color="#d62728", alpha=0.80, edgecolor="black", lw=0.5, label="Round-2 Global-BG")
    ax.bar(x + w / 2, rl, width=w, color="#1f77b4", alpha=0.90, edgecolor="black", lw=0.5, label="Round-3 Local+Tonal")
    for i, (vg, vl) in enumerate(zip(rg, rl)):
        if vg > 0:
            ax.text(i - w / 2, vg + 1.2, f"{vg:.0f}", ha="center", va="bottom", fontsize=7.0, color="#a00000")
        ax.text(i + w / 2, vl + 1.2, f"{vl:.0f}", ha="center", va="bottom", fontsize=7.0, color="#0b4f8a", fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels([lbl for _, lbl, _ in ctrl_items], fontsize=7.2)
    ax.set_ylabel("Detected Units / min")
    ax.set_ylim(0, max(max(rg), max(rl)) * 1.18)
    ax.legend(loc="upper left", fontsize=7.8)
    ax.grid(axis="y", linestyle="--", alpha=0.35)
    ax.set_title("C. Stage-1 Audit: Local+Tonal Gives 0/min on All 5 Non-Whale Controls", fontweight="bold")

    # Panel D: Trap #3 Quantitative Audit (1st-order dH2 & Raw SSM vs Detrended SSM on GlobalBG)
    ax = fig.add_subplot(gs[1, 1])
    trap_keys = [
        ("SYN_passing_ship", "Syn Ship\n(GlobalBG)"),
        ("MB02_03_shipmasked", "Real ShipMask\n(GlobalBG)"),
        ("SYN_markov1_bout", "Syn Markov-1\n(Local+Tonal)"),
        ("MB02_02_clean", "MB02_02 Clean\n(Local+Tonal)"),
        ("SYN_hier_song", "Syn Hier.\n(Local+Tonal)"),
    ]
    z_h2, z_raw, z_det = [], [], []
    for k, _ in trap_keys:
        src = ref_global[k] if k in ("SYN_passing_ship", "MB02_03_shipmasked") else ref_local[k]
        z_h2.append(min(src["H2_iid"]["z"], 25.0))
        z_raw.append(min(src["raw_timelag_M1"]["z"], 25.0))
        z_det.append(min(src["detrend_timelag_M1"]["z"], 25.0))
    xt = np.arange(len(trap_keys))
    wt = 0.25
    ax.bar(xt - wt, z_h2, width=wt, color="#9467bd", edgecolor="black", lw=0.5, label=r"1st-Order $\Delta H_2$ z (vs i.i.d.)")
    ax.bar(xt, z_raw, width=wt, color="#ff7f0e", edgecolor="black", lw=0.5, label="2nd-Order Raw SSM z (vs M1)")
    ax.bar(xt + wt, z_det, width=wt, color="#2ca02c", edgecolor="black", lw=0.5, label="2nd-Order Detrended SSM z (vs M1)")
    ax.axhline(2.58, color="crimson", linestyle="--", lw=1.0, label="z = 2.58 (p ~ 0.005)")
    ax.axhline(0, color="black", lw=0.8)
    ax.set_xticks(xt)
    ax.set_xticklabels([lbl for _, lbl in trap_keys], fontsize=7.6)
    ax.set_ylabel("z-score (capped at 25)")
    ax.set_ylim(-2.5, 28.0)
    ax.legend(loc="upper left", fontsize=7.3)
    ax.grid(axis="y", linestyle="--", alpha=0.35)
    ax.set_title("D. Trap #3: Ship Drift & Markov-1 Fail Detrended SSM Test", fontweight="bold")

    fig.savefig(os.path.join(out_dir, "fig1_ship_masking_trap_and_defense.png"), bbox_inches="tight")
    plt.close(fig)

    # ---- Figure 2: Five-in-One Beyond-Markov-1 Hierarchical SSM Referee ----
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.2))
    plt.subplots_adjust(hspace=0.40, wspace=0.32)

    # Panel A: 2D Continuous Self-Similarity Matrix of MB02_02_clean
    ax = axes[0, 0]
    r_mb = ref_local["MB02_02_clean"]
    S_mb = r_mb["_S_obs"]
    tm_mb = r_mb["_t_mids"]
    im = ax.imshow(S_mb, origin="lower", extent=[tm_mb[0], tm_mb[-1], tm_mb[0], tm_mb[-1]],
                   cmap="RdBu_r", vmin=-0.6, vmax=0.8, aspect="auto", interpolation="nearest")
    cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
    cb.set_label("Unit Cosine Similarity")
    ax.set_title("A. Continuous 2D SSM: MB02_02_clean (300 s, n=180)", fontweight="bold")
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("Time (s)")

    # Panel B: Continuous Time-Lag Recurrence R(dt) with 95% Markov-1 Envelope
    ax = axes[0, 1]
    dt_x = np.array(r_mb["curve_dt_s"])
    ax.fill_between(dt_x, r_mb["curve_q05"], r_mb["curve_q95"], color="#1f77b4", alpha=0.18, label="MB02_02 Markov-1 90% Null")
    ax.plot(dt_x, r_mb["curve_obs"], color="#0b4f8a", lw=2.2, marker="o", ms=3.5, label="MB02_02_clean (Real 5 min)")
    r_m1 = ref_local["SYN_markov1_bout"]
    ax.plot(r_m1["curve_dt_s"], r_m1["curve_obs"], color="#7f7f7f", lw=1.6, linestyle="--", label="SYN_markov1_bout (Neg.)")
    r_hr = ref_local["SYN_hier_song"]
    ax.plot(r_hr["curve_dt_s"], r_hr["curve_obs"], color="#2ca02c", lw=1.6, alpha=0.85, label="SYN_hier_song (Pos. ~13s)")
    r_sh = ref_global["MB02_03_shipmasked"]
    ax.plot(r_sh["curve_dt_s"], r_sh["curve_obs"], color="#d62728", lw=1.4, linestyle=":", label="MB02_03 Ship GlobalBG (Trap)")
    for pt, lbl in [(15.6, "T1"), (31.2, "2T1"), (46.8, "3T1")]:
        ax.axvline(pt, color="#0b4f8a", linestyle="-.", alpha=0.45, lw=1.0)
        ax.text(pt, -0.20, lbl, color="#0b4f8a", ha="center", va="bottom", fontsize=7.8, fontweight="bold")
    ax.axhline(0, color="black", lw=0.7)
    ax.set_xlabel("Physical Time Lag Δt (s)")
    ax.set_ylabel("Mean Unit Cosine Similarity R(Δt)")
    ax.set_ylim(-0.23, 0.46)
    ax.legend(loc="upper right", fontsize=7.1)
    ax.grid(True, linestyle="--", alpha=0.3)
    ax.set_title("B. Time-Lag SSM: 3-Harmonic ~15.6 s Comb Beyond Markov-1", fontweight="bold")

    # Panel C: Detrended FFT Periodogram (Harmonic Comb Test)
    ax = axes[1, 0]
    ax.plot(r_mb["fft_periods_s"], r_mb["fft_power"], color="#0b4f8a", lw=2.2, marker="o", ms=4, label=f"MB02_02 Full (T={r_mb['fft_comb_M1']['peak_period_s']}s, z={r_mb['fft_comb_M1']['z']:+.1f})")
    r_h1 = ref_local["MB02_02_half1"]
    ax.plot(r_h1["fft_periods_s"], r_h1["fft_power"], color="#17becf", lw=1.7, linestyle="--", marker="s", ms=3.5, label=f"MB02_02 Half-1 (T={r_h1['fft_comb_M1']['peak_period_s']}s, z={r_h1['fft_comb_M1']['z']:+.1f})")
    ax.plot(r_m1["fft_periods_s"], r_m1["fft_power"], color="#7f7f7f", lw=1.5, label=f"SYN_markov1_bout (z={r_m1['fft_comb_M1']['z']:+.1f})")
    r_iid = ref_local["SYN_iid_syllables"]
    ax.plot(r_iid["fft_periods_s"], r_iid["fft_power"], color="#ff7f0e", lw=1.3, linestyle=":", label=f"SYN_iid_syllables (z={r_iid['fft_comb_M1']['z']:+.1f})")
    ax.set_xlabel("Oscillation Period in Detrended R(Δt) (s)")
    ax.set_ylabel("Spectral Power (a.u.)")
    ax.set_xlim(6, 36)
    ax.legend(loc="upper right", fontsize=7.5)
    ax.grid(True, linestyle="--", alpha=0.3)
    ax.set_title("C. Detrended Periodogram: ~17.3 s Comb in MB02 Full & H1", fontweight="bold")

    # Panel D: Five-in-One Beyond-Markov-1 Scorecard (Local+Tonal)
    ax = axes[1, 1]
    sc_items = [
        ("SYN_iid_syllables", "Syn i.i.d.\n(Neg)"),
        ("SYN_markov1_bout", "Syn M1\n(Neg)"),
        ("SYN_hier_song", "Syn Hier.\n(Pos)"),
        ("MB02_02_clean", "MB02 Full\n(300s)"),
        ("MB02_02_half1", "MB02 H1\n(0-150s)"),
        ("MB02_02_half2", "MB02 H2\n(150-300s)"),
        ("HI01_01_song", "HI01\n(61s)"),
    ]
    xs = np.arange(len(sc_items))
    ws = 0.25
    zr = [min(ref_local[k]["raw_timelag_M1"]["z"], 25.0) for k, _ in sc_items]
    zd = [min(ref_local[k]["detrend_timelag_M1"]["z"], 25.0) for k, _ in sc_items]
    zf = [min(ref_local[k]["fft_comb_M1"]["z"], 25.0) for k, _ in sc_items]
    ax.bar(xs - ws, zr, width=ws, color="#1f77b4", edgecolor="black", lw=0.5, label="Raw SSM Peak z (vs M1)")
    ax.bar(xs, zd, width=ws, color="#2ca02c", edgecolor="black", lw=0.5, label="Detrended SSM Peak z (vs M1)")
    ax.bar(xs + ws, zf, width=ws, color="#d62728", edgecolor="black", lw=0.5, label="FFT Comb Peak z (vs M1)")
    ax.axhline(2.58, color="crimson", linestyle="--", lw=1.0, label="z = 2.58 (p ~ 0.005)")
    ax.axhline(0, color="black", lw=0.7)
    for i, (k, _) in enumerate(sc_items):
        zv = ref_local[k]["fft_comb_M1"]["z"]
        if zv > 25:
            ax.text(i + ws, 25.4, f"{zv:.0f}", ha="center", va="bottom", fontsize=7.0, color="#a00000", fontweight="bold")
    ax.set_xticks(xs)
    ax.set_xticklabels([lbl for _, lbl in sc_items], fontsize=7.5)
    ax.set_ylabel("Beyond-Markov-1 z-score (cap 25)")
    ax.set_ylim(-2.5, 28.5)
    ax.legend(loc="upper right", fontsize=7.2)
    ax.grid(axis="y", linestyle="--", alpha=0.35)
    ax.set_title("D. Five-in-One Beyond-Markov-1 Scorecard (Local+Tonal)", fontweight="bold")

    fig.savefig(os.path.join(out_dir, "fig2_hierarchical_ssm_referee.png"), bbox_inches="tight")
    plt.close(fig)

    # ---- Figure 3: Six-Sanctuary / Two-Ocean Confounder Disentanglement ----
    fig, axes = plt.subplots(2, 2, figsize=(12.4, 8.2))
    plt.subplots_adjust(hspace=0.42, wspace=0.32)

    # Panel A: Spectral Centroid by Clip across 3 Bands (Full vs CalibSafe High vs 150-1800)
    ax = axes[0, 0]
    order_clips = [
        ("HI01_01_song", "HI01\n-64m*", "#e6550d"),
        ("PM02_01_whale", "PM02\n-34m*", "#fd8d3c"),
        ("MB02_02_clean", "MB02\n-65m†", "#3182bd"),
        ("CI02_04_song", "CI02\n-74m*", "#6baed6"),
        ("CI04_04_song", "CI04\n-152m*", "#9ecae1"),
        ("OC02_03_song", "OC02\n4kHz", "#08519c"),
        ("SB03_05_whale", "SB03'19\n-41m*", "#31a354"),
        ("SB03_09_whale", "SB03'20\n-42m*", "#74c476"),
    ]
    xc = np.arange(len(order_clips))
    wc = 0.26
    v_full = [conf_res["bands"]["Full_80_3500"]["clips"].get(k, {}).get("median_fc") or 0 for k, _, _ in order_clips]
    v_high = [conf_res["bands"]["CalibSafe_1000_3500"]["clips"].get(k, {}).get("median_fc") or 0 for k, _, _ in order_clips]
    v_comm = [conf_res["bands"]["Common_150_1800"]["clips"].get(k, {}).get("median_fc") or 0 for k, _, _ in order_clips]
    ax.bar(xc - wc, v_full, width=wc, color="#1f77b4", edgecolor="black", lw=0.5, label="80-3500 Hz (Full)")
    ax.bar(xc, v_high, width=wc, color="#d62728", edgecolor="black", lw=0.5, label="1000-3500 Hz (All-Good Band)")
    ax.bar(xc + wc, v_comm, width=wc, color="#2ca02c", edgecolor="black", lw=0.5, label="150-1800 Hz (4kHz-Common)")
    for i, vh in enumerate(v_high):
        if vh == 0 and order_clips[i][0] != "OC02_03_song":
            ax.text(i, 40, "n=0", ha="center", va="bottom", fontsize=6.8, color="#a00000", fontweight="bold")
    ax.set_xticks(xc)
    ax.set_xticklabels([lbl for _, lbl, _ in order_clips], fontsize=7.3)
    ax.set_ylabel("Median Unit Spectral Centroid (Hz)")
    ax.set_ylim(0, 2750)
    ax.legend(loc="upper right", fontsize=7.2)
    ax.grid(axis="y", linestyle="--", alpha=0.35)
    ax.set_title("A. Multi-Band Centroids (*=All-Good DQ, †=MB02 <1kHz Roll-Off)", fontweight="bold")

    # Panel B: Depth vs Spectral Centroid Scatter (Disentangling Depth vs Basin!)
    ax = axes[0, 1]
    basin_colors = {"Central_Pacific": "#e6550d", "East_Pacific": "#1f77b4", "North_Atlantic": "#2ca02c"}
    offsets = {
        "HI01_01_song": (7, 3),
        "PM02_01_whale": (-22, 8),
        "MB02_02_clean": (-8, -16),
        "CI02_04_song": (6, 7),
        "CI04_04_song": (-12, 8),
        "SB03_05_whale": (7, 5),
        "SB03_09_whale": (-20, 9),
    }
    for k, lbl, _ in order_clips:
        cinfo = conf_res["bands"]["Full_80_3500"]["clips"].get(k)
        if not cinfo or cinfo["depth_m"] is None or cinfo["median_fc"] is None:
            continue
        bc = basin_colors[cinfo["basin"]]
        mk = "o" if cinfo["dq_all_good"] else "s"
        ax.scatter(cinfo["depth_m"], cinfo["median_fc"], s=65 + 0.5 * min(cinfo["n"], 120),
                   color=bc, marker=mk, edgecolor="black", lw=0.8, zorder=4)
        tag = "SB03'19" if "05_whale" in k else ("SB03'20" if "09_whale" in k else k.split("_")[0])
        ax.annotate(tag, (cinfo["depth_m"], cinfo["median_fc"]),
                    xytext=offsets.get(k, (5, 4)), textcoords="offset points", fontsize=7.6, fontweight="bold")
    # Highlight matched depth pair HI01 vs CI02 & 2x depth pair CI02 vs CI04
    ax.annotate("", xy=(74, 769), xytext=(64, 1662), arrowprops=dict(arrowstyle="<->", color="crimson", lw=1.4))
    ax.text(71, 1220, "Depth-matched\nGood: p=1.6e-4", color="crimson", fontsize=7.5, fontweight="bold")
    ax.annotate("", xy=(151.5, 816), xytext=(74, 769), arrowprops=dict(arrowstyle="<->", color="gray", lw=1.3, ls="--"))
    ax.text(112, 690, "2x Depth (Feb 2020)\np=0.66 (n.s.)", color="#444444", fontsize=7.4, ha="center")
    for bname, bc in basin_colors.items():
        ax.scatter([], [], color=bc, s=55, edgecolor="black", label=bname.replace("_", " "))
    ax.set_xlabel("Hydrophone Sensor Depth (m)")
    ax.set_ylabel("Median Unit Spectral Centroid (80-3500 Hz, Hz)")
    ax.set_xlim(20, 170)
    ax.set_ylim(550, 1850)
    ax.legend(loc="upper right", fontsize=7.6)
    ax.grid(True, linestyle="--", alpha=0.35)
    ax.set_title("B. Depth (R²=0.003) vs Basin (R²=0.30; High-Band R²=0.42)", fontweight="bold")

    # Panel C: Bandwidth-Matched 150-1800 Hz Shared Codebook (K=8) JSD Heatmap
    ax = axes[1, 0]
    j_labels = jsd_info["labels"]
    j_mat = np.array(jsd_info["matrix"], dtype=float)
    im3 = ax.imshow(j_mat, cmap="YlOrRd", vmin=0.0, vmax=0.75)
    for i in range(len(j_labels)):
        for j in range(len(j_labels)):
            ax.text(j, i, f"{j_mat[i, j]:.2f}", ha="center", va="center", fontsize=7.2,
                    color="white" if j_mat[i, j] > 0.45 else "black")
    ax.set_xticks(range(len(j_labels)))
    ax.set_yticks(range(len(j_labels)))
    ax.set_xticklabels(j_labels, rotation=32, ha="right", fontsize=7.4)
    ax.set_yticklabels(j_labels, fontsize=7.4)
    cb3 = fig.colorbar(im3, ax=ax, fraction=0.046, pad=0.03)
    cb3.set_label("JSD (bits)")
    ax.set_title("C. Bandwidth-Matched (150-1800 Hz) Shared K=8 JSD", fontweight="bold")

    # Panel D: Mode A+ Sensitivity Grid (local_win_s x max_flatness) on MB02_02_clean
    ax = axes[1, 1]
    wins = sens_grid["windows"]
    flats = sens_grid["flatness"]
    zmat = np.array([[sens_grid["grid"][f"{w}_{fl}"]["det_z"] for fl in flats] for w in wins], dtype=float)
    im4 = ax.imshow(zmat, cmap="YlGn", vmin=0.0, vmax=6.5, aspect="auto")
    for i, wv in enumerate(wins):
        for j, flv in enumerate(flats):
            cell = sens_grid["grid"][f"{wv}_{flv}"]
            txt = f"det z={cell['det_z']:+.1f}\nFFT z={cell['fft_z']:+.1f}\n(ship={cell['ship_n']})"
            ax.text(j, i, txt, ha="center", va="center", fontsize=7.3, fontweight="bold",
                    color="white" if cell["det_z"] > 4.2 else "black")
    ax.set_xticks(range(len(flats)))
    ax.set_xticklabels([f"flat <= {fl}" for fl in flats])
    ax.set_yticks(range(len(wins)))
    ax.set_yticklabels([f"win = {wv} s" for wv in wins])
    cb4 = fig.colorbar(im4, ax=ax, fraction=0.046, pad=0.03)
    cb4.set_label("MB02_02 Detrended SSM z (vs M1)")
    ax.set_title("D. Mode A+ Robustness (MB02_02 Hierarchy & SYN_ship Units)", fontweight="bold")

    fig.savefig(os.path.join(out_dir, "fig3_confounder_disentanglement.png"), bbox_inches="tight")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default=".local-data")
    ap.add_argument("--out-dir", default=".local-data/r3_out")
    ap.add_argument("--download", action="store_true")
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    if args.download:
        download_corpus(args.data_dir)

    # 1. Load metadata JSONs & audit DATA_QUALITY
    meta_map = {}
    for dep in META_DEPS:
        p = os.path.join(args.data_dir, "meta", f"SanctSound_{dep.upper()}.json")
        if os.path.exists(p):
            raw = open(p, "rb").read()
            d = json.loads(raw.decode("utf-8"))
            dq = d.get("DATA_QUALITY", {})
            all_good = all(v.get("Quality") == "Good" for v in dq.values()) if isinstance(dq, dict) and dq else False
            dq_notes = [f"{v.get('Date Range','')}: {v.get('Frequency (Hz)','')} Hz -> {v.get('Quality','')} ({v.get('Details','')})"
                        for v in dq.values()] if isinstance(dq, dict) else []
            loc = d.get("LOCATION", {})
            meta_map[dep.upper()] = {
                "instrument": d.get("INSTRUMENT_NAME", "Unknown"),
                "bottom_depth_m": abs(float(d["BOTTOM_DEPTH"])) if d.get("BOTTOM_DEPTH") is not None else None,
                "sensor_depth_m": abs(float(d["SENSOR_DEPTH"])) if d.get("SENSOR_DEPTH") is not None else None,
                "lat": float(loc["lat"]) if loc.get("lat") else None,
                "lon": float(loc["lon"]) if loc.get("lon") else None,
                "dq_all_good": all_good,
                "dq_details": dq_notes,
                "sha256": hashlib.sha256(raw).hexdigest(),
            }

    # 2. Summarize Detection CSVs
    det_summary = {}
    for dep, obj in DET_CSVS:
        p = os.path.join(args.data_dir, "det", os.path.basename(obj))
        if not os.path.exists(p):
            continue
        raw = open(p, "rb").read()
        with open(p, encoding="utf-8-sig") as f:
            rows = list(csv.reader(f))
        vals = [float(r[1]) for r in rows[1:] if len(r) >= 2 and r[1].strip() != ""]
        dates = [r[0] for r in rows[1:] if len(r) >= 2 and r[1].strip() != ""]
        det_summary[dep] = {
            "gcs_object": obj,
            "bytes": len(raw),
            "sha256": hashlib.sha256(raw).hexdigest(),
            "start_utc": dates[0] if dates else None,
            "end_utc": dates[-1] if dates else None,
            "n_rows": len(vals),
            "mean": round(float(np.mean(vals)), 4),
            "frac_zero": round(float(np.mean([v == 0 for v in vals])), 4),
        }

    # 3. Load all real WAV clips in 80-3500 Hz
    audio_map = {}
    wav_info = {}
    for item in WAV_CORPUS:
        p = os.path.join(args.data_dir, "wav", os.path.basename(item["gcs_object"]))
        xb, info = load_wav_band(p, 80.0, 3500.0)
        audio_map[item["id"]] = xb
        md = meta_map.get(item["deployment"], {})
        wav_info[item["id"]] = {
            **item,
            **info,
            "url": GCS_BASE + item["gcs_object"],
            "sensor_depth_m": md.get("sensor_depth_m"),
            "bottom_depth_m": md.get("bottom_depth_m"),
            "instrument": md.get("instrument"),
            "dq_all_good": md.get("dq_all_good"),
        }

    # 4. Build 5 deterministic synthetic controls (calibrated to MB02_02_clean!)
    u_mb2_cal, _ = segment_units(audio_map["MB02_02_clean"], 80.0, 3500.0, use_local_bg=True, max_flatness=0.55)
    X_mb2 = StandardScaler().fit_transform(np.array([u["feat"] for u in u_mb2_cal]))
    seq_mb2_cal = KMeans(n_clusters=8, random_state=42, n_init=20).fit(X_mb2).labels_.tolist()

    rng_syn = np.random.default_rng(20260502)
    hier_seq = build_hier_seq_14s(n_target=175, seed=20260503)
    iid_seq = rng_syn.permutation(hier_seq).tolist()
    m1_seq = sample_markov1_chain(seq_mb2_cal, rng_syn, n_out=175)

    sos = signal.butter(4, [80.0, 3500.0], btype="bandpass", fs=FS_TARGET, output="sos")
    xw = signal.sosfiltfilt(sos, np.random.default_rng(20260501).standard_normal(int(300 * FS_TARGET)))
    audio_map["SYN_white_noise"] = xw / np.sqrt(np.mean(xw ** 2)) * 0.02
    audio_map["SYN_iid_syllables"] = synth_song(iid_seq, dur_s=300.0, seed=20260502, gap_range=(1.10, 1.45))
    audio_map["SYN_markov1_bout"] = synth_song(m1_seq, dur_s=300.0, seed=20260505, gap_range=(1.10, 1.45))
    audio_map["SYN_passing_ship"] = synth_passing_ship(dur_s=180.0, seed=20260504, peak_gain_db=14.0)
    audio_map["SYN_hier_song"] = synth_song(hier_seq, dur_s=300.0, seed=20260503, gap_range=(1.10, 1.45))
    audio_map["MB02_02_half1"] = audio_map["MB02_02_clean"][: int(150 * FS_TARGET)]
    audio_map["MB02_02_half2"] = audio_map["MB02_02_clean"][int(150 * FS_TARGET) :]

    # 5. Run Five-in-One Hierarchical Referee (Global-BG vs Local+Tonal)
    eval_keys = [
        "SYN_white_noise", "SYN_iid_syllables", "SYN_markov1_bout", "SYN_passing_ship", "SYN_hier_song",
        "CI05_04_ambient", "HI06_01_fishchorus", "HI06_01_shrimp",
        "MB02_03_shipmasked", "MB02_02_clean", "MB02_02_half1", "MB02_02_half2", "HI01_01_song",
    ]
    ref_global, ref_local = {}, {}
    for idx, k in enumerate(eval_keys):
        xarr = audio_map[k]
        ug, _ = segment_units(xarr, 80.0, 3500.0, use_local_bg=False, max_flatness=1.0)
        ul, _ = segment_units(xarr, 80.0, 3500.0, use_local_bg=True, local_win_s=15.0, max_flatness=0.55)
        ref_global[k] = evaluate_hierarchy_referee(ug, k, n_perm=N_PERM, seed=20260510 + idx)
        ref_local[k] = evaluate_hierarchy_referee(ul, k, n_perm=N_PERM, seed=20260610 + idx)

    # 6. 30-second Ship-Passage Time Profile (MB02_03_shipmasked vs MB02_02_clean)
    ship_profile = {}
    for cid in ["MB02_02_clean", "MB02_03_shipmasked"]:
        xarr = audio_map[cid]
        dur = len(xarr) / float(FS_TARGET)
        ug, sg = segment_units(xarr, 80.0, 3500.0, use_local_bg=False, max_flatness=1.0)
        ul, _ = segment_units(xarr, 80.0, 3500.0, use_local_bg=True, local_win_s=15.0, max_flatness=0.55)
        rows = []
        for s0 in range(0, int(dur), 30):
            s1 = s0 + 30
            m = (sg["t"] >= s0) & (sg["t"] < s1)
            fl_db = float(np.median(sg["frame_med_db"][m]))
            ng = sum(1 for u in ug if s0 <= u["t_mid"] < s1)
            nl = sum(1 for u in ul if s0 <= u["t_mid"] < s1)
            rows.append({"t_start": s0, "t_end": s1, "t_mid": 0.5 * (s0 + s1), "floor_db": round(fl_db, 2), "n_global": ng, "n_local": nl})
        ship_profile[cid] = rows

    # 7. Mode A+ Parameter Sensitivity Grid (local_win_s x max_flatness)
    sens_wins = [10, 15, 25]
    sens_flats = [0.45, 0.55, 0.65]
    sens_grid = {"windows": sens_wins, "flatness": sens_flats, "grid": {}}
    for wv in sens_wins:
        for flv in sens_flats:
            u_m, _ = segment_units(audio_map["MB02_02_clean"], 80.0, 3500.0, use_local_bg=True, local_win_s=float(wv), max_flatness=flv)
            u_s, _ = segment_units(audio_map["SYN_passing_ship"], 80.0, 3500.0, use_local_bg=True, local_win_s=float(wv), max_flatness=flv)
            u_a, _ = segment_units(audio_map["CI05_04_ambient"], 80.0, 3500.0, use_local_bg=True, local_win_s=float(wv), max_flatness=flv)
            rm = evaluate_hierarchy_referee(u_m, f"MB02_{wv}_{flv}", n_perm=250, seed=20260700 + wv)
            sens_grid["grid"][f"{wv}_{flv}"] = {
                "mb02_n": len(u_m),
                "det_z": rm["detrend_timelag_M1"]["z"] if rm["status"] == "ok" else 0.0,
                "det_p": rm["detrend_timelag_M1"]["p"] if rm["status"] == "ok" else 1.0,
                "fft_z": rm["fft_comb_M1"]["z"] if rm["status"] == "ok" else 0.0,
                "fft_period_s": rm["fft_comb_M1"]["peak_period_s"] if rm["status"] == "ok" else 0.0,
                "ship_n": len(u_s),
                "amb_n": len(u_a),
            }

    # 8. Multi-Sanctuary / Two-Ocean Confounder Disentanglement across 3 Frequency Bands
    conf_res = {"bands": {}}
    jsd_info = {}
    for band_lbl, blo, bhi in [("Full_80_3500", 80.0, 3500.0), ("CalibSafe_1000_3500", 1000.0, 3500.0), ("Common_150_1800", 150.0, 1800.0)]:
        clips_summary = {}
        unit_rows = []
        for item in WAV_CORPUS:
            if item["category"] in ("real_ambient_zero", "real_hawaii_summer_bio"):
                continue
            if item["id"] == "OC02_03_song" and bhi > 1900.0:
                continue
            p = os.path.join(args.data_dir, "wav", os.path.basename(item["gcs_object"]))
            xb, info = load_wav_band(p, blo, bhi)
            u, _ = segment_units(xb, blo, info["eff_hi_hz"], use_local_bg=True, local_win_s=15.0, max_flatness=0.55)
            md = meta_map.get(item["deployment"], {})
            clips_summary[item["id"]] = {
                "sanctuary": item["sanctuary"],
                "basin": item["basin"],
                "year": item["year"],
                "month": item["month"],
                "depth_m": md.get("sensor_depth_m"),
                "dq_all_good": md.get("dq_all_good"),
                "n": len(u),
                "rate_per_min": round(len(u) / (info["dur_s"] / 60.0), 2),
                "median_fc": round(float(np.median([x["f_cent"] for x in u])), 1) if u else None,
                "iqr_fc": round(float(np.percentile([x["f_cent"] for x in u], 75) - np.percentile([x["f_cent"] for x in u], 25)), 1) if len(u) >= 4 else None,
                "median_fp": round(float(np.median([x["f_peak"] for x in u])), 1) if u else None,
                "median_dur": round(float(np.median([x["dur"] for x in u])), 3) if u else None,
            }
            if item["id"] not in ("MB02_03_shipmasked", "OC02_02_shipwhale"):
                for x in u:
                    unit_rows.append({
                        "id": item["id"], "sanctuary": item["sanctuary"], "basin": item["basin"],
                        "depth": md.get("sensor_depth_m"), "good": md.get("dq_all_good"),
                        "year": item["year"], "fc": x["f_cent"], "log_fc": math.log2(max(x["f_cent"], 50.0)),
                        "feat": x["feat"],
                    })

        # OLS variance decomposition on units with known depth
        rec_d = [r for r in unit_rows if r["depth"] is not None]
        y = np.array([r["log_fc"] for r in rec_d])
        X_all = np.column_stack([
            np.ones(len(rec_d)),
            [1.0 if r["basin"] == "Central_Pacific" else 0.0 for r in rec_d],
            [1.0 if r["basin"] == "North_Atlantic" else 0.0 for r in rec_d],
            [r["depth"] for r in rec_d],
            [1.0 if r["good"] else 0.0 for r in rec_d],
            [1.0 if r["year"] == 2020 else 0.0 for r in rec_d],
        ])
        def r2_fn(Xm, yv):
            b, *_ = np.linalg.lstsq(Xm, yv, rcond=None)
            return float(1.0 - np.sum((yv - Xm @ b) ** 2) / (np.sum((yv - np.mean(yv)) ** 2) + 1e-12))

        r2_total = r2_fn(X_all, y)
        r2_basin = r2_fn(X_all[:, [0, 1, 2]], y)
        r2_depth = r2_fn(X_all[:, [0, 3]], y)

        # 100% Good-Only Kruskal-Wallis
        g_by_b = {}
        for r in rec_d:
            if r["good"]:
                g_by_b.setdefault(r["basin"], []).append(r["fc"])
        kw_h, kw_p = stats.kruskal(*g_by_b.values()) if len(g_by_b) >= 2 else (np.nan, np.nan)

        # Controlled pairwise Mann-Whitney U + Cliff's delta
        by_id = {}
        for r in unit_rows:
            by_id.setdefault(r["id"], []).append(r["fc"])
        pair_defs = [
            ("Depth-matched Good HI01(-64m) vs CI02(-74m)", "HI01_01_song", "CI02_04_song"),
            ("Depth-matched HI01(-64m) vs MB02_02(-64.5m)", "HI01_01_song", "MB02_02_clean"),
            ("2x Depth same-month CI02(-74m) vs CI04(-151.5m)", "CI02_04_song", "CI04_04_song"),
            ("Same-month Feb2020 PM02(-33.5m) vs CI02(-74m)", "PM02_01_whale", "CI02_04_song"),
            ("Two-ocean Good HI01 vs SB03_05(NAtl)", "HI01_01_song", "SB03_05_whale"),
            ("Two-ocean Good CI02 vs SB03_05(NAtl)", "CI02_04_song", "SB03_05_whale"),
            ("Same-site Cross-year NAtl SB03_05(19) vs SB03_09(20)", "SB03_05_whale", "SB03_09_whale"),
        ]
        pair_out = {}
        for plbl, a, b in pair_defs:
            if a in by_id and b in by_id and len(by_id[a]) >= 3 and len(by_id[b]) >= 3:
                ust, pv = stats.mannwhitneyu(by_id[a], by_id[b], alternative="two-sided")
                pair_out[plbl] = {
                    "n_a": len(by_id[a]), "med_a": round(float(np.median(by_id[a])), 1),
                    "n_b": len(by_id[b]), "med_b": round(float(np.median(by_id[b])), 1),
                    "cliff_delta": round(cliff_delta(by_id[a], by_id[b]), 3),
                    "p": float(f"{pv:.4g}"),
                }

        conf_res["bands"][band_lbl] = {
            "n_units_with_depth": len(rec_d),
            "ols_r2_total": round(r2_total, 4),
            "ols_r2_basin_only": round(r2_basin, 4),
            "ols_r2_depth_only": round(r2_depth, 4),
            "good_only_kruskal_H": round(float(kw_h), 3) if not math.isnan(kw_h) else None,
            "good_only_kruskal_p": float(f"{kw_p:.4g}") if not math.isnan(kw_p) else None,
            "good_only_medians": {k: {"n": len(v), "median_fc": round(float(np.median(v)), 1)} for k, v in sorted(g_by_b.items())},
            "controlled_pairs": pair_out,
            "clips": clips_summary,
        }

        # Shared K=8 codebook JSD in 150-1800 Hz (fairly includes 4kHz OC02_03!)
        if band_lbl == "Common_150_1800":
            c_order = ["HI01_01_song", "PM02_01_whale", "MB02_02_clean", "CI02_04_song", "CI04_04_song", "OC02_03_song", "SB03_05_whale", "SB03_09_whale"]
            short_lbl = ["HI01", "PM02", "MB02", "CI02", "CI04", "OC02", "SB03'19", "SB03'20"]
            sub_rows = [r for r in unit_rows if r["id"] in c_order]
            X_sh = StandardScaler().fit_transform(np.array([r["feat"] for r in sub_rows]))
            labs = KMeans(n_clusters=8, random_state=42, n_init=20).fit_predict(X_sh)
            # Contingency table & permutation chi2
            dists = {}
            ctab = []
            for cid in c_order:
                c_labs = [int(l) for r, l in zip(sub_rows, labs) if r["id"] == cid]
                cnt = np.array([c_labs.count(k) for k in range(8)], dtype=float)
                ctab.append(cnt)
                dists[cid] = (cnt + 0.1) / (np.sum(cnt) + 0.8)  # tiny Laplace smoothing for JSD
            ctab_arr = np.array(ctab)
            chi2_obs, chi2_p, chi2_dof, _ = stats.chi2_contingency(ctab_arr)
            # 2000 label-shuffle permutation test
            rng_j = np.random.default_rng(20260801)
            cid_arr = np.array([r["id"] for r in sub_rows])
            perm_chi2 = 0
            for _ in range(2000):
                sh_id = rng_j.permutation(cid_arr)
                ptab = np.array([[int(np.sum((sh_id == cid) & (labs == k))) for k in range(8)] for cid in c_order], dtype=float)
                c2p, _, _, _ = stats.chi2_contingency(ptab)
                if c2p >= chi2_obs:
                    perm_chi2 += 1
            jmat = np.zeros((len(c_order), len(c_order)))
            for i, ci in enumerate(c_order):
                for j, cj in enumerate(c_order):
                    # scipy jensenshannon returns sqrt(JSD) in base e if base=None; use base=2 and square it -> JSD in bits!
                    d = float(jensenshannon(dists[ci], dists[cj], base=2.0))
                    jmat[i, j] = round(d * d, 4)
            jsd_info = {
                "band": "150-1800 Hz (4kHz-matched)",
                "n_units": len(sub_rows),
                "labels": short_lbl,
                "ids": c_order,
                "chi2": round(float(chi2_obs), 2),
                "dof": int(chi2_dof),
                "chi2_p": float(f"{chi2_p:.4g}"),
                "perm_p_2000": round((perm_chi2 + 1) / 2001.0, 4),
                "matrix": jmat.tolist(),
            }

    # 9. Generate publication figures BEFORE stripping internal arrays
    make_figures(args.out_dir, audio_map, meta_map, ref_global, ref_local, ship_profile, conf_res, sens_grid, jsd_info)

    # Strip heavy private arrays before saving results.json
    def clean_dict(d):
        return {k: {kk: vv for kk, vv in v.items() if not kk.startswith("_")} for k, v in d.items()}

    results = {
        "pipeline_version": "round3_v1",
        "params": {"fs_target": FS_TARGET, "nperseg": NPERSEG, "noverlap": NOVERLAP, "n_perm": N_PERM,
                   "mode_a_plus": {"snr_thresh_db": 12.0, "local_win_s": 15.0, "max_flatness": 0.55}},
        "wav_corpus": wav_info,
        "deployment_metadata_audit": meta_map,
        "detection_csv_summary": det_summary,
        "ship_passage_30s_profile": ship_profile,
        "referee_mode_a_global": clean_dict(ref_global),
        "referee_mode_a_plus_local_tonal": clean_dict(ref_local),
        "sensitivity_grid_mode_a_plus": sens_grid,
        "confounder_disentanglement": conf_res,
        "shared_codebook_jsd_150_1800": jsd_info,
    }
    with open(os.path.join(args.out_dir, "results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2, ensure_ascii=False)

    # Save flat CSV tables
    with open(os.path.join(args.out_dir, "hierarchy_referee_summary.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["mode", "stream", "n_units", "status", "med_flatness", "med_fc_hz", "dH2_iid", "zH2_iid",
                    "slope_per_10s", "raw_peak_t", "raw_z_M1", "raw_p_M1", "det_peak_t", "det_z_M1", "det_p_M1",
                    "fft_period_s", "fft_z_M1", "fft_p_M1", "ulag_best", "ulag_z_M1", "foote_z_M1"])
        for mlbl, rdict in [("GlobalBG", ref_global), ("LocalTonal", ref_local)]:
            for k in eval_keys:
                r = rdict[k]
                if r["status"] != "ok":
                    w.writerow([mlbl, k, r["n"], r["status"]] + [""] * 17)
                else:
                    w.writerow([
                        mlbl, k, r["n"], r["status"], r["median_flatness"], r["median_f_cent"],
                        r["H2_iid"]["delta"], r["H2_iid"]["z"], r["ssm_slope_per_10s"],
                        r["raw_timelag_M1"]["peak_t_s"], r["raw_timelag_M1"]["z"], r["raw_timelag_M1"]["p"],
                        r["detrend_timelag_M1"]["peak_t_s"], r["detrend_timelag_M1"]["z"], r["detrend_timelag_M1"]["p"],
                        r["fft_comb_M1"]["peak_period_s"], r["fft_comb_M1"]["z"], r["fft_comb_M1"]["p"],
                        r["unitlag_ssm_M1"]["peak_lag"], r["unitlag_ssm_M1"]["z"],
                        r.get("foote_theme_novelty_M1", {}).get("z", ""),
                    ])

    with open(os.path.join(args.out_dir, "confounder_bands_summary.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["band", "clip_id", "sanctuary", "basin", "year", "month", "sensor_depth_m", "dq_all_good",
                    "n_units", "rate_per_min", "median_fc_hz", "iqr_fc_hz", "median_fp_hz", "median_dur_s"])
        for blbl, bdata in conf_res["bands"].items():
            for cid, cd in bdata["clips"].items():
                w.writerow([blbl, cid, cd["sanctuary"], cd["basin"], cd["year"], cd["month"],
                            cd["depth_m"], cd["dq_all_good"], cd["n"], cd["rate_per_min"],
                            cd["median_fc"], cd["iqr_fc"], cd["median_fp"], cd["median_dur"]])

    # Print compact console summary
    print("=== ROUND 3 FINAL REFEREE SUMMARY (N_PERM=500) ===")
    for mlbl, rdict in [("ModeA_GlobalBG", ref_global), ("ModeA+_LocalTonal", ref_local)]:
        print(f"\n--- {mlbl} ---")
        for k in eval_keys:
            r = rdict[k]
            if r["status"] != "ok":
                print(f"  {k:20s} | n={r['n']:3d} | {r['status']}")
            else:
                fn = r.get("foote_theme_novelty_M1", {})
                fstr = f" | foote z={fn['z']:+.2f}(p={fn['p']:.3f})" if fn else ""
                print(f"  {k:20s} | n={r['n']:3d} | flat={r['median_flatness']:.2f} | dH2={r['H2_iid']['delta']:+.3f}(z={r['H2_iid']['z']:+5.1f}) | slp={r['ssm_slope_per_10s']:+.3f} | raw@{r['raw_timelag_M1']['peak_t_s']:4.0f}s z={r['raw_timelag_M1']['z']:+5.2f} | det@{r['detrend_timelag_M1']['peak_t_s']:4.0f}s z={r['detrend_timelag_M1']['z']:+5.2f}(p={r['detrend_timelag_M1']['p']:.3f}) | FFT T={r['fft_comb_M1']['peak_period_s']:4.1f}s z={r['fft_comb_M1']['z']:+5.2f}(p={r['fft_comb_M1']['p']:.3f}){fstr}")

    print("\n=== SHARED CODEBOOK JSD (150-1800 Hz) ===")
    print(f"chi2={jsd_info['chi2']}, dof={jsd_info['dof']}, p={jsd_info['chi2_p']}, perm_p={jsd_info['perm_p_2000']}")
    print("\n=== OUTPUT FILE SIZES ===")
    tot = 0
    for fn in sorted(os.listdir(args.out_dir)):
        sz = os.path.getsize(os.path.join(args.out_dir, fn))
        tot += sz
        print(f"  {sz/1024:7.1f} KB | {fn}")
    print(f"  TOTAL OUT: {tot/1024:.1f} KB ({tot/1e6:.3f} MB)")


if __name__ == "__main__":
    main()
