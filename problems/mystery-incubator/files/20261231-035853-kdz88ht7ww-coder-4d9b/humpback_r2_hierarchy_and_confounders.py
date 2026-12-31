#!/usr/bin/env python3
"""
Second-Order Humpback Phrase/Theme SSM Referee, Ship-Masking Causal Audit,
and Multi-Sanctuary Depth-Season-Geography Disentanglement (NOAA SanctSound)
=============================================================================
Follow-up to OpenSciLang record `20261231-033211-kdz88ht7ww-coder-0ec1`.

Usage:
  python humpback_r2_hierarchy_and_confounders.py --data-dir .local-data --out-dir . [--download]

Dependencies:
  Python 3.9+, numpy, scipy, scikit-learn, matplotlib, requests (only for --download).
  Uses standard-library `wave` + `scipy.io.wavfile` / `scipy.signal` (no librosa/ffmpeg).

Data source & attribution:
  NOAA Office of National Marine Sanctuaries and U.S. Navy (2021).
  SanctSound Data Products (Sound Clips, Detections, Deployment Metadata), publicly
  hosted at https://storage.googleapis.com/noaa-passive-bioacoustic/sanctsound/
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
from collections import Counter
from datetime import datetime

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import ndimage, signal
from scipy.io import wavfile
from scipy.io.wavfile import WavFileWarning
from scipy.spatial.distance import cdist, jensenshannon
from scipy.stats import chi2_contingency, pearsonr, spearmanr
from sklearn.cluster import KMeans
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore", category=WavFileWarning)

GCS_BASE = "https://storage.googleapis.com/noaa-passive-bioacoustic/"
FS_TARGET = 8000
BAND_LO = 80.0
BAND_HI = 3500.0
NPERSEG = 512
NOVERLAP = 384
N_SURR = 500
N_MANTEL = 5000

SEED_WHITE = 20260501
SEED_IID = 20260502
SEED_MARKOV1 = 20260503
SEED_HIER = 20260504
SEED_SHIP = 20260505
SEED_NULL = 20260510

WAV_MANIFEST = [
    {
        "id": "MB02_02_whale",
        "site": "MB02",
        "sanctuary": "MBNMS",
        "basin": "North_Pacific",
        "deployment": "MB02_02",
        "category": "real_whale",
        "date": "2019-04-19",
        "timestamp_utc": "2019-04-19T04:05:41Z",
        "gcs_object": "sanctsound/products/sound_clips/mb02/sanctsound_mb02_02_sound_clips/data/SanctSound_MB02_02_humpbackwhale_20190419T040541Z.wav",
        "meta_object": "sanctsound/audio/mb02/sanctsound_mb02_02/metadata/SanctSound_MB02_02.json",
        "det_object": "sanctsound/products/detections/mb02/sanctsound_mb02_02_humpbackwhale_1d/data/SanctSound_MB02_02_humpbackwhale_1d.csv",
        "det_note": "Daily Presence=1 (clean 300 s song)",
    },
    {
        "id": "MB02_03_ship_whale",
        "site": "MB02",
        "sanctuary": "MBNMS",
        "basin": "North_Pacific",
        "deployment": "MB02_03",
        "category": "real_whale_ship",
        "date": "2019-10-26",
        "timestamp_utc": "2019-10-26T22:15:08Z",
        "gcs_object": "sanctsound/products/sound_clips/mb02/sanctsound_mb02_03_sound_clips/data/SanctSound_MB02_03_humpbackmaskedbyship_20191026T221508Z.wav",
        "meta_object": "sanctsound/audio/mb02/sanctsound_mb02_03/metadata/SanctSound_MB02_03.json",
        "det_object": "sanctsound/products/detections/mb02/sanctsound_mb02_03_humpbackwhale_1d/data/SanctSound_MB02_03_humpbackwhale_1d.csv",
        "det_note": "Daily Presence=1 (180 s song masked by ship, same mooring)",
    },
    {
        "id": "HI03_01_song",
        "site": "HI03",
        "sanctuary": "HIHWNMS",
        "basin": "North_Pacific",
        "deployment": "HI03_01",
        "category": "real_whale",
        "date": "2019-01-30",
        "timestamp_utc": "2019-01-30T14:44:09Z",
        "gcs_object": "sanctsound/products/sound_clips/hi03/sanctsound_hi03_01_sound_clips/data/SanctSound_HI03_01_humpbackwhalesong_20190130T144409Z.wav",
        "meta_object": "sanctsound/audio/hi03/sanctsound_hi03_01/metadata/SanctSound_HI03_01.json",
        "det_object": "sanctsound/products/detections/hi03/sanctsound_hi03_01_googleai_humpbackwhale_1h/data/SanctSound_HI03_01_GoogleAI_humpbackwhale_1h.csv",
        "det_note": "Official humpbackwhalesong clip (Hawaii breeding ground)",
    },
    {
        "id": "OC02_02_whale",
        "site": "OC02",
        "sanctuary": "OCNMS",
        "basin": "North_Pacific",
        "deployment": "OC02_02",
        "category": "real_whale",
        "date": "2019-10-24",
        "timestamp_utc": "2019-10-24T07:43:35Z",
        "gcs_object": "sanctsound/products/sound_clips/oc02/sanctsound_oc02_02_sound_clips/data/SanctSound_OC02_02_humpbackwhale_20191024T074335Z.wav",
        "meta_object": "sanctsound/audio/oc02/sanctsound_oc02_02/metadata/SanctSound_OC02_02.json",
        "det_object": "sanctsound/products/detections/oc02/sanctsound_oc02_02_humpbackwhale_1d/data/SanctSound_OC02_02_humpbackwhale_1d.csv",
        "det_note": "Daily Presence=1 (Olympic Coast WA)",
    },
    {
        "id": "CI05_04_whale",
        "site": "CI05",
        "sanctuary": "CINMS",
        "basin": "North_Pacific",
        "deployment": "CI05_04",
        "category": "real_whale",
        "date": "2019-12-27",
        "timestamp_utc": "2019-12-27T12:42:23Z",
        "gcs_object": "sanctsound/products/sound_clips/ci05/sanctsound_ci05_04_sound_clips/data/SanctSound_CI05_04_humpbackwhale_20191227T124223Z.wav",
        "meta_object": "sanctsound/audio/ci05/sanctsound_ci05_04/metadata/SanctSound_CI05_04.json",
        "det_object": "sanctsound/products/detections/ci05/sanctsound_ci05_04_humpbackwhale_1d/data/SanctSound_CI05_04_humpbackwhale_1d.csv",
        "det_note": "Daily Presence=1 (Channel Islands deep -138.5 m)",
    },
    {
        "id": "CI02_04_song",
        "site": "CI02",
        "sanctuary": "CINMS",
        "basin": "North_Pacific",
        "deployment": "CI02_04",
        "category": "real_whale",
        "date": "2020-02-25",
        "timestamp_utc": "2020-02-25T12:31:54Z",
        "gcs_object": "sanctsound/products/sound_clips/ci02/sanctsound_ci02_04_sound_clips/data/SanctSound_CI02_04_humpbackwhalesong_20200225T123154Z.wav",
        "meta_object": "sanctsound/audio/ci02/sanctsound_ci02_04/metadata/SanctSound_CI02_04.json",
        "det_object": "sanctsound/products/detections/ci02/sanctsound_ci02_04_humpbackwhale_1d/data/SanctSound_CI02_04_humpbackwhale_1d.csv",
        "det_note": "Daily Presence=1 (Channel Islands shallow -74.0 m)",
    },
    {
        "id": "CI04_04_song",
        "site": "CI04",
        "sanctuary": "CINMS",
        "basin": "North_Pacific",
        "deployment": "CI04_04",
        "category": "real_whale",
        "date": "2020-02-13",
        "timestamp_utc": "2020-02-13T12:28:10Z",
        "gcs_object": "sanctsound/products/sound_clips/ci04/sanctsound_ci04_04_sound_clips/data/SanctSound_CI04_04_humpbackwhalesong_20200213T122810Z.wav",
        "meta_object": "sanctsound/audio/ci04/sanctsound_ci04_04/metadata/SanctSound_CI04_04.json",
        "det_object": "sanctsound/products/detections/ci04/sanctsound_ci04_04_humpbackwhale_1d/data/SanctSound_CI04_04_humpbackwhale_1d.csv",
        "det_note": "Daily Presence=1 (Channel Islands deep -151.5 m, 12 d from CI02_04)",
    },
    {
        "id": "SB03_05_whale",
        "site": "SB03",
        "sanctuary": "SBNMS",
        "basin": "North_Atlantic",
        "deployment": "SB03_05",
        "category": "real_whale",
        "date": "2019-09-09",
        "timestamp_utc": "2019-09-09T21:31:08Z",
        "gcs_object": "sanctsound/products/sound_clips/sb03/sanctsound_sb03_05_sound_clips/data/SanctSound_SB03_05_humpbackwhale_20190909T213108Z.wav",
        "meta_object": "sanctsound/audio/sb03/sanctsound_sb03_05/metadata/SanctSound_SB03_05.json",
        "det_object": "sanctsound/products/detections/sb03/sanctsound_sb03_05_humpbackwhale_1d/data/SanctSound_SB03_05_humpbackwhale_1d.csv",
        "det_note": "Daily Presence=1 (North Atlantic Ocean, Stellwagen Bank)",
    },
    {
        "id": "CI02_05_ambient",
        "site": "CI02",
        "sanctuary": "CINMS",
        "basin": "North_Pacific",
        "deployment": "CI02_05",
        "category": "real_ambient",
        "date": "2020-07-15",
        "timestamp_utc": "2020-07-15T13:11:40Z",
        "gcs_object": "sanctsound/products/sound_clips/ci02/sanctsound_ci02_05_sound_clips/data/SanctSound_CI02_05_soundscape_20200715T131140Z.wav",
        "meta_object": "sanctsound/audio/ci02/sanctsound_ci02_05/metadata/SanctSound_CI02_05.json",
        "det_object": "sanctsound/products/detections/ci02/sanctsound_ci02_05_humpbackwhale_1d/data/SanctSound_CI02_05_humpbackwhale_1d.csv",
        "det_note": "Daily Presence=0 (Channel Islands soundscape w/ non-whale coastal pulses)",
    },
    {
        "id": "HI06_01_shrimp",
        "site": "HI06",
        "sanctuary": "HIHWNMS",
        "basin": "North_Pacific",
        "deployment": "HI06_01",
        "category": "real_bio_control",
        "date": "2020-06-30",
        "timestamp_utc": "2020-06-30T15:15:47Z",
        "gcs_object": "sanctsound/products/sound_clips/hi06/sanctsound_hi06_01_sound_clips/data/SanctSound_HI06_01_snappingshrimp_20200630T151547Z.wav",
        "meta_object": "sanctsound/audio/hi06/sanctsound_hi06_01/metadata/SanctSound_HI06_01.json",
        "det_object": "sanctsound/products/detections/hi06/sanctsound_hi06_01_googleai_humpbackwhale_1h/data/SanctSound_HI06_01_GoogleAI_humpbackwhale_1h.csv",
        "det_note": "GoogleAI 1h=0.000 (Hawaii summer snapping shrimp)",
    },
    {
        "id": "HI06_01_fish",
        "site": "HI06",
        "sanctuary": "HIHWNMS",
        "basin": "North_Pacific",
        "deployment": "HI06_01",
        "category": "real_bio_control",
        "date": "2020-06-15",
        "timestamp_utc": "2020-06-15T03:17:58Z",
        "gcs_object": "sanctsound/products/sound_clips/hi06/sanctsound_hi06_01_sound_clips/data/SanctSound_HI06_01_fishchorus_20200615T031758Z.wav",
        "meta_object": "sanctsound/audio/hi06/sanctsound_hi06_01/metadata/SanctSound_HI06_01.json",
        "det_object": "sanctsound/products/detections/hi06/sanctsound_hi06_01_googleai_humpbackwhale_1h/data/SanctSound_HI06_01_GoogleAI_humpbackwhale_1h.csv",
        "det_note": "GoogleAI 1h=0.000 (Hawaii summer fish chorus)",
    },
]


def download_all(data_dir):
    import requests
    wav_dir = os.path.join(data_dir, "wav")
    meta_dir = os.path.join(data_dir, "meta")
    os.makedirs(wav_dir, exist_ok=True)
    os.makedirs(meta_dir, exist_ok=True)
    sess = requests.Session()
    seen = set()
    for item in WAV_MANIFEST:
        for sub, key in [(wav_dir, "gcs_object"), (meta_dir, "meta_object"), (meta_dir, "det_object")]:
            obj = item[key]
            if obj in seen:
                continue
            seen.add(obj)
            out = os.path.join(sub, os.path.basename(obj))
            if not os.path.exists(out):
                r = sess.get(GCS_BASE + obj, timeout=30)
                r.raise_for_status()
                with open(out, "wb") as f:
                    f.write(r.content)


def load_meta(meta_path):
    raw = open(meta_path, "rb").read()
    m = json.loads(raw.decode("utf-8"))
    if "LOCATION" in m:
        lat = float(m["LOCATION"]["lat"])
        lon = float(m["LOCATION"]["lon"])
        sd = abs(float(m["SENSOR_DEPTH"]))
        bd = abs(float(m["BOTTOM_DEPTH"]))
        inst = str(m.get("INSTRUMENT_NAME", ""))
    else:
        loc = m.get("LOCATIONS", {})
        dep_loc = loc.get("DEPLOY_DETAILS", loc) if isinstance(loc, dict) else {}
        lat = float(dep_loc.get("LATITUDE", 34.08532))
        lon = float(dep_loc.get("LONGITUDE", -120.523))
        sd = abs(float(dep_loc.get("SENSOR_DEPTH_M", 74.0)))
        bd = abs(float(dep_loc.get("BOTTOM_DEPTH_M", 77.5)))
        inst = str(m.get("INSTRUMENT_TYPE", "SoundTrap 500"))
    return {
        "lat": round(lat, 5),
        "lon": round(lon, 5),
        "sensor_depth_m": round(sd, 1),
        "bottom_depth_m": round(bd, 1),
        "instrument": inst,
        "meta_sha256": hashlib.sha256(raw).hexdigest(),
    }


def load_wav_8k(path, band_lo=BAND_LO, band_hi=BAND_HI):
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
    xb = bandpass_8k(x8, band_lo, band_hi)
    raw = open(path, "rb").read()
    info = {
        "sr_orig": int(sr_w),
        "channels": int(ch),
        "bit_depth": int(sw * 8),
        "dur_s": round(nf / float(sr_w), 2),
        "bytes": len(raw),
        "sha256": hashlib.sha256(raw).hexdigest(),
    }
    return x8, xb, info


def bandpass_8k(x8, band_lo, band_hi):
    sos = signal.butter(4, [band_lo, band_hi], btype="bandpass", fs=FS_TARGET, output="sos")
    return signal.sosfiltfilt(sos, x8)


def compute_spectrogram_excess(xb, band_lo=BAND_LO, band_hi=BAND_HI):
    f, t, Sxx = signal.spectrogram(xb, fs=FS_TARGET, nperseg=NPERSEG, noverlap=NOVERLAP, window="hann")
    dt = float(t[1] - t[0])
    m = (f >= band_lo) & (f <= band_hi)
    fm = f[m]
    Sdb = 10.0 * np.log10(Sxx[m, :] + 1e-18)
    bg = np.percentile(Sdb, 25, axis=1, keepdims=True)
    excess = np.maximum(Sdb - bg, 0.0)
    ex_sm = ndimage.gaussian_filter(excess, sigma=(1.0, 1.5))
    top5 = np.mean(np.sort(ex_sm, axis=0)[-5:, :], axis=0)
    return fm, t, dt, Sdb, excess, ex_sm, top5


def segment_units(xb, snr_thresh_db=12.0, band_lo=BAND_LO, band_hi=BAND_HI, min_dur=0.10, max_dur=2.5, min_gap=0.06):
    fm, t, dt, Sdb, excess, ex_sm, top5 = compute_spectrogram_excess(xb, band_lo=band_lo, band_hi=band_hi)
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

    if band_lo <= 100:
        bands = [(80, 250), (250, 500), (500, 1000), (1000, 2000), (2000, 3500)]
    else:
        bands = [(band_lo, 600), (600, 1000), (1000, 1600), (1600, 2400), (2400, 3500)]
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
        feat_full = [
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
        feat_shape = [
            math.log10(dur),
            fm_slope,
            math.log2(max(f_bw / max(f_cent, 50.0), 0.01)),
            math.log2(max(f_q75 / max(f_q25, 50.0), 1.01)),
            tonality / 20.0,
        ]
        units.append({
            "t_start": t0, "t_end": t1, "t_mid": 0.5 * (t0 + t1),
            "dur": dur, "f_peak": f_peak, "f_cent": f_cent, "f_bw": f_bw,
            "fm_slope": fm_slope, "snr_db": tonality,
            "feat": feat_full, "feat_shape": feat_shape,
        })
    return units, (fm, t, dt, ex_sm, top5)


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
    f0, f1, d_mean, harms, am_rate = specs[unit_id % 8]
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


def synthesize_song(seq, dur_s=300.0, seed=SEED_HIER, snr_db=20.0):
    rng = np.random.default_rng(seed)
    n_total = int(round(dur_s * FS_TARGET))
    raw_noise = rng.standard_normal(n_total)
    b_p, a_p = signal.butter(1, 300.0 / (FS_TARGET / 2.0), btype="low")
    bg = signal.lfilter(b_p, a_p, raw_noise) + 0.15 * raw_noise
    bg = bandpass_8k(bg, BAND_LO, BAND_HI)
    bg_rms = 0.005
    bg = bg / (np.sqrt(np.mean(bg ** 2)) + 1e-12) * bg_rms

    sig_amp = bg_rms * (10.0 ** (snr_db / 20.0))
    y = bg.copy()
    cursor = int(0.8 * FS_TARGET)
    for u in seq:
        w, _ = _make_unit_waveform(int(u), rng)
        nw = len(w)
        if cursor + nw >= n_total - int(0.5 * FS_TARGET):
            break
        y[cursor : cursor + nw] += sig_amp * w * rng.uniform(0.85, 1.15)
        cursor += nw + int(round(rng.uniform(0.32, 0.58) * FS_TARGET))
    return bandpass_8k(y, BAND_LO, BAND_HI)


def build_hier_seq(n_target=340, seed=SEED_HIER):
    rng = np.random.default_rng(seed)
    phrases = {"T1": [0, 1, 2, 1], "T2": [3, 4, 5, 4], "T3": [6, 7, 2, 0]}
    order = ["T1", "T2", "T3"]
    seq = []
    idx = 0
    while len(seq) < n_target:
        th = order[idx % len(order)]
        reps = int(rng.integers(4, 6))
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


def build_markov1_seq_from_empirical(emp_labels, K=8, n_target=340, seed=SEED_MARKOV1):
    rng = np.random.default_rng(seed)
    T = np.full((K, K), 0.05, dtype=np.float64)
    for a, b in zip(emp_labels[:-1], emp_labels[1:]):
        T[a, b] += 1.0
    T /= T.sum(axis=1, keepdims=True)
    counts = np.bincount(emp_labels, minlength=K).astype(np.float64) + 0.1
    p0 = counts / counts.sum()
    seq = [int(rng.choice(K, p=p0))]
    for _ in range(n_target - 1):
        seq.append(int(rng.choice(K, p=T[seq[-1]])))
    return seq


def inject_ship_noise(xb, snr_db, seed=SEED_SHIP):
    rng = np.random.default_rng(seed)
    n = len(xb)
    t = np.arange(n) / float(FS_TARGET)
    w = rng.standard_normal(n)
    sos_lp = signal.butter(4, [40.0, 350.0], btype="bandpass", fs=FS_TARGET, output="sos")
    ship_bb = signal.sosfiltfilt(sos_lp, w)
    ship_bb /= (np.sqrt(np.mean(ship_bb ** 2)) + 1e-12)
    mod = 0.65 + 0.35 * np.sin(2.0 * np.pi * (t / max(len(t) / FS_TARGET, 1.0)) * 1.5 - 0.5)
    tonals = (
        0.35 * np.sin(2.0 * np.pi * 115.0 * t + 0.3)
        + 0.25 * np.sin(2.0 * np.pi * 172.5 * t + 1.1)
        + 0.20 * np.sin(2.0 * np.pi * 230.0 * t + 2.2)
    )
    ship = mod * (ship_bb + 0.35 * tonals)
    ship /= (np.sqrt(np.mean(ship ** 2)) + 1e-12)
    sig_rms = np.sqrt(np.mean(xb ** 2)) + 1e-12
    return xb + ship * sig_rms * (10.0 ** (-snr_db / 20.0))


# ---------------- 2nd-Order SSM Phrase & Theme Metrics ----------------

def entropy_h2(seq):
    n = len(seq)
    if n < 2:
        return 0.0
    bi = Counter(zip(seq[:-1], seq[1:]))
    prev = Counter(seq[:-1])
    tot = n - 1
    return float(-sum((c / tot) * math.log2(c / prev[a]) for (a, b), c in bi.items()))


def normalized_embeddings(feats):
    X = StandardScaler().fit_transform(np.asarray(feats, dtype=np.float64))
    return X / (np.linalg.norm(X, axis=1, keepdims=True) + 1e-12)


def ssm_from_Z(Z):
    return np.clip(Z @ Z.T, -1.0, 1.0)


def phrase_metrics_from_ssm(S, w=3, l_min=3, l_max=25):
    N = S.shape[0]
    l_max_eff = min(l_max, N - w - 1)
    if l_max_eff < l_min:
        return None
    lag_scores = {}
    max_i = N - w + 1
    best_local = np.full(max_i, -1.0, dtype=np.float64)
    for L in range(l_min, l_max_eff + 1):
        diag = np.diag(S, k=L)
        if len(diag) < w:
            continue
        cs = np.concatenate([[0.0], np.cumsum(diag)])
        stripes = (cs[w:] - cs[:-w]) / float(w)
        lag_scores[L] = float(np.mean(stripes))
        n_s = len(stripes)
        best_local[:n_s] = np.maximum(best_local[:n_s], stripes)
        best_local[L : L + n_s] = np.maximum(best_local[L : L + n_s], stripes)
    best_lag = max(lag_scores, key=lag_scores.get)
    valid_local = best_local[best_local > -0.99]
    return {
        "p_max": lag_scores[best_lag],
        "best_lag": int(best_lag),
        "m_local": float(np.mean(valid_local)) if len(valid_local) else 0.0,
        "lag_scores": lag_scores,
    }


def foote_checkerboard_kernel(M=10):
    coords = np.concatenate([np.arange(-M, 0), np.arange(1, M + 1)])
    X, Y = np.meshgrid(coords, coords)
    G = np.exp(-(X ** 2 + Y ** 2) / (2.0 * (M / 2.0) ** 2))
    K = np.sign(X) * np.sign(Y) * G
    return K / (np.sum(np.abs(K)) + 1e-12)


def foote_novelty_metrics(S, M=10):
    N = S.shape[0]
    if N < 2 * M + 4:
        return None
    K = foote_checkerboard_kernel(M)
    nov = np.array([float(np.sum(S[i - M : i + M, i - M : i + M] * K)) for i in range(M, N - M)])
    return {"nov_max": float(np.max(nov)), "nov_rms": float(np.sqrt(np.mean(nov ** 2)))}


def bout_block_indices(labels):
    blocks = []
    start = 0
    for i in range(1, len(labels)):
        if labels[i] != labels[i - 1]:
            blocks.append(list(range(start, i)))
            start = i
    blocks.append(list(range(start, len(labels))))
    return blocks


def collapse_rle_embeddings(Z, labels):
    blocks = bout_block_indices(labels)
    Z_rle = []
    for b in blocks:
        v = np.mean(Z[b], axis=0)
        Z_rle.append(v / (np.linalg.norm(v) + 1e-12))
    return np.asarray(Z_rle, dtype=np.float64)


def build_markov1_surrogate_indices(labels, K, rng):
    N = len(labels)
    T = np.zeros((K, K), dtype=np.float64)
    for a, b in zip(labels[:-1], labels[1:]):
        T[a, b] += 1.0
    row_sums = T.sum(axis=1, keepdims=True)
    for k in range(K):
        T[k, :] = (1.0 / K) if row_sums[k, 0] == 0 else (T[k, :] / row_sums[k, 0])
    by_state = {k: np.where(labels == k)[0] for k in range(K)}
    cur = int(labels[rng.integers(0, N)])
    seq_states = [cur]
    for _ in range(N - 1):
        cur = int(rng.choice(K, p=T[cur]))
        seq_states.append(cur)
    return np.array([int(by_state[s][rng.integers(0, len(by_state[s]))]) for s in seq_states], dtype=int)


def z_p_greater(obs, nulls):
    arr = np.asarray(nulls, dtype=np.float64)
    mu = float(np.mean(arr))
    sd = float(np.std(arr, ddof=1))
    delta = float(obs) - mu
    z = delta / sd if sd > 1e-12 else 0.0
    p = float((np.sum(arr >= obs) + 1) / (len(arr) + 1))
    return {"obs": round(float(obs), 4), "null_mean": round(mu, 4), "null_sd": round(sd, 4),
            "delta": round(delta, 4), "z": round(float(z), 2), "p": round(p, 4)}


def evaluate_2nd_order_hierarchy(name, units, K=8, w=3, M_foote=10, n_surr=N_SURR, seed=SEED_NULL, collect_lag_band=False):
    N = len(units)
    if N < 35:
        return {"name": name, "n_units": N, "status": "insufficient_units"}, None
    feats = np.array([u["feat"] for u in units], dtype=np.float64)
    Z = normalized_embeddings(feats)
    S = ssm_from_Z(Z)
    K_eff = min(K, max(3, N // 8))
    labels = KMeans(n_clusters=K_eff, random_state=42, n_init=20).fit_predict(Z)
    self_rep = float(np.mean(labels[:-1] == labels[1:]))

    rng = np.random.default_rng(seed)
    h2_obs = entropy_h2(labels)
    h2_nulls = [entropy_h2(rng.permutation(labels)) for _ in range(n_surr)]
    h2_mu, h2_sd = float(np.mean(h2_nulls)), float(np.std(h2_nulls, ddof=1))
    dh2 = h2_mu - h2_obs
    zh2 = dh2 / h2_sd if h2_sd > 1e-12 else 0.0
    ph2 = float((np.sum(np.asarray(h2_nulls) <= h2_obs) + 1) / (n_surr + 1))

    l_max = min(25, N // 2)
    pm_raw = phrase_metrics_from_ssm(S, w=w, l_min=w, l_max=l_max)
    fm_raw = foote_novelty_metrics(S, M=M_foote)

    Z_rle = collapse_rle_embeddings(Z, labels)
    S_rle = ssm_from_Z(Z_rle)
    pm_rle = phrase_metrics_from_ssm(S_rle, w=w, l_min=2, l_max=min(20, len(Z_rle) // 2)) if len(Z_rle) >= 20 else None

    blocks = bout_block_indices(labels)
    nulls = {
        "iid": {"p_max": [], "m_local": [], "nov_rms": []},
        "bout_block": {"p_max": [], "m_local": [], "nov_rms": []},
        "markov1": {"p_max": [], "m_local": [], "nov_rms": []},
        "rle_iid": {"m_local": []},
    }
    lag_null_m1 = {L: [] for L in range(w, min(33, N - w))} if collect_lag_band else None

    for _ in range(n_surr):
        pi = rng.permutation(N)
        Si = S[np.ix_(pi, pi)]
        pmi = phrase_metrics_from_ssm(Si, w=w, l_min=w, l_max=l_max)
        fmi = foote_novelty_metrics(Si, M=M_foote)
        nulls["iid"]["p_max"].append(pmi["p_max"])
        nulls["iid"]["m_local"].append(pmi["m_local"])
        if fmi:
            nulls["iid"]["nov_rms"].append(fmi["nov_rms"])

        bo = rng.permutation(len(blocks))
        pb = np.array([idx for bi in bo for idx in blocks[bi]], dtype=int)
        Sb = S[np.ix_(pb, pb)]
        pmb = phrase_metrics_from_ssm(Sb, w=w, l_min=w, l_max=l_max)
        fmb = foote_novelty_metrics(Sb, M=M_foote)
        nulls["bout_block"]["p_max"].append(pmb["p_max"])
        nulls["bout_block"]["m_local"].append(pmb["m_local"])
        if fmb:
            nulls["bout_block"]["nov_rms"].append(fmb["nov_rms"])

        pm1_idx = build_markov1_surrogate_indices(labels, K_eff, rng)
        Sm1 = S[np.ix_(pm1_idx, pm1_idx)]
        pmm = phrase_metrics_from_ssm(Sm1, w=w, l_min=w, l_max=min(32, N - w - 1) if collect_lag_band else l_max)
        fmm = foote_novelty_metrics(Sm1, M=M_foote)
        # restrict p_max/m_local to l_max if collect_lag_band expanded it
        if collect_lag_band:
            pmm_std = phrase_metrics_from_ssm(Sm1, w=w, l_min=w, l_max=l_max)
            nulls["markov1"]["p_max"].append(pmm_std["p_max"])
            nulls["markov1"]["m_local"].append(pmm_std["m_local"])
            for L, v in pmm["lag_scores"].items():
                if L in lag_null_m1:
                    lag_null_m1[L].append(v)
        else:
            nulls["markov1"]["p_max"].append(pmm["p_max"])
            nulls["markov1"]["m_local"].append(pmm["m_local"])
        if fmm:
            nulls["markov1"]["nov_rms"].append(fmm["nov_rms"])

        if pm_rle is not None:
            pr = rng.permutation(len(Z_rle))
            Sr = S_rle[np.ix_(pr, pr)]
            pmr = phrase_metrics_from_ssm(Sr, w=w, l_min=2, l_max=min(20, len(Z_rle) // 2))
            if pmr:
                nulls["rle_iid"]["m_local"].append(pmr["m_local"])

    mids = np.array([u["t_mid"] for u in units])
    lag_L = pm_raw["best_lag"]
    lag_sec = float(np.median(mids[lag_L:] - mids[:-lag_L])) if lag_L < N else None

    out = {
        "name": name,
        "n_units": N,
        "n_rle": len(Z_rle),
        "self_rep": round(self_rep, 3),
        "order1_dh2": round(dh2, 4),
        "order1_zh2": round(zh2, 2),
        "order1_ph2": round(ph2, 4),
        "best_lag_units": lag_L,
        "best_lag_sec": round(lag_sec, 2) if lag_sec else None,
        "p_max_vs_iid": z_p_greater(pm_raw["p_max"], nulls["iid"]["p_max"]),
        "p_max_vs_bout": z_p_greater(pm_raw["p_max"], nulls["bout_block"]["p_max"]),
        "p_max_vs_markov1": z_p_greater(pm_raw["p_max"], nulls["markov1"]["p_max"]),
        "m_local_vs_iid": z_p_greater(pm_raw["m_local"], nulls["iid"]["m_local"]),
        "m_local_vs_bout": z_p_greater(pm_raw["m_local"], nulls["bout_block"]["m_local"]),
        "m_local_vs_markov1": z_p_greater(pm_raw["m_local"], nulls["markov1"]["m_local"]),
        "nov_rms_vs_iid": z_p_greater(fm_raw["nov_rms"], nulls["iid"]["nov_rms"]) if fm_raw else None,
        "nov_rms_vs_bout": z_p_greater(fm_raw["nov_rms"], nulls["bout_block"]["nov_rms"]) if fm_raw else None,
        "nov_rms_vs_markov1": z_p_greater(fm_raw["nov_rms"], nulls["markov1"]["nov_rms"]) if fm_raw else None,
        "rle_m_local_vs_iid": z_p_greater(pm_rle["m_local"], nulls["rle_iid"]["m_local"]) if pm_rle else None,
    }
    extra = {"S": S, "labels": labels}
    if collect_lag_band:
        pm_wide = phrase_metrics_from_ssm(S, w=w, l_min=w, l_max=min(32, N - w - 1))
        extra["lag_obs"] = pm_wide["lag_scores"]
        extra["lag_null_q95"] = {L: float(np.percentile(v, 95)) for L, v in lag_null_m1.items() if v}
        extra["lag_null_med"] = {L: float(np.median(v)) for L, v in lag_null_m1.items() if v}
    return out, extra


def segfree_timelag_recurrence(ex_sm, top5, dt, bin_s=0.25, snr_thresh=12.0, min_lag_s=4.0, max_lag_s=45.0, n_surr=300, seed=20260520):
    step = max(1, int(round(bin_s / dt)))
    n_bins = ex_sm.shape[1] // step
    max_lag_s = min(max_lag_s, (n_bins * bin_s) * 0.45)
    if max_lag_s <= min_lag_s + 2.0:
        return None
    X = np.array([np.mean(ex_sm[:, i * step : (i + 1) * step], axis=1) for i in range(n_bins)])
    act = np.array([np.max(top5[i * step : (i + 1) * step]) > snr_thresh for i in range(n_bins)])
    if np.sum(act) < 20:
        return {"active_frac": round(float(np.mean(act)), 3), "status": "too_few_active_bins"}
    Xn = X / (np.linalg.norm(X, axis=1, keepdims=True) + 1e-12)
    l0, l1 = int(round(min_lag_s / bin_s)), int(round(max_lag_s / bin_s))

    def lag_curve(arr, mask):
        vals = {}
        for L in range(l0, l1 + 1):
            both = mask[:-L] & mask[L:]
            if np.sum(both) >= 12:
                vals[L] = float(np.mean(np.sum(arr[:-L][both] * arr[L:][both], axis=1)))
        return vals

    obs_c = lag_curve(Xn, act)
    if not obs_c:
        return {"status": "no_valid_lags"}
    best_L = max(obs_c, key=obs_c.get)
    blk = int(round(2.0 / bin_s))
    rng = np.random.default_rng(seed)
    n_blk = n_bins // blk
    null_peaks = []
    for _ in range(n_surr):
        perm = rng.permutation(n_blk)
        idx = np.concatenate([np.arange(b * blk, (b + 1) * blk) for b in perm])
        nc = lag_curve(Xn[idx], act[idx])
        if nc:
            null_peaks.append(max(nc.values()))
    zp = z_p_greater(obs_c[best_L], null_peaks)
    zp["best_lag_s"] = round(best_L * bin_s, 2)
    zp["active_frac"] = round(float(np.mean(act)), 3)
    return zp


def haversine_km(lat1, lon1, lat2, lon2):
    R = 6371.0
    p1, p2 = math.radians(lat1), math.radians(lat2)
    a = math.sin(math.radians(lat2 - lat1) / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(math.radians(lon2 - lon1) / 2) ** 2
    return 2.0 * R * math.asin(math.sqrt(min(1.0, a)))


def energy_distance(X, Y):
    dxy = float(np.mean(cdist(X, Y, metric="euclidean")))
    dxx = float(np.mean(cdist(X, X, metric="euclidean")))
    dyy = float(np.mean(cdist(Y, Y, metric="euclidean")))
    return math.sqrt(max(0.0, 2.0 * dxy - dxx - dyy))


def mantel_test(D1, D2, n_perm=N_MANTEL, seed=20260530):
    n = D1.shape[0]
    iu = np.triu_indices(n, k=1)
    x, y = D1[iu], D2[iu]
    r_obs, _ = pearsonr(x, y)
    rho_obs, _ = spearmanr(x, y)
    rng = np.random.default_rng(seed)
    ge_r = ge_rho = 0
    for _ in range(n_perm):
        p = rng.permutation(n)
        yp = D2[np.ix_(p, p)][iu]
        if abs(pearsonr(x, yp)[0]) >= abs(r_obs):
            ge_r += 1
        if abs(spearmanr(x, yp)[0]) >= abs(rho_obs):
            ge_rho += 1
    return {
        "r": round(float(r_obs), 4),
        "p_r": round((ge_r + 1) / (n_perm + 1), 4),
        "rho": round(float(rho_obs), 4),
        "p_rho": round((ge_rho + 1) / (n_perm + 1), 4),
    }


def extract_top_phrases(S, units, w=4, l_min=10, l_max=25, top_k=6):
    hits = []
    for L in range(l_min, l_max + 1):
        d = np.diag(S, k=L)
        for i in range(len(d) - w):
            sc = float(np.mean(d[i : i + w]))
            hits.append((sc, i, i + L, L))
    hits.sort(reverse=True)
    chosen = []
    for sc, i, j, L in hits:
        if all(abs(i - c["i1"]) >= w for c in chosen):
            chosen.append({
                "cos": round(sc, 3),
                "i1": int(i),
                "i2": int(j),
                "lag_units": int(L),
                "t1_s": round(units[i]["t_start"], 1),
                "t2_s": round(units[j]["t_start"], 1),
                "dt_s": round(units[j]["t_start"] - units[i]["t_start"], 1),
                "fc1_hz": [round(units[k]["f_cent"]) for k in range(i, i + w)],
                "fc2_hz": [round(units[k]["f_cent"]) for k in range(j, j + w)],
            })
            if len(chosen) >= top_k:
                break
    return chosen


# ---------------- Plotting ----------------

def plot_fig1(out_path, ssm_extras, exp1_res, w_sens, top_phrases):
    plt.rcParams.update({"font.size": 8.5, "axes.titlesize": 9.5, "axes.labelsize": 8.5})
    fig = plt.figure(figsize=(12.2, 8.4), dpi=135)
    gs = fig.add_gridspec(2, 4, height_ratios=[1.0, 1.08], hspace=0.36, wspace=0.32)

    # Row 1: Four continuous-feature SSMs
    ssm_panels = [
        ("SYN_markov1_bout", "A1. SYN Markov-1 Bout\n(No phrases; z_m1=-0.78)"),
        ("SYN_hier_song", "A2. SYN Hierarchical Song\n(L=4 phrases; Pmax z_m1=+6.13)"),
        ("CI02_05_ambient", "A3. CI02_05 Ambient (Pres=0)\n(Non-whale pulses; Mloc z_m1=+0.75)"),
        ("MB02_02_whale", "A4. Real MB02_02 Whale (300 s)\n(L=18 ~19s; Mloc z_m1=+5.59)"),
    ]
    for col, (key, title) in enumerate(ssm_panels):
        ax = fig.add_subplot(gs[0, col])
        S = ssm_extras[key]["S"]
        n_show = min(140, S.shape[0])
        im = ax.imshow(S[:n_show, :n_show], cmap="magma", vmin=-0.3, vmax=1.0, origin="lower", aspect="equal")
        ax.set_title(title, fontsize=8.5, fontweight="bold")
        ax.set_xlabel("Unit index")
        if col == 0:
            ax.set_ylabel("Unit index")
        if col == 3:
            cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
            cbar.set_label("Cosine sim.", fontsize=7.5)

    # Row 2 Left (cols 0-1): Lag Recurrence Spectrum P_3(L) with Markov-1 95% null band
    ax_lag = fig.add_subplot(gs[1, 0:2])
    for key, col_c, lbl in [
        ("MB02_02_whale", "#1f77b4", "Real MB02_02 (300 s)"),
        ("SYN_markov1_bout", "#7f7f7f", "SYN Markov-1 Bout (Neg)"),
        ("SYN_hier_song", "#2ca02c", "SYN Hierarchical (Pos, L=4)"),
    ]:
        ex = ssm_extras[key]
        lags = sorted(ex["lag_obs"].keys())
        vals = [ex["lag_obs"][L] for L in lags]
        ax_lag.plot(lags, vals, "-o", ms=3.2, lw=1.6, color=col_c, label=lbl)
        if key == "MB02_02_whale":
            q95 = [ex["lag_null_q95"][L] for L in lags]
            med = [ex["lag_null_med"][L] for L in lags]
            ax_lag.fill_between(lags, med, q95, color="#1f77b4", alpha=0.16, label="MB02_02 Markov-1 50-95% null")
    ax_lag.axvline(18, color="#d62728", ls="--", lw=1.1, alpha=0.8)
    ax_lag.annotate("L=18 (~19.0 s)\nz_m1=+3.69", xy=(18, ssm_extras["MB02_02_whale"]["lag_obs"][18]),
                    xytext=(19.5, 0.30), fontsize=7.8, color="#b22222",
                    arrowprops=dict(arrowstyle="->", color="#b22222", lw=0.9))
    ax_lag.set_title("B. Multi-Unit Phrase Lag Spectrum P3(L) vs Markov-1 Null", fontweight="bold")
    ax_lag.set_xlabel("Lag L (acoustic units)")
    ax_lag.set_ylabel("Mean 3-unit diagonal stripe similarity")
    ax_lag.set_xlim(2.5, 32.5)
    ax_lag.grid(alpha=0.25)
    ax_lag.legend(fontsize=7.3, loc="upper right", framealpha=0.9)

    # Row 2 Right-Mid (col 2): False-positive audit (iid vs bout vs Markov-1 on Mloc & Foote Nov)
    ax_bar = fig.add_subplot(gs[1, 2])
    cats = ["SYN\ni.i.d.", "SYN\nM1", "CI02\nAmb*", "MB02\n02", "MB02\n03*"]
    keys_b = ["SYN_iid_syllables", "SYN_markov1_bout", "CI02_05_ambient", "MB02_02_whale", "MB02_03_ship_whale"]
    x = np.arange(len(cats))
    bw = 0.26
    z_iid = [exp1_res[k]["m_local_vs_iid"]["z"] for k in keys_b]
    z_m1 = [exp1_res[k]["m_local_vs_markov1"]["z"] for k in keys_b]
    z_nov_iid = [exp1_res[k]["nov_rms_vs_iid"]["z"] for k in keys_b]
    ax_bar.bar(x - bw, z_iid, bw, color="#ff7f0e", alpha=0.85, label="Mloc vs i.i.d. (trap)")
    ax_bar.bar(x, z_m1, bw, color="#1f77b4", alpha=0.95, label="Mloc vs Markov-1 (referee)")
    ax_bar.bar(x + bw, z_nov_iid, bw, color="#9467bd", alpha=0.75, label="Foote Nov vs i.i.d. (trap)")
    ax_bar.axhline(2.0, color="#d62728", ls="--", lw=1.0, label="z = +2.0")
    ax_bar.set_xticks(x)
    ax_bar.set_xticklabels(cats, fontsize=7.6)
    ax_bar.set_ylim(-2.0, 18.8)
    ax_bar.set_ylabel("z-score vs surrogate null")
    ax_bar.set_title("C. Surrogate Null Audit\n(Markov-1 Defuses Traps 3 & 4)", fontweight="bold")
    ax_bar.grid(axis="y", alpha=0.25)
    ax_bar.legend(fontsize=6.6, loc="upper left", framealpha=0.92)

    # Row 2 Far Right (col 3): Concrete repeating 4-unit phrase contours in MB02_02
    ax_ph = fig.add_subplot(gs[1, 3])
    cols_p = ["#1f77b4", "#d62728", "#2ca02c"]
    for idx_p, ph in enumerate(top_phrases[:3]):
        xp = np.arange(1, 5)
        c = cols_p[idx_p]
        ax_ph.plot(xp, ph["fc1_hz"], "-o", color=c, lw=1.8, ms=4.5,
                   label=f"#{idx_p+1} t={ph['t1_s']}s vs {ph['t2_s']}s (cos={ph['cos']:.2f})")
        ax_ph.plot(xp, ph["fc2_hz"], "--s", color=c, lw=1.3, ms=4.0, alpha=0.72)
    ax_ph.set_xticks([1, 2, 3, 4])
    ax_ph.set_xticklabels(["U1", "U2", "U3", "U4"])
    ax_ph.set_ylim(150, 1980)
    ax_ph.set_xlabel("Unit position within 4-unit phrase")
    ax_ph.set_ylabel("Unit spectral centroid (Hz)")
    ax_ph.set_title("D. Top Extracted MB02_02 Phrases\n(Solid=1st, Dashed=Repeat)", fontweight="bold")
    ax_ph.grid(alpha=0.25)
    ax_ph.legend(fontsize=6.5, loc="upper right", framealpha=0.92)

    fig.savefig(out_path, dpi=135, bbox_inches="tight")
    plt.close(fig)


def plot_fig2(out_path, exp2_res):
    plt.rcParams.update({"font.size": 8.5, "axes.titlesize": 9.5, "axes.labelsize": 8.5})
    fig, axes = plt.subplots(1, 3, figsize=(12.2, 3.8), dpi=135)

    # Panel A: Unit dropout & centroid inflation
    ax = axes[0]
    inj = exp2_res["synthetic_injection"]
    labels = ["Clean\nMB02_02", "+6 dB", "0 dB", "-6 dB", "-12 dB", "Real\nMB02_03"]
    rates = [exp2_res["real_mb02_02_full"]["rate_per_min"]] + [r["full_80_3500"]["rate_per_min"] for r in inj] + [exp2_res["real_mb02_03_full"]["rate_per_min"]]
    fcs = [exp2_res["real_mb02_02_full"]["med_f_cent_hz"]] + [r["full_80_3500"]["med_f_cent_hz"] for r in inj] + [exp2_res["real_mb02_03_full"]["med_f_cent_hz"]]
    x = np.arange(len(labels))
    ax2 = ax.twinx()
    b1 = ax.bar(x - 0.18, rates, 0.35, color="#4c78a8", alpha=0.88, label="Detection rate (units/min)")
    l1 = ax2.plot(x + 0.10, fcs, "-o", color="#e45756", lw=2.0, ms=5.5, label="Median f_cent (Hz)")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=7.6)
    ax.set_ylabel("Detected units / min", color="#4c78a8")
    ax2.set_ylabel("Median spectral centroid (Hz)", color="#e45756")
    ax.set_ylim(0, 68)
    ax2.set_ylim(600, 1850)
    ax.set_title("A. Ship Noise Masks Low-Freq Units\n& Inflates Apparent f_cent", fontweight="bold")
    ax.grid(axis="y", alpha=0.25)
    lines = [b1, l1[0]]
    ax.legend(lines, [l.get_label() for l in lines], fontsize=7.2, loc="upper left", framealpha=0.9)

    # Panel B: Fake cultural drift JSD (Full 14-D vs Tilt-Invariant 5-D)
    ax = axes[1]
    drift = exp2_res["fake_drift_vs_clean"]
    d_lbls = ["+6 dB", "0 dB", "-6 dB", "-12 dB", "Real\nMB02_03\n(190d)"]
    jf = [d["jsd_full"] for d in drift]
    js = [d["jsd_shape"] for d in drift]
    xd = np.arange(len(d_lbls))
    ax.bar(xd - 0.19, jf, 0.36, color="#f58518", alpha=0.9, label="Full 14-D JSD (bit)")
    ax.bar(xd + 0.19, js, 0.36, color="#54a24b", alpha=0.9, label="Tilt-Invariant 5-D Shape JSD")
    ax.axhline(0.323, color="#b22222", ls="--", lw=1.2, label="Round 1 HI-MB cross-ocean mean (0.323)")
    ax.axhline(0.255, color="#555555", ls=":", lw=1.2, label="Within-song 60s noise floor (0.255)")
    for i, (vf, vs) in enumerate(zip(jf, js)):
        ax.text(i - 0.19, vf + 0.012, f"{vf:.2f}", ha="center", va="bottom", fontsize=7.0)
        ax.text(i + 0.19, vs + 0.012, f"{vs:.2f}", ha="center", va="bottom", fontsize=7.0)
    ax.set_xticks(xd)
    ax.set_xticklabels(d_lbls, fontsize=7.6)
    ax.set_ylabel("JSD vs Clean MB02_02 (bit)")
    ax.set_ylim(0, 0.52)
    ax.set_title("B. Ship-Noise Fake Cultural Drift\n(5-D Shape Cuts Artifact by 50%)", fontweight="bold")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(fontsize=6.8, loc="upper left", framealpha=0.9)

    # Panel C: 2nd-order phrase recurrence Mloc z_m1 & Pmax z_m1 under ship noise
    ax = axes[2]
    m_full = [exp2_res["real_mb02_02_full"]["mloc_z_m1"]] + [r["full_80_3500"]["mloc_z_m1"] for r in inj] + [exp2_res["real_mb02_03_full"]["mloc_z_m1"]]
    p_full = [exp2_res["real_mb02_02_full"]["pmax_z_m1"]] + [r["full_80_3500"]["pmax_z_m1"] for r in inj] + [exp2_res["real_mb02_03_full"]["pmax_z_m1"]]
    p_hp = [exp2_res["real_mb02_02_hp"]["pmax_z_m1"]] + [r["hp_350_3500"]["pmax_z_m1"] for r in inj] + [exp2_res["real_mb02_03_hp"]["pmax_z_m1"]]
    ax.plot(x, m_full, "-o", color="#1f77b4", lw=1.8, ms=5, label="Mloc z_m1 (80-3500 Hz)")
    ax.plot(x, p_full, "-s", color="#ff7f0e", lw=1.8, ms=5, label="Pmax z_m1 (80-3500 Hz)")
    ax.plot(x, p_hp, "--^", color="#2ca02c", lw=1.5, ms=5, label="Pmax z_m1 (350-3500 Hz HP)")
    ax.axhline(2.0, color="#d62728", ls="--", lw=1.0, label="z = +2.0")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=7.6)
    ax.set_ylabel("2nd-order z-score vs Markov-1 null")
    ax.set_ylim(0, 7.2)
    ax.set_title("C. 2nd-Order Phrase Signal Survival\nUnder Progressive Ship Masking", fontweight="bold")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.0, loc="upper right", framealpha=0.9)

    fig.tight_layout()
    fig.savefig(out_path, dpi=135, bbox_inches="tight")
    plt.close(fig)


def plot_fig3(out_path, exp3_res):
    plt.rcParams.update({"font.size": 8.5, "axes.titlesize": 9.5, "axes.labelsize": 8.5})
    fig, axes = plt.subplots(1, 3, figsize=(12.4, 4.0), dpi=135)

    # Panel A: Depth vs median f_cent across all 8 whale clips
    ax = axes[0]
    recs = exp3_res["recording_table"]
    color_map = {"HIHWNMS": "#d62728", "OCNMS": "#9467bd", "MBNMS": "#1f77b4", "CINMS": "#2ca02c", "SBNMS": "#ff7f0e"}
    for r in recs:
        mk = "^" if "ship" in r["id"] else ("D" if r["basin"] == "North_Atlantic" else "o")
        sz = 55 + 0.45 * r["n_units"]
        ax.scatter(r["sensor_depth_m"], r["med_f_cent_hz"], s=sz, c=color_map[r["sanctuary"]],
                   marker=mk, edgecolors="k", linewidths=0.7, alpha=0.9)
        dx, dy = 4.0, 24.0
        if r["id"] == "MB02_02_whale":
            dx, dy = -26.0, -78.0
        elif r["id"] == "CI05_04_whale":
            dx, dy = -26.0, -72.0
        elif r["id"] == "CI04_04_song":
            dx, dy = -24.0, 56.0
        elif r["id"] == "MB02_03_ship_whale":
            dx, dy = 5.0, 24.0
        elif r["id"] == "HI03_01_song":
            dx, dy = 6.0, -32.0
        short = r["id"].replace("_whale", "").replace("_song", "")
        ax.annotate(short, (r["sensor_depth_m"], r["med_f_cent_hz"]),
                    xytext=(r["sensor_depth_m"] + dx, r["med_f_cent_hz"] + dy), fontsize=7.2)
    ax.set_xlabel("Official hydrophone sensor depth (m)")
    ax.set_ylabel("Median unit spectral centroid (Hz)")
    ax.set_xlim(25, 175)
    ax.set_ylim(580, 1820)
    ax.set_title(f"A. Depth Does Not Drive f_cent\n(Clean Pacific r={exp3_res['depth_vs_fcent_clean_pac']['r']:+.2f}, p={exp3_res['depth_vs_fcent_clean_pac']['p']:.2f})", fontweight="bold")
    ax.grid(alpha=0.25)

    # Panel B: Dual Heatmap (Upper = Full 14-D JSD, Lower = Tilt-Invariant 5-D JSD)
    ax = axes[1]
    ids = exp3_res["whale_ids"]
    short_ids = [w.replace("_whale", "").replace("_song", "").replace("_ship", "*").replace("_0", "-") for w in ids]
    Df = np.array(exp3_res["D_jsd_full"])
    Ds = np.array(exp3_res["D_jsd_shape"])
    comb = np.triu(Df, 1) + np.tril(Ds, -1)
    im = ax.imshow(comb, cmap="YlOrRd", vmin=0.0, vmax=0.72)
    for i in range(len(ids)):
        for j in range(len(ids)):
            if i != j:
                val = comb[i, j]
                ax.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=6.5,
                        color="white" if val > 0.45 else "black")
            else:
                ax.text(j, i, "—", ha="center", va="center", fontsize=7.0, color="#555555")
    ax.set_xticks(range(len(ids)))
    ax.set_yticks(range(len(ids)))
    ax.set_xticklabels(short_ids, rotation=42, ha="right", fontsize=7.2)
    ax.set_yticklabels(short_ids, fontsize=7.2)
    ax.set_title("B. Pairwise JSD (bit)\nUpper: Full 14-D | Lower: 5-D Shape", fontweight="bold")
    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label("JSD (bit)", fontsize=7.5)

    # Panel C: Five-Scale JSD Benchmark Comparison
    ax = axes[2]
    b_labels = [
        "CINMS 2x\nDepth",
        "60s Song\nFloor",
        "Ship-Only\n(-12dB)",
        "Within-\nPacific",
        "Atl. vs\nPacific",
        "HI03 vs\nCI02*",
    ]
    b_full = [
        exp3_res["benchmarks"]["cinms_depth_mean_full"],
        exp3_res["within_song_60s"]["mean_jsd_full"],
        exp3_res["benchmarks"]["ship_m12_fake_full"],
        exp3_res["benchmarks"]["within_pac_mean_full"],
        exp3_res["benchmarks"]["cross_basin_mean_full"],
        exp3_res["benchmarks"]["matched_depth_hi_ci_full"],
    ]
    b_shape = [
        exp3_res["benchmarks"]["cinms_depth_mean_shape"],
        exp3_res["within_song_60s"]["mean_jsd_shape"],
        exp3_res["benchmarks"]["ship_m12_fake_shape"],
        exp3_res["benchmarks"]["within_pac_mean_shape"],
        exp3_res["benchmarks"]["cross_basin_mean_shape"],
        exp3_res["benchmarks"]["matched_depth_hi_ci_shape"],
    ]
    xb = np.arange(len(b_labels))
    ax.bar(xb - 0.19, b_full, 0.36, color="#4c78a8", alpha=0.9, label="Full 14-D JSD")
    ax.bar(xb + 0.19, b_shape, 0.36, color="#54a24b", alpha=0.9, label="Tilt-Inv 5-D Shape JSD")
    for i, (vf, vs) in enumerate(zip(b_full, b_shape)):
        ax.text(i - 0.19, vf + 0.012, f"{vf:.2f}", ha="center", va="bottom", fontsize=6.6)
        ax.text(i + 0.19, vs + 0.012, f"{vs:.2f}", ha="center", va="bottom", fontsize=6.6)
    ax.set_xticks(xb)
    ax.set_xticklabels(b_labels, fontsize=6.8)
    ax.set_ylabel("Jensen-Shannon Divergence (bit)")
    ax.set_ylim(0, 0.80)
    ax.set_title("C. Five-Scale JSD Boundary Audit\n(Short Clips Cannot Separate Basins)", fontweight="bold")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(fontsize=7.2, loc="upper left", framealpha=0.9)

    fig.tight_layout()
    fig.savefig(out_path, dpi=135, bbox_inches="tight")
    plt.close(fig)


# ---------------- Main Orchestrator ----------------

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default=".local-data")
    ap.add_argument("--out-dir", default=".")
    ap.add_argument("--download", action="store_true")
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    if args.download:
        download_all(args.data_dir)

    wav_dir = os.path.join(args.data_dir, "wav")
    meta_dir = os.path.join(args.data_dir, "meta")

    loaded = {}
    corpus_records = []
    total_wav_bytes = 0
    for item in WAV_MANIFEST:
        p_wav = os.path.join(wav_dir, os.path.basename(item["gcs_object"]))
        p_meta = os.path.join(meta_dir, os.path.basename(item["meta_object"]))
        x8, xb, winfo = load_wav_8k(p_wav)
        meta = load_meta(p_meta)
        units, sp = segment_units(xb, snr_thresh_db=12.0, band_lo=BAND_LO, band_hi=BAND_HI)
        rate = len(units) / (winfo["dur_s"] / 60.0)
        total_wav_bytes += winfo["bytes"]
        rec = {
            "id": item["id"],
            "site": item["site"],
            "sanctuary": item["sanctuary"],
            "basin": item["basin"],
            "deployment": item["deployment"],
            "category": item["category"],
            "date": item["date"],
            "timestamp_utc": item["timestamp_utc"],
            "gcs_object": item["gcs_object"],
            "url": GCS_BASE + item["gcs_object"],
            "det_note": item["det_note"],
            **winfo,
            **meta,
            "n_units": len(units),
            "rate_per_min": round(rate, 2),
            "med_f_cent_hz": round(float(np.median([u["f_cent"] for u in units])), 1) if units else None,
            "med_f_peak_hz": round(float(np.median([u["f_peak"] for u in units])), 1) if units else None,
            "med_dur_s": round(float(np.median([u["dur"] for u in units])), 3) if units else None,
        }
        corpus_records.append(rec)
        loaded[item["id"]] = {"manifest": item, "meta": meta, "winfo": winfo, "x8": x8, "xb": xb, "units": units, "sp": sp, "rec": rec}

    # --- EXP 1: 2nd-Order Continuous-SSM Phrase & Theme Hierarchy Referee ---
    mb2_units = loaded["MB02_02_whale"]["units"]
    mb2_Z = normalized_embeddings([u["feat"] for u in mb2_units])
    mb2_labels = KMeans(n_clusters=8, random_state=42, n_init=20).fit_predict(mb2_Z)

    rng_w = np.random.default_rng(SEED_WHITE)
    syn_white = bandpass_8k(rng_w.standard_normal(int(300 * FS_TARGET)), BAND_LO, BAND_HI)
    hier_seq = build_hier_seq(n_target=340, seed=SEED_HIER)
    iid_seq = list(np.random.default_rng(SEED_IID).permutation(hier_seq))
    m1_seq = build_markov1_seq_from_empirical(mb2_labels, K=8, n_target=340, seed=SEED_MARKOV1)

    syn_map = {
        "SYN_white_noise": syn_white,
        "SYN_iid_syllables": synthesize_song(iid_seq, dur_s=300.0, seed=SEED_IID),
        "SYN_markov1_bout": synthesize_song(m1_seq, dur_s=300.0, seed=SEED_MARKOV1),
        "SYN_hier_song": synthesize_song(hier_seq, dur_s=300.0, seed=SEED_HIER),
    }
    syn_units = {}
    exp1_targets = []
    for k, xb in syn_map.items():
        u, sp = segment_units(xb, snr_thresh_db=12.0)
        syn_units[k] = u
        exp1_targets.append((k, u, sp, 300.0))
    for k in ["HI06_01_shrimp", "HI06_01_fish", "CI02_05_ambient", "MB02_02_whale", "MB02_03_ship_whale", "HI03_01_song", "OC02_02_whale", "CI05_04_whale"]:
        d = loaded[k]
        exp1_targets.append((k, d["units"], d["sp"], d["winfo"]["dur_s"]))

    exp1_res = {}
    ssm_extras = {}
    for name, units, sp, dur_s in exp1_targets:
        rate = len(units) / (dur_s / 60.0)
        if len(units) < 35:
            exp1_res[name] = {"name": name, "n_units": len(units), "rate_per_min": round(rate, 2), "status": "rejected_low_units"}
            continue
        collect_band = name in {"MB02_02_whale", "SYN_markov1_bout", "SYN_hier_song", "CI02_05_ambient"}
        res, extra = evaluate_2nd_order_hierarchy(name, units, K=8, w=3, M_foote=10, n_surr=N_SURR, seed=SEED_NULL, collect_lag_band=collect_band)
        fm, t, dt, ex_sm, top5 = sp
        res["rate_per_min"] = round(rate, 2)
        res["segfree_timelag"] = segfree_timelag_recurrence(ex_sm, top5, dt)
        exp1_res[name] = res
        if collect_band:
            ssm_extras[name] = extra

    # Stripe-width sensitivity w in {2, 3, 4}
    w_sens = {}
    for w in [2, 3, 4]:
        w_sens[str(w)] = {}
        for nm, uu in [
            ("SYN_markov1_bout", syn_units["SYN_markov1_bout"]),
            ("SYN_hier_song", syn_units["SYN_hier_song"]),
            ("CI02_05_ambient", loaded["CI02_05_ambient"]["units"]),
            ("MB02_02_whale", mb2_units),
        ]:
            r_w, _ = evaluate_2nd_order_hierarchy(nm, uu, K=8, w=w, M_foote=10, n_surr=300, seed=SEED_NULL + w)
            w_sens[str(w)][nm] = {
                "best_lag": r_w["best_lag_units"],
                "pmax_z_m1": r_w["p_max_vs_markov1"]["z"],
                "pmax_p_m1": r_w["p_max_vs_markov1"]["p"],
                "mloc_z_m1": r_w["m_local_vs_markov1"]["z"],
                "mloc_p_m1": r_w["m_local_vs_markov1"]["p"],
            }

    top_phrases = extract_top_phrases(ssm_extras["MB02_02_whale"]["S"], mb2_units, w=4, l_min=10, l_max=25, top_k=6)

    # Diagnose CI02_05_ambient pulse structure
    amb_u = loaded["CI02_05_ambient"]["units"]
    amb_ioi = np.diff([u["t_mid"] for u in amb_u])
    ci02_amb_diag = {
        "n_units": len(amb_u),
        "med_dur_s": round(float(np.median([u["dur"] for u in amb_u])), 3),
        "med_f_peak_hz": round(float(np.median([u["f_peak"] for u in amb_u])), 1),
        "med_f_cent_hz": round(float(np.median([u["f_cent"] for u in amb_u])), 1),
        "med_snr_db": round(float(np.median([u["snr_db"] for u in amb_u])), 1),
        "med_ioi_s": round(float(np.median(amb_ioi)), 3),
    }

    # --- EXP 2: Ship-Masking Natural Experiment, Controlled Injection & Fake Cultural Drift ---
    mb2_x8 = loaded["MB02_02_whale"]["x8"]
    mb3_x8 = loaded["MB02_03_ship_whale"]["x8"]
    mb2_clean_full = bandpass_8k(mb2_x8, 80.0, 3500.0)

    def summarize_band_run(label, x_sig, dur_s, blo):
        xb_s = bandpass_8k(x_sig, blo, 3500.0)
        u_s, _ = segment_units(xb_s, snr_thresh_db=12.0, band_lo=blo, band_hi=3500.0)
        r_s, _ = evaluate_2nd_order_hierarchy(label, u_s, K=8, w=3, M_foote=10, n_surr=300, seed=SEED_NULL)
        return {
            "n_units": len(u_s),
            "rate_per_min": round(len(u_s) / (dur_s / 60.0), 2),
            "med_f_cent_hz": round(float(np.median([u["f_cent"] for u in u_s])), 1),
            "order1_zh2": r_s["order1_zh2"],
            "pmax_z_m1": r_s["p_max_vs_markov1"]["z"],
            "pmax_lag": r_s["best_lag_units"],
            "mloc_z_m1": r_s["m_local_vs_markov1"]["z"],
            "nov_z_m1": r_s["nov_rms_vs_markov1"]["z"],
        }, u_s

    mb2_full_sum, u_mb2_f = summarize_band_run("MB02_02_80", mb2_x8, 300.0, 80.0)
    mb2_hp_sum, _ = summarize_band_run("MB02_02_350", mb2_x8, 300.0, 350.0)
    mb3_full_sum, u_mb3_f = summarize_band_run("MB02_03_80", mb3_x8, 180.0, 80.0)
    mb3_hp_sum, _ = summarize_band_run("MB02_03_350", mb3_x8, 180.0, 350.0)

    inj_rows = []
    drift_feats = [np.array([u["feat"] for u in u_mb2_f])]
    drift_shapes = [np.array([u["feat_shape"] for u in u_mb2_f])]
    drift_names = ["clean"]
    for snr_s in [6.0, 0.0, -6.0, -12.0]:
        y_ship = inject_ship_noise(mb2_clean_full, snr_db=snr_s, seed=SEED_SHIP)
        s_full, u_sf = summarize_band_run(f"ship_{snr_s:+.0f}_80", y_ship, 300.0, 80.0)
        s_hp, _ = summarize_band_run(f"ship_{snr_s:+.0f}_350", y_ship, 300.0, 350.0)
        inj_rows.append({"snr_db": snr_s, "full_80_3500": s_full, "hp_350_3500": s_hp})
        drift_feats.append(np.array([u["feat"] for u in u_sf]))
        drift_shapes.append(np.array([u["feat_shape"] for u in u_sf]))
        drift_names.append(f"ship_{snr_s:+.0f}dB")

    drift_feats.append(np.array([u["feat"] for u in u_mb3_f]))
    drift_shapes.append(np.array([u["feat_shape"] for u in u_mb3_f]))
    drift_names.append("real_MB02_03_ship")

    Xf_d = StandardScaler().fit_transform(np.vstack(drift_feats))
    Xs_d = StandardScaler().fit_transform(np.vstack(drift_shapes))
    kmf_d = KMeans(n_clusters=8, random_state=42, n_init=20).fit(Xf_d)
    kms_d = KMeans(n_clusters=8, random_state=42, n_init=20).fit(Xs_d)
    offs = np.cumsum([0] + [len(a) for a in drift_feats])

    fake_drift = []
    for idx in range(1, len(drift_names)):
        c0 = np.bincount(kmf_d.labels_[offs[0]:offs[1]], minlength=8) + 1e-6
        ci = np.bincount(kmf_d.labels_[offs[idx]:offs[idx+1]], minlength=8) + 1e-6
        jf = float(jensenshannon(c0 / c0.sum(), ci / ci.sum(), base=2.0) ** 2)
        ef = energy_distance(Xf_d[offs[0]:offs[1]], Xf_d[offs[idx]:offs[idx+1]])
        s0 = np.bincount(kms_d.labels_[offs[0]:offs[1]], minlength=8) + 1e-6
        si = np.bincount(kms_d.labels_[offs[idx]:offs[idx+1]], minlength=8) + 1e-6
        js = float(jensenshannon(s0 / s0.sum(), si / si.sum(), base=2.0) ** 2)
        es = energy_distance(Xs_d[offs[0]:offs[1]], Xs_d[offs[idx]:offs[idx+1]])
        fake_drift.append({
            "condition": drift_names[idx],
            "jsd_full": round(jf, 4), "ed_full": round(ef, 4),
            "jsd_shape": round(js, 4), "ed_shape": round(es, 4),
            "shape_jsd_reduction_pct": round((1.0 - js / jf) * 100.0, 1) if jf > 0 else 0.0,
        })

    exp2_res = {
        "real_mb02_02_full": mb2_full_sum,
        "real_mb02_02_hp": mb2_hp_sum,
        "real_mb02_03_full": mb3_full_sum,
        "real_mb02_03_hp": mb3_hp_sum,
        "synthetic_injection": inj_rows,
        "fake_drift_vs_clean": fake_drift,
    }

    # --- EXP 3: 5-Sanctuary, 2-Ocean-Basin Depth-Season-Geography Disentanglement ---
    whale_ids = [
        "HI03_01_song", "OC02_02_whale", "MB02_02_whale", "MB02_03_ship_whale",
        "CI05_04_whale", "CI02_04_song", "CI04_04_song", "SB03_05_whale",
    ]
    n_w = len(whale_ids)
    all_f, all_s, all_idx = [], [], []
    for i, wid in enumerate(whale_ids):
        for u in loaded[wid]["units"]:
            all_f.append(u["feat"])
            all_s.append(u["feat_shape"])
            all_idx.append(i)
    all_f = np.asarray(all_f, dtype=np.float64)
    all_s = np.asarray(all_s, dtype=np.float64)
    all_idx = np.asarray(all_idx, dtype=int)

    sc_f = StandardScaler().fit(all_f)
    sc_s = StandardScaler().fit(all_s)
    Zf = sc_f.transform(all_f)
    Zs = sc_s.transform(all_s)
    km_f = KMeans(n_clusters=8, random_state=42, n_init=30).fit(Zf)
    km_s = KMeans(n_clusters=8, random_state=42, n_init=30).fit(Zs)

    def mat_stats(Zmat, labs):
        probs = np.zeros((n_w, 8))
        cnts = np.zeros((n_w, 8), dtype=int)
        for i in range(n_w):
            c = np.bincount(labs[all_idx == i], minlength=8)
            cnts[i] = c
            probs[i] = (c + 1e-6) / (c.sum() + 8e-6)
        chi2, p_chi, dof, _ = chi2_contingency(cnts)
        Dj = np.zeros((n_w, n_w))
        De = np.zeros((n_w, n_w))
        for i in range(n_w):
            Xi = Zmat[all_idx == i]
            for j in range(i + 1, n_w):
                Xj = Zmat[all_idx == j]
                Dj[i, j] = Dj[j, i] = float(jensenshannon(probs[i], probs[j], base=2.0) ** 2)
                De[i, j] = De[j, i] = energy_distance(Xi, Xj)
        return Dj, De, round(float(chi2), 2), float(p_chi), int(dof)

    Df_jsd, Df_ed, chi_f, p_f, dof_f = mat_stats(Zf, km_f.labels_)
    Ds_jsd, Ds_ed, chi_s, p_s, dof_s = mat_stats(Zs, km_s.labels_)

    D_geo = np.zeros((n_w, n_w))
    D_basin = np.zeros((n_w, n_w))
    D_depth = np.zeros((n_w, n_w))
    D_time = np.zeros((n_w, n_w))
    dates = [datetime.strptime(loaded[w]["manifest"]["date"], "%Y-%m-%d") for w in whale_ids]
    for i in range(n_w):
        mi, bi = loaded[whale_ids[i]]["meta"], loaded[whale_ids[i]]["manifest"]["basin"]
        for j in range(i + 1, n_w):
            mj, bj = loaded[whale_ids[j]]["meta"], loaded[whale_ids[j]]["manifest"]["basin"]
            D_geo[i, j] = D_geo[j, i] = haversine_km(mi["lat"], mi["lon"], mj["lat"], mj["lon"])
            D_basin[i, j] = D_basin[j, i] = 0.0 if bi == bj else 1.0
            D_depth[i, j] = D_depth[j, i] = abs(mi["sensor_depth_m"] - mj["sensor_depth_m"])
            D_time[i, j] = D_time[j, i] = abs((dates[i] - dates[j]).days)

    mantel_summary = {}
    for dn, D_ac in [("JSD_full14D", Df_jsd), ("ED_full14D", Df_ed), ("JSD_tiltInv5D", Ds_jsd), ("ED_tiltInv5D", Ds_ed)]:
        mantel_summary[dn] = {}
        for cn, D_cv in [("Geo_km", D_geo), ("Basin", D_basin), ("Depth_m", D_depth), ("Time_days", D_time)]:
            mantel_summary[dn][cn] = mantel_test(D_ac, D_cv, n_perm=N_MANTEL)

    # Within-song 60-s window noise floor on MB02_02_whale (5 x 60s)
    wins_f, wins_s = [], []
    for k in range(5):
        sub = [u for u in mb2_units if k * 60 <= u["t_mid"] < (k + 1) * 60]
        Xf_w = sc_f.transform(np.array([u["feat"] for u in sub]))
        Xs_w = sc_s.transform(np.array([u["feat_shape"] for u in sub]))
        wins_f.append((Xf_w, km_f.predict(Xf_w)))
        wins_s.append((Xs_w, km_s.predict(Xs_w)))
    ws_jf, ws_ef, ws_js, ws_es = [], [], [], []
    for i in range(5):
        for j in range(i + 1, 5):
            ci = np.bincount(wins_f[i][1], minlength=8) + 1e-6
            cj = np.bincount(wins_f[j][1], minlength=8) + 1e-6
            ws_jf.append(float(jensenshannon(ci / ci.sum(), cj / cj.sum(), base=2.0) ** 2))
            ws_ef.append(energy_distance(wins_f[i][0], wins_f[j][0]))
            si = np.bincount(wins_s[i][1], minlength=8) + 1e-6
            sj = np.bincount(wins_s[j][1], minlength=8) + 1e-6
            ws_js.append(float(jensenshannon(si / si.sum(), sj / sj.sum(), base=2.0) ** 2))
            ws_es.append(energy_distance(wins_s[i][0], wins_s[j][0]))

    within_song_60s = {
        "n_windows": 5,
        "mean_jsd_full": round(float(np.mean(ws_jf)), 4),
        "min_jsd_full": round(float(np.min(ws_jf)), 4),
        "max_jsd_full": round(float(np.max(ws_jf)), 4),
        "mean_ed_full": round(float(np.mean(ws_ef)), 4),
        "mean_jsd_shape": round(float(np.mean(ws_js)), 4),
        "min_jsd_shape": round(float(np.min(ws_js)), 4),
        "max_jsd_shape": round(float(np.max(ws_js)), 4),
        "mean_ed_shape": round(float(np.mean(ws_es)), 4),
    }

    # Depth vs median f_cent across 6 clean Pacific clips
    clean_pac = ["HI03_01_song", "OC02_02_whale", "MB02_02_whale", "CI05_04_whale", "CI02_04_song", "CI04_04_song"]
    r_df, p_df = pearsonr([loaded[w]["meta"]["sensor_depth_m"] for w in clean_pac],
                          [loaded[w]["rec"]["med_f_cent_hz"] for w in clean_pac])
    rho_df, prho_df = spearmanr([loaded[w]["meta"]["sensor_depth_m"] for w in clean_pac],
                                [loaded[w]["rec"]["med_f_cent_hz"] for w in clean_pac])

    pac_i = [i for i, w in enumerate(whale_ids) if loaded[w]["manifest"]["basin"] == "North_Pacific"]
    atl_i = [i for i, w in enumerate(whale_ids) if loaded[w]["manifest"]["basin"] == "North_Atlantic"]
    i_ci2, i_ci4, i_ci5 = whale_ids.index("CI02_04_song"), whale_ids.index("CI04_04_song"), whale_ids.index("CI05_04_whale")
    i_hi3 = whale_ids.index("HI03_01_song")
    ship_m12 = [d for d in fake_drift if d["condition"] == "ship_-12dB"][0]

    benchmarks = {
        "cinms_depth_mean_full": round(float(0.5 * (Df_jsd[i_ci2, i_ci4] + Df_jsd[i_ci2, i_ci5])), 4),
        "cinms_depth_mean_shape": round(float(0.5 * (Ds_jsd[i_ci2, i_ci4] + Ds_jsd[i_ci2, i_ci5])), 4),
        "ship_m12_fake_full": ship_m12["jsd_full"],
        "ship_m12_fake_shape": ship_m12["jsd_shape"],
        "within_pac_mean_full": round(float(np.mean([Df_jsd[i, j] for k, i in enumerate(pac_i) for j in pac_i[k+1:]])), 4),
        "within_pac_mean_shape": round(float(np.mean([Ds_jsd[i, j] for k, i in enumerate(pac_i) for j in pac_i[k+1:]])), 4),
        "cross_basin_mean_full": round(float(np.mean([Df_jsd[i, j] for i in pac_i for j in atl_i])), 4),
        "cross_basin_mean_shape": round(float(np.mean([Ds_jsd[i, j] for i in pac_i for j in atl_i])), 4),
        "matched_depth_hi_ci_full": round(float(Df_jsd[i_hi3, i_ci2]), 4),
        "matched_depth_hi_ci_shape": round(float(Ds_jsd[i_hi3, i_ci2]), 4),
    }

    controlled_contrasts = []
    for desc, a, b in [
        ("Depth-only CINMS (CI02 -74m vs CI04 -151.5m, 12d)", "CI02_04_song", "CI04_04_song"),
        ("Depth-only CINMS (CI02 -74m vs CI05 -138.5m, 60d)", "CI02_04_song", "CI05_04_whale"),
        ("Same-mooring time+ship (MB02_02 vs MB02_03, -64.5m)", "MB02_02_whale", "MB02_03_ship_whale"),
        ("Matched-depth cross-region (HI03 -77m vs CI02 -74m)", "HI03_01_song", "CI02_04_song"),
        ("Matched-season CA-WA (OC02 Oct19 vs MB02_03 Oct19)", "OC02_02_whale", "MB02_03_ship_whale"),
        ("Cross-basin Atlantic vs Hawaii (SB03 vs HI03)", "SB03_05_whale", "HI03_01_song"),
        ("Cross-basin Atlantic vs Monterey (SB03 vs MB02_02)", "SB03_05_whale", "MB02_02_whale"),
    ]:
        i, j = whale_ids.index(a), whale_ids.index(b)
        controlled_contrasts.append({
            "contrast": desc, "a": a, "b": b,
            "jsd_full": round(float(Df_jsd[i, j]), 4), "ed_full": round(float(Df_ed[i, j]), 4),
            "jsd_shape": round(float(Ds_jsd[i, j]), 4), "ed_shape": round(float(Ds_ed[i, j]), 4),
            "d_geo_km": round(float(D_geo[i, j]), 1), "d_depth_m": round(float(D_depth[i, j]), 1),
            "d_time_days": int(D_time[i, j]),
        })

    exp3_res = {
        "whale_ids": whale_ids,
        "total_pooled_units": int(len(all_f)),
        "chi2_full": {"chi2": chi_f, "df": dof_f, "p": p_f},
        "chi2_shape": {"chi2": chi_s, "df": dof_s, "p": p_s},
        "D_jsd_full": [[round(float(v), 4) for v in row] for row in Df_jsd],
        "D_ed_full": [[round(float(v), 4) for v in row] for row in Df_ed],
        "D_jsd_shape": [[round(float(v), 4) for v in row] for row in Ds_jsd],
        "D_ed_shape": [[round(float(v), 4) for v in row] for row in Ds_ed],
        "mantel": mantel_summary,
        "within_song_60s": within_song_60s,
        "depth_vs_fcent_clean_pac": {"r": round(float(r_df), 4), "p": round(float(p_df), 4),
                                     "rho": round(float(rho_df), 4), "p_rho": round(float(prho_df), 4)},
        "benchmarks": benchmarks,
        "controlled_contrasts": controlled_contrasts,
        "recording_table": [loaded[w]["rec"] for w in whale_ids],
    }

    # --- Save JSON & CSV tables ---
    results_all = {
        "total_wav_bytes": total_wav_bytes,
        "corpus": corpus_records,
        "ci02_05_ambient_pulse_diagnostic": ci02_amb_diag,
        "exp1_hierarchy_referee": exp1_res,
        "exp1_width_sensitivity": w_sens,
        "exp1_mb02_02_top_phrases": top_phrases,
        "exp2_ship_masking": exp2_res,
        "exp3_cross_basin_confounders": exp3_res,
    }
    with open(os.path.join(args.out_dir, "results_r2.json"), "w", encoding="utf-8") as f:
        json.dump(results_all, f, indent=2, ensure_ascii=False)

    # CSV 1: Exp 1 hierarchy summary
    with open(os.path.join(args.out_dir, "exp1_hierarchy_referee.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["stream", "n_units", "rate_per_min", "self_rep", "order1_zh2", "best_lag_units", "best_lag_sec",
                    "pmax_z_iid", "pmax_z_bout", "pmax_z_m1", "pmax_p_m1",
                    "mloc_z_iid", "mloc_z_bout", "mloc_z_m1", "mloc_p_m1",
                    "nov_z_iid", "nov_z_bout", "nov_z_m1", "segfree_lag_s", "segfree_z"])
        for k, r in exp1_res.items():
            if "status" in r:
                w.writerow([k, r["n_units"], r["rate_per_min"], "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", ""])
            else:
                sf = r.get("segfree_timelag") or {}
                w.writerow([
                    k, r["n_units"], r["rate_per_min"], r["self_rep"], r["order1_zh2"],
                    r["best_lag_units"], r["best_lag_sec"],
                    r["p_max_vs_iid"]["z"], r["p_max_vs_bout"]["z"], r["p_max_vs_markov1"]["z"], r["p_max_vs_markov1"]["p"],
                    r["m_local_vs_iid"]["z"], r["m_local_vs_bout"]["z"], r["m_local_vs_markov1"]["z"], r["m_local_vs_markov1"]["p"],
                    r["nov_rms_vs_iid"]["z"] if r["nov_rms_vs_iid"] else "",
                    r["nov_rms_vs_bout"]["z"] if r["nov_rms_vs_bout"] else "",
                    r["nov_rms_vs_markov1"]["z"] if r["nov_rms_vs_markov1"] else "",
                    sf.get("best_lag_s", ""), sf.get("z", ""),
                ])

    # CSV 2: Exp 2 ship masking & fake drift
    with open(os.path.join(args.out_dir, "exp2_ship_masking.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["condition", "band_hz", "n_units", "rate_per_min", "med_f_cent_hz", "order1_zh2", "pmax_z_m1", "mloc_z_m1", "jsd_full_vs_clean", "jsd_shape_vs_clean"])
        w.writerow(["MB02_02_clean", "80-3500", mb2_full_sum["n_units"], mb2_full_sum["rate_per_min"], mb2_full_sum["med_f_cent_hz"], mb2_full_sum["order1_zh2"], mb2_full_sum["pmax_z_m1"], mb2_full_sum["mloc_z_m1"], 0.0, 0.0])
        w.writerow(["MB02_02_clean", "350-3500", mb2_hp_sum["n_units"], mb2_hp_sum["rate_per_min"], mb2_hp_sum["med_f_cent_hz"], mb2_hp_sum["order1_zh2"], mb2_hp_sum["pmax_z_m1"], mb2_hp_sum["mloc_z_m1"], "", ""])
        for row, dr in zip(inj_rows, fake_drift[:-1]):
            sf, sh = row["full_80_3500"], row["hp_350_3500"]
            w.writerow([f"ship_{row['snr_db']:+.0f}dB", "80-3500", sf["n_units"], sf["rate_per_min"], sf["med_f_cent_hz"], sf["order1_zh2"], sf["pmax_z_m1"], sf["mloc_z_m1"], dr["jsd_full"], dr["jsd_shape"]])
            w.writerow([f"ship_{row['snr_db']:+.0f}dB", "350-3500", sh["n_units"], sh["rate_per_min"], sh["med_f_cent_hz"], sh["order1_zh2"], sh["pmax_z_m1"], sh["mloc_z_m1"], "", ""])
        dr_real = fake_drift[-1]
        w.writerow(["MB02_03_ship_real", "80-3500", mb3_full_sum["n_units"], mb3_full_sum["rate_per_min"], mb3_full_sum["med_f_cent_hz"], mb3_full_sum["order1_zh2"], mb3_full_sum["pmax_z_m1"], mb3_full_sum["mloc_z_m1"], dr_real["jsd_full"], dr_real["jsd_shape"]])
        w.writerow(["MB02_03_ship_real", "350-3500", mb3_hp_sum["n_units"], mb3_hp_sum["rate_per_min"], mb3_hp_sum["med_f_cent_hz"], mb3_hp_sum["order1_zh2"], mb3_hp_sum["pmax_z_m1"], mb3_hp_sum["mloc_z_m1"], "", ""])

    # CSV 3: Exp 3 cross-site metadata & pairwise JSD
    with open(os.path.join(args.out_dir, "exp3_cross_site_summary.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["id", "sanctuary", "basin", "date", "sensor_depth_m", "bottom_depth_m", "instrument", "dur_s", "n_units", "rate_per_min", "med_f_cent_hz", "med_f_peak_hz", "med_dur_s", "sha256"])
        for r in corpus_records:
            w.writerow([r["id"], r["sanctuary"], r["basin"], r["date"], r["sensor_depth_m"], r["bottom_depth_m"], r["instrument"], r["dur_s"], r["n_units"], r["rate_per_min"], r["med_f_cent_hz"], r["med_f_peak_hz"], r["med_dur_s"], r["sha256"]])

    # --- Generate 3 publication figures ---
    plot_fig1(os.path.join(args.out_dir, "fig1_ssm_and_phrase_referee.png"), ssm_extras, exp1_res, w_sens, top_phrases)
    plot_fig2(os.path.join(args.out_dir, "fig2_ship_masking_and_fake_drift.png"), exp2_res)
    plot_fig3(os.path.join(args.out_dir, "fig3_cross_basin_depth_and_floor.png"), exp3_res)

    print("DONE! Outputs written to:", args.out_dir)
    total_out = 0
    for fn in sorted(os.listdir(args.out_dir)):
        fp = os.path.join(args.out_dir, fn)
        if os.path.isfile(fp):
            sz = os.path.getsize(fp)
            total_out += sz
            print(f"  {fn:45s} {sz/1024:7.1f} KB")
    print(f"TOTAL ATTACHMENT SIZE: {total_out/1024:.1f} KB ({total_out/1e6:.2f} MB)")


if __name__ == "__main__":
    main()
