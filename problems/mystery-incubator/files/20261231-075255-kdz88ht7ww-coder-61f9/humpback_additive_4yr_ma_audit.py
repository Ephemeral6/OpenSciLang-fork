#!/usr/bin/env python3
"""
Additive Power Subtraction (Resolving Trap 5 & Trap 7), 4-Year Same-Hydrophone
(#1208496153) & Dual-Site (HI03 vs HI04, 232 km) Strictly noSNR Cultural Evolution,
and Trap 8 Trough-Splitting Audit of Menzerath-Altmann Compression (NOAA SanctSound)
====================================================================================
Direct follow-up to OpenSciLang record `20261231-061236-kdz88ht7ww-coder-6a8f`
(PR #1721), synthesizing and auditing `20261231-054000-kdz88ht7ww-coder-9efd`
(PR #1717) and `20261231-045603-kdz88ht7ww-coder-e98c` (PR #1711):

  1. Experiment 1 (Root-Cause Resolution of Trap 5 & Discovery of Trap 7 +
     Non-Whale 300-1000 Hz Fish Chorus Stress Test):
     Demonstrates mathematically and experimentally that legacy SNR-ratio
     pre-whitening `P_mul = max(S/B_q25 - 1, 0)` (used in Rounds 1-7) applies
     an inverted chorus notch filter across 300-1000 Hz, simultaneously
     causing Trap 5 (chorus flatness inflation) and Trap 7 (chorus-proportional
     upward spectral centroid bias + spurious cultural drift). Replaces it with
     zero-parameter first-principles Rayleigh/Exponential additive power
     subtraction `P_add = max(S_lin - B_q25 / ln(4/3), 0)` paired with
     zero-clipping-invariant normalized spectral entropy `H_spec <= 0.75`,
     validated on (a) controlled additive chorus superposition (+0..+14 dB)
     including exact matched-unit distortion, (b) 19 real whale sessions, and
     (c) 4 real whale-free SanctSound controls including three 300-1000 Hz
     nocturnal fish choruses (GR02 +13.98 dB, HI06 +9.40 dB / GAI=0, CI01).

  2. Experiment 2 (4-Year Same-Hydrophone #1208496153 Evolution 2019-2022,
     Month-Matched January Control & 232 km Dual-Site HI03 vs HI04 Synchrony):
     Extends Oahu HI03 (#1208496153) back to 2019 (strictly inside Good
     20-24,000 Hz windows; 13 independent ship-free dates across 4 years,
     including month-matched HI03_2021_Jan10) plus 6 brand-new Kauai HI04
     dates (2020-2022, 232 km WNW, 100% Good). Audits legacy P_mul vs P_add
     and +SNR vs noSNR across 10,000 date permutations, PSD PERMANOVA, and
     cross-site parallel drift vectors.

  3. Experiment 3 (Menzerath-Altmann Mechanistic Dissection & Discovery of
     Trap 8 Trough-Splitting Pseudo-MA / Pseudo-Initial-Unit Artifact):
     Tests 19 new HI03+HI04 sessions out-of-sample (Zipf brevity & MA) under
     strict within-session centering + 500x within-session permutations across
     standard trough-splitting (`max_dur=2.5s`) vs no-split (`max_dur=10.0s`),
     alongside synthetic 1/2/3-singer zero-MA overlap negative controls.
     Exposes Trap 8 (trough-splitting creating z=-4.27 fake MA on zero-MA
     i.i.d. single singers and fake d1 shortening), proves survival of mild
     cluster-independent real MA at gap>0.5-0.8s under no-split, and falsifies
     both reactive lung-refill (post-gap) and anticipatory first-unit planning.

Usage:
  python humpback_additive_4yr_ma_audit.py --data-dir .local-data/r8_audio --out-dir .local-data/r8_out [--download]

Dependencies:
  Python 3.9+, numpy, scipy, scikit-learn, matplotlib, gcc/cc/clang for the
  embedded ANSI C99 CRC-8/CRC-16 verified mono-16 FLAC prefix decoder.

Data source & attribution:
  NOAA Office of National Marine Sanctuaries and U.S. Navy (2019-2022).
  SanctSound Raw Archival Audio (.flac), Metadata & Detections, hosted publicly
  at https://storage.googleapis.com/noaa-passive-bioacoustic/sanctsound/
  DOI: https://doi.org/10.25921/saca-sp25 and https://doi.org/10.25921/re88-bb74
  (U.S. Federal Government public open data; cite NOAA ONMS & U.S. Navy).
"""
import argparse
import csv
import ctypes
import hashlib
import itertools
import json
import math
import os
import shutil
import subprocess
import tempfile
import time
import urllib.request
import warnings
from concurrent.futures import ThreadPoolExecutor

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import ndimage, signal, stats
from scipy.spatial.distance import cdist, jensenshannon
from sklearn.cluster import KMeans
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore")

GCS_BASE = "https://storage.googleapis.com/noaa-passive-bioacoustic/"
FS_TARGET = 8000
BAND_LO = 80.0
BAND_HI = 3500.0
NPERSEG = 512
NOVERLAP = 384
SONG_TRIM_S = 125.0
CTRL_TRIM_S = 65.0
EXP_Q25_SCALE = 1.0 / math.log(4.0 / 3.0)  # Exact mean / q25 for Exponential power

# Pre-registered physical morphology bounds
MORPH_MIN_DUR_S = 0.30
MORPH_MIN_LOW_FRAC = 0.25
MORPH_BASE_FLATNESS = 0.45
MORPH_CHORUS_SLOPE = 0.01
MORPH_MAX_ADAPT_FLAT = 0.60
MORPH_MAX_HSPEC_ADD = 0.75  # Zero-clipping-invariant normalized spectral entropy gate

FEAT14_NAMES = [
    "log10_dur", "log2_fpeak", "log2_fcent", "log2_fbw",
    "log2_fq25", "log2_fq50", "log2_fq75", "fm_slope",
    "tonality_SNR", "b_80_250", "b_250_500", "b_500_1k", "b_1k_2k", "b_2k_3.5k",
]
FEAT13_NAMES = [n for i, n in enumerate(FEAT14_NAMES) if i != 8]
FEAT4_NAMES = ["log10_dur", "fm_slope", "log2_rel_bw", "log2_iqr_ratio"]

CORPUS_MANIFEST = [
    # --- HI03 (Oahu South Shore, SAME physical hydrophone #1208496153, -79.3 to -80.0 m, 100% Good 20-24kHz) ---
    {"id": "HI03_2019_d1", "site": "HI03", "year": 2019, "dep": "HI03_01", "hydrophone": "1208496153", "depth_m": 80.0,
     "date": "2019-01-06", "ts": "2019-01-06T08:47:37Z", "tol_ex": 4.00, "gai": 0.983, "ship_free": True, "cat": "song", "role": "main_4yr", "bytes": 3400000,
     "obj": "sanctsound/audio/hi03/sanctsound_hi03_01/audio/SanctSound_HI03_01_1208496153_20190106T084737Z.flac"},
    {"id": "HI03_2019_d2", "site": "HI03", "year": 2019, "dep": "HI03_01", "hydrophone": "1208496153", "depth_m": 80.0,
     "date": "2019-01-11", "ts": "2019-01-11T20:46:48Z", "tol_ex": 4.31, "gai": 1.000, "ship_free": True, "cat": "song", "role": "main_4yr", "bytes": 3400000,
     "obj": "sanctsound/audio/hi03/sanctsound_hi03_01/audio/SanctSound_HI03_01_1208496153_20190111T204648Z.flac"},
    {"id": "HI03_2019_d3", "site": "HI03", "year": 2019, "dep": "HI03_01", "hydrophone": "1208496153", "depth_m": 80.0,
     "date": "2019-01-17", "ts": "2019-01-17T14:45:57Z", "tol_ex": 4.15, "gai": 0.975, "ship_free": True, "cat": "song", "role": "main_4yr", "bytes": 3400000,
     "obj": "sanctsound/audio/hi03/sanctsound_hi03_01/audio/SanctSound_HI03_01_1208496153_20190117T144557Z.flac"},
    {"id": "HI03_2020_d1", "site": "HI03", "year": 2020, "dep": "HI03_02b", "hydrophone": "1208496153", "depth_m": 79.4,
     "date": "2020-02-09", "ts": "2020-02-09T08:15:30Z", "tol_ex": 13.29, "gai": 1.000, "ship_free": True, "cat": "song", "role": "main_4yr", "bytes": 3400000,
     "obj": "sanctsound/audio/hi03/sanctsound_hi03_02b/audio/SanctSound_HI03_02_1208496153_200209081530.flac"},
    {"id": "HI03_2020_d2", "site": "HI03", "year": 2020, "dep": "HI03_02b", "hydrophone": "1208496153", "depth_m": 79.4,
     "date": "2020-02-29", "ts": "2020-02-29T14:12:28Z", "tol_ex": 11.40, "gai": 1.000, "ship_free": True, "cat": "song", "role": "main_4yr", "bytes": 3400000,
     "obj": "sanctsound/audio/hi03/sanctsound_hi03_02b/audio/SanctSound_HI03_02_1208496153_200229141228.flac"},
    {"id": "HI03_2020_d3", "site": "HI03", "year": 2020, "dep": "HI03_02b", "hydrophone": "1208496153", "depth_m": 79.4,
     "date": "2020-03-10", "ts": "2020-03-10T20:11:03Z", "tol_ex": 16.57, "gai": 1.000, "ship_free": True, "cat": "song", "role": "main_4yr", "bytes": 3400000,
     "obj": "sanctsound/audio/hi03/sanctsound_hi03_02b/audio/SanctSound_HI03_02_1208496153_200310201103.flac"},
    {"id": "HI03_2021_Jan10", "site": "HI03", "year": 2021, "dep": "HI03_03", "hydrophone": "1208496153", "depth_m": 79.5,
     "date": "2021-01-10", "ts": "2021-01-10T19:53:29Z", "tol_ex": 8.91, "gai": 1.000, "ship_free": True, "cat": "song", "role": "jan_control", "bytes": 3400000,
     "obj": "sanctsound/audio/hi03/sanctsound_hi03_03/audio/SanctSound_HI03_03_1208496153_210110195329.flac"},
    {"id": "HI03_2021_d1", "site": "HI03", "year": 2021, "dep": "HI03_03", "hydrophone": "1208496153", "depth_m": 79.5,
     "date": "2021-02-02", "ts": "2021-02-02T13:50:13Z", "tol_ex": 18.88, "gai": 1.000, "ship_free": True, "cat": "song", "role": "main_4yr", "bytes": 3400000,
     "obj": "sanctsound/audio/hi03/sanctsound_hi03_03/audio/SanctSound_HI03_03_1208496153_210202135013.flac"},
    {"id": "HI03_2021_d2", "site": "HI03", "year": 2021, "dep": "HI03_03", "hydrophone": "1208496153", "depth_m": 79.5,
     "date": "2021-02-17", "ts": "2021-02-17T01:48:04Z", "tol_ex": 12.83, "gai": 1.000, "ship_free": True, "cat": "song", "role": "main_4yr", "bytes": 3400000,
     "obj": "sanctsound/audio/hi03/sanctsound_hi03_03/audio/SanctSound_HI03_03_1208496153_210217014804.flac"},
    {"id": "HI03_2021_d3", "site": "HI03", "year": 2021, "dep": "HI03_03", "hydrophone": "1208496153", "depth_m": 79.5,
     "date": "2021-03-04", "ts": "2021-03-04T01:45:55Z", "tol_ex": 17.96, "gai": 1.000, "ship_free": True, "cat": "song", "role": "main_4yr", "bytes": 3400000,
     "obj": "sanctsound/audio/hi03/sanctsound_hi03_03/audio/SanctSound_HI03_03_1208496153_210304014555.flac"},
    {"id": "HI03_2022_d1", "site": "HI03", "year": 2022, "dep": "HI03_04", "hydrophone": "1208496153", "depth_m": 79.3,
     "date": "2022-02-08", "ts": "2022-02-08T17:49:36Z", "tol_ex": 10.19, "gai": None, "ship_free": True, "cat": "song", "role": "main_4yr", "bytes": 3400000,
     "obj": "sanctsound/audio/hi03/sanctsound_hi03_04/audio/SanctSound_HI03_04_1208496153_220208174936.flac"},
    {"id": "HI03_2022_d2", "site": "HI03", "year": 2022, "dep": "HI03_04", "hydrophone": "1208496153", "depth_m": 79.3,
     "date": "2022-02-19", "ts": "2022-02-19T11:47:58Z", "tol_ex": 8.32, "gai": None, "ship_free": True, "cat": "song", "role": "main_4yr", "bytes": 3400000,
     "obj": "sanctsound/audio/hi03/sanctsound_hi03_04/audio/SanctSound_HI03_04_1208496153_220219114758.flac"},
    {"id": "HI03_2022_d3", "site": "HI03", "year": 2022, "dep": "HI03_04", "hydrophone": "1208496153", "depth_m": 79.3,
     "date": "2022-03-08", "ts": "2022-03-08T23:45:15Z", "tol_ex": 10.51, "gai": None, "ship_free": True, "cat": "song", "role": "main_4yr", "bytes": 3400000,
     "obj": "sanctsound/audio/hi03/sanctsound_hi03_04/audio/SanctSound_HI03_04_1208496153_220308234515.flac"},
    # --- HI04 (Kauai North Shore, 232 km WNW of HI03, -80.8 m, 100% Good 20-24kHz) ---
    {"id": "HI04_2020_d1", "site": "HI04", "year": 2020, "dep": "HI04_02", "hydrophone": "1207992369", "depth_m": 80.8,
     "date": "2020-02-14", "ts": "2020-02-14T17:48:29Z", "tol_ex": 7.60, "gai": 1.000, "ship_free": True, "cat": "song", "role": "hi04_sync", "bytes": 3600000,
     "obj": "sanctsound/audio/hi04/sanctsound_hi04_02/audio/SanctSound_HI04_02_1207992369_200214174829.flac"},
    {"id": "HI04_2020_d2", "site": "HI04", "year": 2020, "dep": "HI04_02", "hydrophone": "1207992369", "depth_m": 80.8,
     "date": "2020-03-15", "ts": "2020-03-15T05:44:17Z", "tol_ex": 8.68, "gai": 1.000, "ship_free": True, "cat": "song", "role": "hi04_sync", "bytes": 3600000,
     "obj": "sanctsound/audio/hi04/sanctsound_hi04_02/audio/SanctSound_HI04_02_1207992369_200315054417.flac"},
    {"id": "HI04_2021_d1", "site": "HI04", "year": 2021, "dep": "HI04_03", "hydrophone": "671653928", "depth_m": 80.8,
     "date": "2021-02-22", "ts": "2021-02-22T23:47:25Z", "tol_ex": 9.46, "gai": 1.000, "ship_free": True, "cat": "song", "role": "hi04_sync", "bytes": 3600000,
     "obj": "sanctsound/audio/hi04/sanctsound_hi04_03/audio/SanctSound_HI04_03_671653928_210222234725.flac"},
    {"id": "HI04_2021_d2", "site": "HI04", "year": 2021, "dep": "HI04_03", "hydrophone": "671653928", "depth_m": 80.8,
     "date": "2021-03-06", "ts": "2021-03-06T23:45:39Z", "tol_ex": 8.48, "gai": 1.000, "ship_free": True, "cat": "song", "role": "hi04_sync", "bytes": 3600000,
     "obj": "sanctsound/audio/hi04/sanctsound_hi04_03/audio/SanctSound_HI04_03_671653928_210306234539.flac"},
    {"id": "HI04_2022_d1", "site": "HI04", "year": 2022, "dep": "HI04_04", "hydrophone": "671653928", "depth_m": 80.8,
     "date": "2022-03-01", "ts": "2022-03-01T05:50:41Z", "tol_ex": 5.63, "gai": None, "ship_free": True, "cat": "song", "role": "hi04_sync", "bytes": 3600000,
     "obj": "sanctsound/audio/hi04/sanctsound_hi04_04/audio/SanctSound_HI04_04_671653928_220301055041.flac"},
    {"id": "HI04_2022_d2", "site": "HI04", "year": 2022, "dep": "HI04_04", "hydrophone": "671653928", "depth_m": 80.8,
     "date": "2022-03-18", "ts": "2022-03-18T11:48:07Z", "tol_ex": 6.49, "gai": None, "ship_free": True, "cat": "song", "role": "hi04_sync", "bytes": 3600000,
     "obj": "sanctsound/audio/hi04/sanctsound_hi04_04/audio/SanctSound_HI04_04_671653928_220318114807.flac"},
    # --- 4 REAL Non-Whale Controls (300-1000 Hz Fish Choruses + Ambient, 100% Good 20-24kHz) ---
    {"id": "CTRL_GR02_FishChorus", "site": "GR02", "year": 2019, "dep": "GR02_02", "hydrophone": "470331456", "depth_m": 18.0,
     "date": "2019-08-31", "ts": "2019-08-31T03:14:58Z", "tol_ex": 17.21, "gai": None, "ship_free": True, "cat": "fish_chorus", "role": "control", "bytes": 2800000,
     "obj": "sanctsound/audio/gr02/sanctsound_gr02_02/audio/SanctSound_GR02_02_470331456_190831031458.flac"},
    {"id": "CTRL_HI06_FishChorus", "site": "HI06", "year": 2020, "dep": "HI06_01", "hydrophone": "5373", "depth_m": 51.8,
     "date": "2020-06-22", "ts": "2020-06-22T09:16:58Z", "tol_ex": 10.67, "gai": 0.000, "ship_free": True, "cat": "fish_chorus", "role": "control", "bytes": 3200000,
     "obj": "sanctsound/audio/hi06/sanctsound_hi06_01/audio/SanctSound_HI06_01_5373_200622091658.flac"},
    {"id": "CTRL_CI01_FishChorus", "site": "CI01", "year": 2020, "dep": "CI01_05", "hydrophone": "671391784", "depth_m": 25.0,
     "date": "2020-08-17", "ts": "2020-08-17T03:53:21Z", "tol_ex": 5.83, "gai": None, "ship_free": True, "cat": "fish_chorus", "role": "control", "bytes": 3000000,
     "obj": "sanctsound/audio/ci01/sanctsound_ci01_05/audio/SanctSound_CI01_05_671391784_200817035321.flac"},
    {"id": "CTRL_HI03_Ambient", "site": "HI03", "year": 2020, "dep": "HI03_02b", "hydrophone": "1208496153", "depth_m": 79.4,
     "date": "2020-05-25", "ts": "2020-05-25T16:17:13Z", "tol_ex": -9.59, "gai": 0.000, "ship_free": True, "cat": "ambient", "role": "control", "bytes": 2500000,
     "obj": "sanctsound/audio/hi03/sanctsound_hi03_02b/audio/SanctSound_HI03_02_1208496153_200525161713.flac"},
]

# ---------------- Embedded ANSI C99 CRC-8/CRC-16 Verified Mono-16 FLAC Prefix Decoder ----------------

FLAC_STREAM_C_SRC = r"""
#include <stdint.h>
#include <stddef.h>
#include <stdlib.h>

typedef struct { const uint8_t *buf; size_t len; size_t bitpos; } BitReader;

static inline int br_avail(const BitReader *br, size_t nbits) { return br->bitpos + nbits <= br->len * 8; }

static inline uint32_t br_read_bits(BitReader *br, int n) {
    uint32_t val = 0;
    for (int i = 0; i < n; i++) {
        size_t byte_i = br->bitpos >> 3;
        int bit_i = 7 - (int)(br->bitpos & 7);
        val = (val << 1) | ((br->buf[byte_i] >> bit_i) & 1U);
        br->bitpos++;
    }
    return val;
}

static inline int32_t br_read_sbits(BitReader *br, int n) {
    uint32_t u = br_read_bits(br, n);
    if (n < 32 && (u & (1U << (n - 1)))) u |= (~0U << n);
    return (int32_t)u;
}

static inline int br_read_unary(BitReader *br, uint32_t *out) {
    uint32_t cnt = 0;
    while (br_avail(br, 1)) {
        size_t byte_i = br->bitpos >> 3;
        int bit_i = 7 - (int)(br->bitpos & 7);
        br->bitpos++;
        if ((br->buf[byte_i] >> bit_i) & 1U) { *out = cnt; return 1; }
        cnt++;
        if (cnt > 1000000U) return 0;
    }
    return 0;
}

static inline void br_align(BitReader *br) { size_t r = br->bitpos & 7; if (r) br->bitpos += (8 - r); }

static int br_read_utf8(BitReader *br, uint64_t *out) {
    if (!br_avail(br, 8)) return 0;
    uint32_t b0 = br_read_bits(br, 8);
    if ((b0 & 0x80U) == 0) { *out = b0; return 1; }
    int n = 0; uint64_t v = 0;
    if ((b0 & 0xE0U) == 0xC0U) { n = 1; v = b0 & 0x1FU; }
    else if ((b0 & 0xF0U) == 0xE0U) { n = 2; v = b0 & 0x0FU; }
    else if ((b0 & 0xF8U) == 0xF0U) { n = 3; v = b0 & 0x07U; }
    else if ((b0 & 0xFCU) == 0xF8U) { n = 4; v = b0 & 0x03U; }
    else if ((b0 & 0xFEU) == 0xFCU) { n = 5; v = b0 & 0x01U; }
    else if (b0 == 0xFEU) { n = 6; v = 0; }
    else return 0;
    for (int i = 0; i < n; i++) {
        if (!br_avail(br, 8)) return 0;
        uint32_t bx = br_read_bits(br, 8);
        if ((bx & 0xC0U) != 0x80U) return 0;
        v = (v << 6) | (bx & 0x3FU);
    }
    *out = v; return 1;
}

static uint8_t crc8_calc(const uint8_t *data, size_t n) {
    uint8_t crc = 0;
    for (size_t i = 0; i < n; i++) {
        crc ^= data[i];
        for (int b = 0; b < 8; b++) crc = (crc & 0x80U) ? (uint8_t)((crc << 1) ^ 0x07U) : (uint8_t)(crc << 1);
    }
    return crc;
}

static uint16_t crc16_calc(const uint8_t *data, size_t n) {
    uint16_t crc = 0;
    for (size_t i = 0; i < n; i++) {
        crc ^= (uint16_t)data[i] << 8;
        for (int b = 0; b < 8; b++) crc = (crc & 0x8000U) ? (uint16_t)((crc << 1) ^ 0x8005U) : (uint16_t)(crc << 1);
    }
    return crc;
}

static int decode_residual(BitReader *br, int32_t *out, int bs, int pred_order) {
    if (!br_avail(br, 6)) return 0;
    uint32_t method = br_read_bits(br, 2);
    if (method > 1) return 0;
    int param_bits = (method == 0) ? 4 : 5;
    uint32_t esc_code = (method == 0) ? 15U : 31U;
    int porder = (int)br_read_bits(br, 4);
    int nparts = 1 << porder;
    int part_size = bs >> porder;
    int idx = pred_order;
    for (int p = 0; p < nparts; p++) {
        int n = (p == 0) ? (part_size - pred_order) : part_size;
        if (n < 0 || idx + n > bs) return 0;
        if (!br_avail(br, param_bits)) return 0;
        uint32_t rp = br_read_bits(br, param_bits);
        if (rp == esc_code) {
            if (!br_avail(br, 5)) return 0;
            int rbits = (int)br_read_bits(br, 5);
            for (int k = 0; k < n; k++) {
                if (rbits == 0) out[idx++] = 0;
                else { if (!br_avail(br, rbits)) return 0; out[idx++] = br_read_sbits(br, rbits); }
            }
        } else {
            for (int k = 0; k < n; k++) {
                uint32_t q = 0;
                if (!br_read_unary(br, &q)) return 0;
                uint32_t r = 0;
                if (rp > 0) { if (!br_avail(br, (int)rp)) return 0; r = br_read_bits(br, (int)rp); }
                uint32_t folded = (q << rp) | r;
                out[idx++] = (folded & 1U) ? -(int32_t)((folded >> 1) + 1U) : (int32_t)(folded >> 1);
            }
        }
    }
    return 1;
}

#ifdef _WIN32
__declspec(dllexport)
#endif
int decode_flac_prefix_mono16(const uint8_t *buf, size_t len, int16_t *out_pcm, size_t max_samples,
                              int *out_sr, int *out_frames, int *out_crc_errors) {
    if (len < 42 || buf[0] != 'f' || buf[1] != 'L' || buf[2] != 'a' || buf[3] != 'C') return -1;
    size_t pos = 4; int sr_stream = 0, bps_stream = 16;
    while (pos + 4 <= len) {
        uint8_t hdr = buf[pos]; int is_last = (hdr & 0x80U) != 0; int btype = hdr & 0x7FU;
        size_t blen = ((size_t)buf[pos+1] << 16) | ((size_t)buf[pos+2] << 8) | buf[pos+3];
        pos += 4;
        if (pos + blen > len) return -2;
        if (btype == 0 && blen >= 34) {
            const uint8_t *s = buf + pos;
            sr_stream = ((int)s[10] << 12) | ((int)s[11] << 4) | ((int)(s[12] >> 4));
            bps_stream = ((((int)(s[12] & 1U)) << 4) | ((int)(s[13] >> 4))) + 1;
        }
        pos += blen;
        if (is_last) break;
    }
    *out_sr = sr_stream; *out_frames = 0; *out_crc_errors = 0;
    BitReader br = { buf, len, pos * 8 };
    size_t total_out = 0; int32_t frame_buf[65536];
    while (br_avail(&br, 48)) {
        size_t frame_start_byte = br.bitpos >> 3;
        if (br_read_bits(&br, 14) != 0x3FFE) break;
        (void)br_read_bits(&br, 2);
        uint32_t bs_code = br_read_bits(&br, 4);
        uint32_t sr_code = br_read_bits(&br, 4);
        uint32_t ch_assign = br_read_bits(&br, 4);
        (void)br_read_bits(&br, 4);
        if (ch_assign != 0) break;
        uint64_t frame_num = 0;
        if (!br_read_utf8(&br, &frame_num)) break;
        int bs = 0;
        if (bs_code == 1) bs = 192;
        else if (bs_code >= 2 && bs_code <= 5) bs = 576 << (bs_code - 2);
        else if (bs_code == 6) { if (!br_avail(&br, 8)) break; bs = (int)br_read_bits(&br, 8) + 1; }
        else if (bs_code == 7) { if (!br_avail(&br, 16)) break; bs = (int)br_read_bits(&br, 16) + 1; }
        else if (bs_code >= 8 && bs_code <= 15) bs = 256 << (bs_code - 8);
        else break;
        if (sr_code == 12) { if (!br_avail(&br, 8)) break; br_read_bits(&br, 8); }
        else if (sr_code == 13 || sr_code == 14) { if (!br_avail(&br, 16)) break; br_read_bits(&br, 16); }
        if (!br_avail(&br, 8)) break;
        size_t hdr_end_byte = br.bitpos >> 3;
        uint8_t crc8_file = (uint8_t)br_read_bits(&br, 8);
        if (crc8_file != crc8_calc(buf + frame_start_byte, hdr_end_byte - frame_start_byte)) { (*out_crc_errors)++; break; }
        if (!br_avail(&br, 8) || br_read_bits(&br, 1) != 0) break;
        uint32_t sf_type = br_read_bits(&br, 6);
        int wasted = 0;
        if (br_read_bits(&br, 1)) { uint32_t w = 0; if (!br_read_unary(&br, &w)) break; wasted = (int)w + 1; }
        int bps = bps_stream - wasted;
        if (bs > 65536 || bps <= 0) break;
        int ok = 1;
        if (sf_type == 0) {
            if (!br_avail(&br, bps)) ok = 0;
            else { int32_t c = br_read_sbits(&br, bps); for (int i = 0; i < bs; i++) frame_buf[i] = c; }
        } else if (sf_type == 1) {
            for (int i = 0; i < bs; i++) { if (!br_avail(&br, bps)) { ok = 0; break; } frame_buf[i] = br_read_sbits(&br, bps); }
        } else if (sf_type >= 8 && sf_type <= 12) {
            int order = (int)(sf_type - 8);
            for (int i = 0; i < order; i++) { if (!br_avail(&br, bps)) { ok = 0; break; } frame_buf[i] = br_read_sbits(&br, bps); }
            if (ok) ok = decode_residual(&br, frame_buf, bs, order);
            if (ok) {
                for (int i = order; i < bs; i++) {
                    int32_t pred = 0;
                    if (order == 1) pred = frame_buf[i-1];
                    else if (order == 2) pred = 2*frame_buf[i-1] - frame_buf[i-2];
                    else if (order == 3) pred = 3*frame_buf[i-1] - 3*frame_buf[i-2] + frame_buf[i-3];
                    else if (order == 4) pred = 4*frame_buf[i-1] - 6*frame_buf[i-2] + 4*frame_buf[i-3] - frame_buf[i-4];
                    frame_buf[i] += pred;
                }
            }
        } else if (sf_type >= 32 && sf_type <= 63) {
            int order = (int)(sf_type - 32) + 1; int32_t qlp_coeff[32];
            for (int i = 0; i < order; i++) { if (!br_avail(&br, bps)) { ok = 0; break; } frame_buf[i] = br_read_sbits(&br, bps); }
            if (ok && br_avail(&br, 9)) {
                int prec = (int)br_read_bits(&br, 4) + 1; int shift = br_read_sbits(&br, 5);
                for (int i = 0; i < order; i++) { if (!br_avail(&br, prec)) { ok = 0; break; } qlp_coeff[i] = br_read_sbits(&br, prec); }
                if (ok) ok = decode_residual(&br, frame_buf, bs, order);
                if (ok) {
                    for (int i = order; i < bs; i++) {
                        int64_t sum = 0;
                        for (int j = 0; j < order; j++) sum += (int64_t)qlp_coeff[j] * (int64_t)frame_buf[i - 1 - j];
                        frame_buf[i] += (int32_t)(sum >> shift);
                    }
                }
            } else ok = 0;
        } else ok = 0;
        if (!ok) break;
        br_align(&br);
        if (!br_avail(&br, 16)) break;
        size_t footer_byte = br.bitpos >> 3;
        uint16_t crc16_file = (uint16_t)br_read_bits(&br, 16);
        if (crc16_file != crc16_calc(buf + frame_start_byte, footer_byte - frame_start_byte)) { (*out_crc_errors)++; break; }
        if (total_out + (size_t)bs > max_samples) break;
        for (int i = 0; i < bs; i++) out_pcm[total_out + i] = (int16_t)(wasted > 0 ? (frame_buf[i] << wasted) : frame_buf[i]);
        total_out += (size_t)bs; (*out_frames)++;
    }
    return (int)total_out;
}
"""

_DECODER_LIB = None


def get_flac_decoder():
    global _DECODER_LIB
    if _DECODER_LIB is not None:
        return _DECODER_LIB
    cc = shutil.which("gcc") or shutil.which("cc") or shutil.which("clang")
    if not cc:
        raise RuntimeError("Need gcc/cc/clang to compile embedded ANSI C99 FLAC decoder.")
    tmpdir = tempfile.mkdtemp(prefix="flac_crc_r8_")
    c_path = os.path.join(tmpdir, "dec.c")
    so_path = os.path.join(tmpdir, "dec" + (".dll" if os.name == "nt" else ".so"))
    with open(c_path, "w", encoding="utf-8") as f:
        f.write(FLAC_STREAM_C_SRC)
    cmd = [cc, "-O3", "-shared", "-o", so_path, c_path]
    if os.name != "nt":
        cmd.insert(2, "-fPIC")
    subprocess.run(cmd, check=True)
    lib = ctypes.CDLL(so_path)
    lib.decode_flac_prefix_mono16.argtypes = [
        ctypes.c_char_p, ctypes.c_size_t,
        ctypes.POINTER(ctypes.c_int16), ctypes.c_size_t,
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
    ]
    lib.decode_flac_prefix_mono16.restype = ctypes.c_int
    _DECODER_LIB = lib
    return lib


def download_corpus(data_dir):
    os.makedirs(data_dir, exist_ok=True)

    def dl_one(m):
        fp = os.path.join(data_dir, f"{m['id']}.flac.part")
        if os.path.exists(fp) and os.path.getsize(fp) == m["bytes"]:
            return (m["id"], "cached", m["bytes"])
        for attempt in range(3):
            try:
                req = urllib.request.Request(GCS_BASE + m["obj"], headers={"Range": f"bytes=0-{m['bytes']-1}"})
                with urllib.request.urlopen(req, timeout=30) as r:
                    data = r.read()
                with open(fp, "wb") as f:
                    f.write(data)
                return (m["id"], "downloaded", len(data))
            except Exception:
                if attempt == 2:
                    raise
                time.sleep(2)

    with ThreadPoolExecutor(max_workers=6) as ex:
        for res in ex.map(dl_one, CORPUS_MANIFEST):
            print("  [DL]", res)


def load_prefix_8k_trimmed(path, trim_s):
    raw = open(path, "rb").read()
    sha = hashlib.sha256(raw).hexdigest()
    lib = get_flac_decoder()
    max_samp = int(300 * 48000)
    out_arr = np.empty(max_samp, dtype=np.int16)
    sr, nframes, crc_err = ctypes.c_int(0), ctypes.c_int(0), ctypes.c_int(0)
    n = lib.decode_flac_prefix_mono16(
        raw, len(raw),
        out_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_int16)), max_samp,
        ctypes.byref(sr), ctypes.byref(nframes), ctypes.byref(crc_err),
    )
    if n <= 0 or crc_err.value != 0:
        raise RuntimeError(f"FLAC decode/CRC failed for {path}: n={n}, crc_err={crc_err.value}")
    pcm = out_arr[:n].astype(np.float64) / 32768.0
    pcm -= np.mean(pcm)
    dur_decoded = len(pcm) / float(sr.value)
    g = math.gcd(int(sr.value), FS_TARGET)
    x8 = signal.resample_poly(pcm, FS_TARGET // g, int(sr.value) // g)
    sos = signal.butter(4, [BAND_LO, BAND_HI], btype="bandpass", fs=FS_TARGET, output="sos")
    xb = signal.sosfiltfilt(sos, x8)
    n_trim = min(len(xb), int(round(trim_s * FS_TARGET)))
    return xb[:n_trim].copy(), {
        "sr": int(sr.value), "dur_decoded_s": round(dur_decoded, 2),
        "dur_trimmed_s": round(n_trim / float(FS_TARGET), 2),
        "frames_crc_ok": int(nframes.value), "crc_errors": int(crc_err.value),
        "bytes": int(len(raw)), "sha256": sha,
    }


# ---------------- Signal Processing: P_mul vs P_add vs P_wie ----------------

def extract_units_all_modes(xb, snr_thresh_db=12.0, min_dur=0.10, max_dur=2.5, min_gap=0.06):
    f, t, Sxx = signal.spectrogram(xb, fs=FS_TARGET, nperseg=NPERSEG, noverlap=NOVERLAP, window="hann")
    dt = float(t[1] - t[0])
    m = (f >= BAND_LO) & (f <= BAND_HI)
    fm = f[m]
    log2_nf = math.log2(len(fm))
    S_lin = Sxx[m, :]
    Sdb = 10.0 * np.log10(S_lin + 1e-18)
    bg_db = np.percentile(Sdb, 25, axis=1, keepdims=True)
    bg_lin_q25 = 10.0 ** (bg_db / 10.0)
    bg_lin_mean = bg_lin_q25 * EXP_Q25_SCALE  # Exact Rayleigh/Exponential noise power calibration

    # Chorus hump index (same definition as Round 7 `6a8f`)
    m_mid = (fm >= 300.0) & (fm <= 1000.0)
    m_ref = ((fm >= 100.0) & (fm <= 200.0)) | ((fm >= 2000.0) & (fm <= 3500.0))
    bg1 = bg_db[:, 0]
    hump = float(np.mean(bg1[m_mid]) - np.mean(bg1[m_ref]))
    theta_adapt = min(MORPH_MAX_ADAPT_FLAT, MORPH_BASE_FLATNESS + MORPH_CHORUS_SLOPE * max(0.0, hump))

    # Stage-1a detection (IDENTICAL across all modes)
    excess_db = np.maximum(Sdb - bg_db, 0.0)
    ex_sm = ndimage.gaussian_filter(excess_db, sigma=(1.0, 1.5))
    top5 = np.mean(np.sort(ex_sm, axis=0)[-5:, :], axis=0)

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

    P_mul = np.maximum(10.0 ** (excess_db / 10.0) - 1.0, 0.0)
    P_add = np.maximum(S_lin - bg_lin_mean, 0.0)
    G_w = np.maximum(1.0 - bg_lin_mean / (S_lin + 1e-18), 0.0)
    P_wie = S_lin * (G_w ** 2)
    P_add_sm = ndimage.gaussian_filter(P_add, sigma=(1.0, 1.5))

    bands = [(80, 250), (250, 500), (500, 1000), (1000, 2000), (2000, 3500)]
    bmasks = [(fm >= lo) & (fm < hi) for lo, hi in bands]
    low_mask = fm < 1200.0

    def feat_from(P_mat, peak_mat, sl, dur, tonality):
        prof = np.mean(P_mat[:, sl], axis=1)
        s = float(np.sum(prof))
        prof_n = prof / s if s > 1e-30 else np.full(len(fm), 1.0 / len(fm))
        prof_eps = prof_n + 1e-12
        prof_eps /= np.sum(prof_eps)

        f_peak = float(fm[int(np.argmax(prof_n))])
        f_cent = float(np.sum(fm * prof_n))
        f_bw = float(np.sqrt(np.sum(((fm - f_cent) ** 2) * prof_n)) + 1.0)
        cdf = np.cumsum(prof_n)
        f_q25 = float(fm[min(len(fm) - 1, int(np.searchsorted(cdf, 0.25)))])
        f_q50 = float(fm[min(len(fm) - 1, int(np.searchsorted(cdf, 0.50)))])
        f_q75 = float(fm[min(len(fm) - 1, int(np.searchsorted(cdf, 0.75)))])

        frame_peaks = fm[np.argmax(peak_mat[:, sl], axis=0)]
        if len(frame_peaks) >= 3:
            tt = np.arange(len(frame_peaks)) * dt
            tt_c = tt - np.mean(tt)
            log_fp = np.log2(np.maximum(frame_peaks, 50.0))
            fm_slope = float(np.sum(tt_c * (log_fp - np.mean(log_fp))) / (np.sum(tt_c ** 2) + 1e-9))
        else:
            fm_slope = 0.0

        band_ratios = [float(np.sum(prof_n[bm])) for bm in bmasks]
        flatness = float(np.exp(np.mean(np.log(prof_eps))) / np.mean(prof_eps))
        nz = prof_n[prof_n > 0]
        h_spec = float(-np.sum(nz * np.log2(nz)) / log2_nf) if len(nz) > 0 else 1.0
        low_frac = float(np.sum(prof_n[low_mask]))

        f14 = np.array([
            math.log10(dur), math.log2(max(f_peak, 50.0)), math.log2(max(f_cent, 50.0)),
            math.log2(max(f_bw, 10.0)), math.log2(max(f_q25, 50.0)), math.log2(max(f_q50, 50.0)),
            math.log2(max(f_q75, 50.0)), fm_slope, tonality / 20.0, *band_ratios,
        ], dtype=np.float64)
        f13 = np.delete(f14, 8)
        f4 = np.array([
            math.log10(dur), fm_slope,
            math.log2(max(f_bw / max(f_cent, 50.0), 0.01)),
            math.log2(max(f_q75 / max(f_q25, 50.0), 1.01)),
        ], dtype=np.float64)
        return {
            "f_cent": f_cent, "f_peak": f_peak, "flatness": flatness, "h_spec": h_spec,
            "low_frac": low_frac, "fm_slope": fm_slope, "band_ratios": band_ratios,
            "f14": f14, "f13": f13, "f4": f4,
        }

    units = []
    for i0, i1 in raw_segs:
        sl = slice(i0, i1 + 1)
        t0, t1 = float(t[i0]), float(t[i1]) + dt
        dur = max(dt, (i1 - i0 + 1) * dt)
        tonality = float(np.max(top5[sl]))
        units.append({
            "t0": t0, "t1": t1, "dur": dur, "tonality": tonality,
            "mul": feat_from(P_mul, ex_sm, sl, dur, tonality),
            "add": feat_from(P_add, P_add_sm, sl, dur, tonality),
            "wie": feat_from(P_wie, P_add_sm, sl, dur, tonality),
        })
    return units, {"hump_db": round(hump, 2), "theta_adapt": round(theta_adapt, 4)}


def filter_units(units, mode, rule, theta_adapt=0.45):
    if rule == "1a":
        return list(units)
    if rule == "1b_flat":
        return [u for u in units if u["dur"] >= MORPH_MIN_DUR_S and u[mode]["low_frac"] >= MORPH_MIN_LOW_FRAC and u[mode]["flatness"] <= MORPH_BASE_FLATNESS]
    if rule == "1b_plus":
        return [u for u in units if u["dur"] >= MORPH_MIN_DUR_S and u[mode]["low_frac"] >= MORPH_MIN_LOW_FRAC and u[mode]["flatness"] <= theta_adapt]
    if rule == "1b_ent":
        return [u for u in units if u["dur"] >= MORPH_MIN_DUR_S and u[mode]["low_frac"] >= MORPH_MIN_LOW_FRAC and u[mode]["h_spec"] <= MORPH_MAX_HSPEC_ADD]
    raise ValueError(rule)


def jsd_bits(p, q, eps=1e-9):
    p = np.asarray(p, dtype=np.float64) + eps
    q = np.asarray(q, dtype=np.float64) + eps
    p /= p.sum()
    q /= q.sum()
    return float(jensenshannon(p, q, base=2.0) ** 2)


def energy_distance(X, Y):
    return float(math.sqrt(max(0.0, 2.0 * np.mean(cdist(X, Y)) - np.mean(cdist(X, X)) - np.mean(cdist(Y, Y)))))


# ---------------- Experiment 1: Trap 7 Superposition & Fish Chorus Stress Test ----------------

def run_exp1(audio_cache, unit_cache, meta_cache):
    # 1A. Controlled additive 300-1000 Hz stationary chorus superposition on HI03_2019_d2
    xb_clean = audio_cache["HI03_2019_d2"].copy()
    rng = np.random.default_rng(20260801)
    sos_ch = signal.butter(4, [300.0, 1000.0], btype="bandpass", fs=FS_TARGET, output="sos")
    raw_noise = signal.sosfiltfilt(sos_ch, rng.standard_normal(len(xb_clean)))
    f0, _, S0 = signal.spectrogram(xb_clean, fs=FS_TARGET, nperseg=NPERSEG, noverlap=NOVERLAP, window="hann")
    m300 = (f0 >= 300.0) & (f0 <= 1000.0)
    bg_rms_300 = math.sqrt(float(np.mean(np.percentile(S0[m300, :], 25, axis=1))) * (1000.0 - 300.0))
    raw_noise = raw_noise / (np.std(raw_noise) + 1e-12) * bg_rms_300

    levels = [0.0, 6.0, 10.0, 14.0]
    sup_units = {}
    sup_rows = []
    for db in levels:
        gain = 0.0 if db == 0.0 else math.sqrt(max(0.0, 10.0 ** (db / 10.0) - 1.0))
        x_mix = xb_clean + gain * raw_noise
        us, ch = extract_units_all_modes(x_mix)
        sup_units[db] = (us, ch, x_mix)
        n = len(us)
        k_m1b = len(filter_units(us, "mul", "1b_flat"))
        k_m1bp = len(filter_units(us, "mul", "1b_plus", ch["theta_adapt"]))
        k_aent = len(filter_units(us, "add", "1b_ent"))
        k_went = len(filter_units(us, "wie", "1b_ent"))
        sup_rows.append({
            "added_db": db, "hump_db": ch["hump_db"], "n_s1a": n,
            "mul_med_flat": round(float(np.median([u["mul"]["flatness"] for u in us])), 4),
            "mul_med_fcent": round(float(np.median([u["mul"]["f_cent"] for u in us])), 1),
            "mul_1b_ret_pct": round(100.0 * k_m1b / n, 1),
            "mul_1bp_ret_pct": round(100.0 * k_m1bp / n, 1),
            "add_med_hspec": round(float(np.median([u["add"]["h_spec"] for u in us])), 4),
            "add_med_flat": round(float(np.median([u["add"]["flatness"] for u in us])), 4),
            "add_med_fcent": round(float(np.median([u["add"]["f_cent"] for u in us])), 1),
            "add_ent_ret_pct": round(100.0 * k_aent / n, 1),
            "wie_med_fcent": round(float(np.median([u["wie"]["f_cent"] for u in us])), 1),
            "wie_ent_ret_pct": round(100.0 * k_went / n, 1),
        })

    # Full-pipeline spurious 13D_noSNR drift vs 0 dB ground truth
    fake_drift = {}
    for mode in ["mul", "add", "wie"]:
        Xall = np.vstack([np.vstack([u[mode]["f13"] for u in sup_units[db][0]]) for db in levels])
        sc = StandardScaler().fit(Xall)
        km = KMeans(n_clusters=8, n_init=30, random_state=20260802).fit(sc.transform(Xall))
        Z0 = sc.transform(np.vstack([u[mode]["f13"] for u in sup_units[0.0][0]]))
        P0 = np.bincount(km.predict(Z0), minlength=8).astype(float) / len(Z0)
        fake_drift[mode] = {}
        for db in levels[1:]:
            Zd = sc.transform(np.vstack([u[mode]["f13"] for u in sup_units[db][0]]))
            Pd = np.bincount(km.predict(Zd), minlength=8).astype(float) / len(Zd)
            fake_drift[mode][f"+{int(db)}dB"] = {
                "jsd13_bits": round(jsd_bits(P0, Pd), 4),
                "ed13": round(energy_distance(Z0, Zd), 4),
            }

    # Exact matched-unit distortion (same surviving units at +14 dB evaluated on 0 dB vs +14 dB waveforms)
    u14_surv = [u for u in sup_units[14.0][0] if u["dur"] >= MORPH_MIN_DUR_S]
    ivals = [(u["t0"], u["t1"]) for u in u14_surv]

    def eval_matched(xb, intervals):
        f, t, Sxx = signal.spectrogram(xb, fs=FS_TARGET, nperseg=NPERSEG, noverlap=NOVERLAP, window="hann")
        dt = float(t[1] - t[0])
        m = (f >= BAND_LO) & (f <= BAND_HI)
        fm = f[m]; log2_nf = math.log2(len(fm))
        S_lin = Sxx[m, :]; Sdb = 10.0 * np.log10(S_lin + 1e-18)
        bg_db = np.percentile(Sdb, 25, axis=1, keepdims=True)
        bg_mean = (10.0 ** (bg_db / 10.0)) * EXP_Q25_SCALE
        P_mul = np.maximum(10.0 ** (np.maximum(Sdb - bg_db, 0.0) / 10.0) - 1.0, 0.0)
        P_add = np.maximum(S_lin - bg_mean, 0.0)
        G_w = np.maximum(1.0 - bg_mean / (S_lin + 1e-18), 0.0)
        P_wie = S_lin * (G_w ** 2)
        bmasks = [(fm >= lo) & (fm < hi) for lo, hi in [(80, 250), (250, 500), (500, 1000), (1000, 2000), (2000, 3500)]]
        res = {"mul": [], "add": [], "wie": []}
        for t0, t1 in intervals:
            i0 = int(round(t0 / dt)); i1 = min(S_lin.shape[1] - 1, int(round(t1 / dt)))
            sl = slice(i0, max(i0 + 1, i1 + 1))
            for k, Pm in [("mul", P_mul), ("add", P_add), ("wie", P_wie)]:
                p = np.mean(Pm[:, sl], axis=1)
                pn = p / (np.sum(p) + 1e-30)
                pe = pn + 1e-12; pe /= np.sum(pe)
                nz = pn[pn > 0]
                res[k].append([
                    float(np.sum(fm * pn)),
                    float(np.exp(np.mean(np.log(pe))) / np.mean(pe)),
                    float(-np.sum(nz * np.log2(nz)) / log2_nf) if len(nz) else 1.0,
                    float(np.sum(pn[bmasks[1]])),
                    float(np.sum(pn[bmasks[3]])),
                ])
        return {k: np.array(v) for k, v in res.items()}

    m0 = eval_matched(sup_units[0.0][2], ivals)
    m14 = eval_matched(sup_units[14.0][2], ivals)
    matched_bias = {}
    for k in ["mul", "add", "wie"]:
        d = m14[k] - m0[k]
        matched_bias[k] = {
            "n_matched": len(ivals),
            "med_delta_fcent_hz": round(float(np.median(d[:, 0])), 1),
            "mean_delta_fcent_hz": round(float(np.mean(d[:, 0])), 1),
            "med_delta_flat": round(float(np.median(d[:, 1])), 4),
            "med_delta_hspec": round(float(np.median(d[:, 2])), 4),
            "med_delta_b250_500": round(float(np.median(d[:, 3])), 4),
            "med_delta_b1k_2k": round(float(np.median(d[:, 4])), 4),
        }

    # 1B. Audit table across all 23 real recordings (19 whales + 4 non-whale controls)
    audit_rows = []
    humps_w, fc_diffs_w = [], []
    for m in CORPUS_MANIFEST:
        mid = m["id"]; us = unit_cache[mid]; ch = meta_cache[mid]; n = len(us)
        k_m1b = len(filter_units(us, "mul", "1b_flat"))
        k_m1bp = len(filter_units(us, "mul", "1b_plus", ch["theta_adapt"]))
        k_aent = len(filter_units(us, "add", "1b_ent"))
        k_a1b = len(filter_units(us, "add", "1b_flat"))
        k_went = len(filter_units(us, "wie", "1b_ent"))
        fc_m = float(np.median([u["mul"]["f_cent"] for u in us])) if n else 0.0
        fc_a = float(np.median([u["add"]["f_cent"] for u in us])) if n else 0.0
        if m["cat"] == "song":
            humps_w.append(ch["hump_db"])
            fc_diffs_w.append(fc_m - fc_a)
        audit_rows.append({
            "id": mid, "site": m["site"], "year": m["year"], "cat": m["cat"], "role": m["role"],
            "hump_db": ch["hump_db"], "theta_adapt": ch["theta_adapt"], "n_s1a": n,
            "mul_med_flat": round(float(np.median([u["mul"]["flatness"] for u in us])), 4) if n else None,
            "add_med_hspec": round(float(np.median([u["add"]["h_spec"] for u in us])), 4) if n else None,
            "add_med_flat": round(float(np.median([u["add"]["flatness"] for u in us])), 4) if n else None,
            "mul_1b_n": k_m1b, "mul_1b_pct": round(100.0 * k_m1b / n, 1) if n else 0.0,
            "mul_1bp_n": k_m1bp, "mul_1bp_pct": round(100.0 * k_m1bp / n, 1) if n else 0.0,
            "add_ent_n": k_aent, "add_ent_pct": round(100.0 * k_aent / n, 1) if n else 0.0,
            "add_1b_n": k_a1b, "add_1b_pct": round(100.0 * k_a1b / n, 1) if n else 0.0,
            "wie_ent_n": k_went, "wie_ent_pct": round(100.0 * k_went / n, 1) if n else 0.0,
            "fc_mul_hz": round(fc_m, 1), "fc_add_hz": round(fc_a, 1), "fc_bias_hz": round(fc_m - fc_a, 1),
        })

    r_bias, p_bias = stats.pearsonr(humps_w, fc_diffs_w)
    return {
        "superposition_table": sup_rows,
        "superposition_fake_drift_13D_noSNR": fake_drift,
        "matched_unit_distortion_0_vs_14dB": matched_bias,
        "corpus_audit": audit_rows,
        "real_hump_vs_fc_bias": {
            "pearson_r": round(float(r_bias), 4),
            "p_value": float(p_bias),
            "median_fc_bias_hz": round(float(np.median(fc_diffs_w)), 1),
            "max_fc_bias_hz": round(float(np.max(fc_diffs_w)), 1),
        },
    }


# ---------------- Experiment 2: 4-Year #1208496153 Evolution & 232 km HI03 vs HI04 Synchrony ----------------

def mantel_year_test(D, years, n_perm=10000, seed=20260803):
    N = len(years)
    Dyr = np.abs(np.subtract.outer(years, years)).astype(np.float64)
    iu = np.triu_indices(N, 1)
    d_vec = D[iu]; y_vec = Dyr[iu]
    r_obs = float(np.corrcoef(d_vec, y_vec)[0, 1])
    rng = np.random.default_rng(seed)
    ge = 1
    for _ in range(n_perm - 1):
        p = rng.permutation(N)
        yp = Dyr[np.ix_(p, p)][iu]
        if np.corrcoef(d_vec, yp)[0, 1] >= r_obs - 1e-12:
            ge += 1
    by_dy = {}
    for dy in sorted(set(int(x) for x in y_vec)):
        vals = d_vec[y_vec == dy]
        by_dy[f"dy{dy}"] = {"n": int(len(vals)), "mean": round(float(np.mean(vals)), 4), "std": round(float(np.std(vals)), 4)}
    return {"mantel_r": round(r_obs, 4), "p_perm": round(ge / float(n_perm), 4), "by_dy": by_dy}


def compute_dist_mats(sessions_feats, K=8, seed=20260802, include_bigram=False):
    n_s = len(sessions_feats)
    Xall = np.vstack(sessions_feats)
    sc = StandardScaler().fit(Xall)
    Zs = [sc.transform(X) for X in sessions_feats]
    km = KMeans(n_clusters=K, n_init=30, random_state=seed).fit(np.vstack(Zs))
    Ps, Bs = [], []
    for z in Zs:
        lab = km.predict(z)
        c = np.bincount(lab, minlength=K).astype(float)
        Ps.append(c / c.sum())
        if include_bigram:
            T = np.zeros((K, K), dtype=float)
            for a, b in zip(lab[:-1], lab[1:]):
                T[a, b] += 1.0
            Bs.append((T / max(T.sum(), 1.0)).ravel())
    Djsd = np.zeros((n_s, n_s)); Ded = np.zeros((n_s, n_s))
    Dbi = np.zeros((n_s, n_s)) if include_bigram else None
    for i in range(n_s):
        for j in range(i + 1, n_s):
            Djsd[i, j] = Djsd[j, i] = jsd_bits(Ps[i], Ps[j])
            Ded[i, j] = Ded[j, i] = energy_distance(Zs[i], Zs[j])
            if include_bigram:
                Dbi[i, j] = Dbi[j, i] = jsd_bits(Bs[i], Bs[j])
    return {"jsd": Djsd, "ed": Ded, "bi": Dbi, "Z_means": np.vstack([z.mean(axis=0) for z in Zs]), "P": np.vstack(Ps)}


def permanova_2site_3yr_psd(D, is_sq, sites, years, n_perm=5000, seed=20260807):
    """Exact Gower-centered PSD PERMANOVA on 2 sites (HI03, HI04) x 3 years (2020, 2021, 2022)
    with balanced 2x3x2=12 design (orthogonal contrasts) + stratified permutations."""
    N = D.shape[0]
    D2 = D if is_sq else (D ** 2)
    H = np.eye(N) - np.ones((N, N)) / N
    G = -0.5 * H @ D2 @ H
    min_eig = float(np.linalg.eigvalsh(G)[0])
    ss_tot = float(np.trace(G))

    def ss_from_design(s_arr, y_arr):
        # Build orthonormal design columns via QR for balanced 2x3
        s_c = np.array([1.0 if s == "HI03" else -1.0 for s in s_arr])[:, None]
        y1 = np.array([-1.0 if y == 2020 else (0.0 if y == 2021 else 1.0) for y in y_arr])[:, None]
        y2 = np.array([1.0 if y == 2020 else (-2.0 if y == 2021 else 1.0) for y in y_arr])[:, None]
        Y_mat = np.hstack([y1, y2])
        I_mat = np.hstack([s_c * y1, s_c * y2])

        def proj_ss(M):
            Q, _ = np.linalg.qr(M)
            return float(np.trace(Q.T @ G @ Q))

        ss_s = proj_ss(s_c)
        ss_y = proj_ss(Y_mat)
        ss_i = proj_ss(I_mat)
        ss_r = ss_tot - ss_s - ss_y - ss_i
        return ss_s, ss_y, ss_i, ss_r

    ss_s, ss_y, ss_i, ss_r = ss_from_design(sites, years)
    df_r = N - 6
    f_s = (ss_s / 1.0) / (ss_r / df_r)
    f_y = (ss_y / 2.0) / (ss_r / df_r)
    f_i = (ss_i / 2.0) / (ss_r / df_r)

    rng = np.random.default_rng(seed)
    idx_by_site = {st: [i for i, s in enumerate(sites) if s == st] for st in ["HI03", "HI04"]}
    idx_by_yr = {yr: [i for i, y in enumerate(years) if y == yr] for yr in [2020, 2021, 2022]}

    ge_y = ge_s = ge_i = 1
    for _ in range(n_perm - 1):
        # Stratified perm of years within each site
        yp = list(years)
        for st, idxs in idx_by_site.items():
            vals = [years[i] for i in idxs]
            pvals = rng.permutation(vals)
            for i, v in zip(idxs, pvals):
                yp[i] = int(v)
        _, sy, _, sr = ss_from_design(sites, yp)
        if (sy / 2.0) / (sr / df_r) >= f_y - 1e-12:
            ge_y += 1

        # Stratified perm of sites within each year
        sp = list(sites)
        for yr, idxs in idx_by_yr.items():
            vals = [sites[i] for i in idxs]
            pvals = rng.permutation(vals)
            for i, v in zip(idxs, pvals):
                sp[i] = str(v)
        ss_, _, _, sr2 = ss_from_design(sp, years)
        if (ss_ / 1.0) / (sr2 / df_r) >= f_s - 1e-12:
            ge_s += 1

        # Unrestricted perm for interaction
        perm = rng.permutation(N)
        _, _, si, sr3 = ss_from_design([sites[i] for i in perm], [years[i] for i in perm])
        if (si / 2.0) / (sr3 / df_r) >= f_i - 1e-12:
            ge_i += 1

    return {
        "min_eig_G": round(min_eig, 10),
        "R2_year": round(ss_y / ss_tot, 4), "F_year": round(f_y, 3), "p_year": round(ge_y / n_perm, 4),
        "R2_site": round(ss_s / ss_tot, 4), "F_site": round(f_s, 3), "p_site": round(ge_s / n_perm, 4),
        "R2_inter": round(ss_i / ss_tot, 4), "F_inter": round(f_i, 3), "p_inter": round(ge_i / n_perm, 4),
        "R2_indiv_resid": round(ss_r / ss_tot, 4),
    }


def run_exp2(unit_cache, meta_cache):
    # 2A. 4-year HI03 (#1208496153) panel: all 12 main_4yr dates + 11 (excl sparse HI03_2019_d3) + 9 (2020-2022 only)
    subsets = [
        ("HI03_4yr_all12", [m for m in CORPUS_MANIFEST if m["role"] == "main_4yr"]),
        ("HI03_4yr_no_sparse11", [m for m in CORPUS_MANIFEST if m["role"] == "main_4yr" and m["id"] != "HI03_2019_d3"]),
        ("HI03_3yr_2020_2022_9", [m for m in CORPUS_MANIFEST if m["role"] == "main_4yr" and m["year"] >= 2020]),
    ]
    specs = [
        ("add", "1b_ent", "f13", True),
        ("add", "1b_ent", "f4", False),
        ("add", "1b_ent", "f14", False),
        ("add", "1b_flat", "f13", True),
        ("add", "1b_flat", "f4", False),
        ("wie", "1b_ent", "f13", False),
        ("wie", "1b_ent", "f4", False),
        ("add", "1a", "f13", False),
        ("add", "1a", "f4", False),
        ("mul", "1b_plus", "f13", True),
        ("mul", "1b_plus", "f4", False),
        ("mul", "1b_plus", "f14", False),
        ("mul", "1a", "f13", False),
    ]
    panel_rows = []
    main_mats = {}
    for sub_name, ms in subsets:
        yrs = [m["year"] for m in ms]
        for mode, rule, fk, inc_bi in specs:
            if sub_name != "HI03_4yr_all12" and not ((mode == "add" and rule == "1b_ent" and fk in ("f13", "f4")) or (mode == "mul" and rule == "1b_plus" and fk in ("f13", "f4"))):
                continue
            s_feats = []
            for m in ms:
                us = filter_units(unit_cache[m["id"]], mode, rule, meta_cache[m["id"]]["theta_adapt"])
                s_feats.append(np.vstack([u[mode][fk] for u in us]))
            dm = compute_dist_mats(s_feats, K=8, include_bigram=inc_bi)
            mj = mantel_year_test(dm["jsd"], yrs, n_perm=10000)
            me = mantel_year_test(dm["ed"], yrs, n_perm=10000)
            row = {
                "subset": sub_name, "n_dates": len(ms), "mode": mode, "rule": rule, "feat": fk,
                "jsd_mantel_r": mj["mantel_r"], "jsd_p": mj["p_perm"],
                "ed_mantel_r": me["mantel_r"], "ed_p": me["p_perm"],
                "jsd_by_dy": mj["by_dy"], "ed_by_dy": me["by_dy"],
            }
            if inc_bi:
                mb = mantel_year_test(dm["bi"], yrs, n_perm=10000)
                row["bi_mantel_r"] = mb["mantel_r"]
                row["bi_p"] = mb["p_perm"]
                row["bi_by_dy"] = mb["by_dy"]
            panel_rows.append(row)
            if sub_name == "HI03_4yr_all12" and ((mode == "add" and rule == "1b_ent" and fk in ("f13", "f4")) or (mode == "mul" and rule == "1b_plus" and fk == "f13")):
                main_mats[f"{mode}_{rule}_{fk}"] = {
                    "ids": [m["id"] for m in ms], "years": yrs,
                    "jsd": dm["jsd"].tolist(), "ed": dm["ed"].tolist(),
                }

    # Year-pair breakdown for HI03_4yr_no_sparse11 under P_add 1b_ent (to expose 2019->2020 step vs 2020-2022)
    ms11 = [m for m in CORPUS_MANIFEST if m["role"] == "main_4yr" and m["id"] != "HI03_2019_d3"]
    yr_pairs = {}
    for fk in ["f13", "f4"]:
        s_f = [np.vstack([u["add"][fk] for u in filter_units(unit_cache[m["id"]], "add", "1b_ent")]) for m in ms11]
        dm = compute_dist_mats(s_f, K=8)
        yrs11 = [m["year"] for m in ms11]
        yp = {}
        for y1 in [2019, 2020, 2021, 2022]:
            for y2 in range(y1, 2023):
                vals_j, vals_e = [], []
                for i in range(len(ms11)):
                    for j in range(i + 1, len(ms11)):
                        if (yrs11[i] == y1 and yrs11[j] == y2) or (yrs11[i] == y2 and yrs11[j] == y1):
                            vals_j.append(dm["jsd"][i, j]); vals_e.append(dm["ed"][i, j])
                yp[f"{y1}-{y2}"] = {"n": len(vals_j), "jsd": round(float(np.mean(vals_j)), 4), "ed": round(float(np.mean(vals_e)), 4)}
        yr_pairs[fk] = yp

    # 2B. Month-matched January control (HI03_2021_Jan10 vs HI03_2019..2022)
    ms_jan = ms11 + [m for m in CORPUS_MANIFEST if m["id"] == "HI03_2021_Jan10"]
    jan_ctrl = {}
    for fk in ["f13", "f4"]:
        s_f = [np.vstack([u["add"][fk] for u in filter_units(unit_cache[m["id"]], "add", "1b_ent")]) for m in ms_jan]
        dm = compute_dist_mats(s_f, K=8)
        idx_j = len(ms_jan) - 1
        jan_ctrl[fk] = {}
        for yr in [2019, 2020, 2021, 2022]:
            idxs = [i for i, m in enumerate(ms_jan[:-1]) if m["year"] == yr]
            jan_ctrl[fk][str(yr)] = {
                "n": len(idxs),
                "mean_jsd": round(float(np.mean([dm["jsd"][idx_j, i] for i in idxs])), 4),
                "mean_ed": round(float(np.mean([dm["ed"][idx_j, i] for i in idxs])), 4),
            }

    # 2C. Dual-site HI03 vs HI04 (232 km, 2020-2022): balanced 2x3x2=12 PSD PERMANOVA + 15-date parallel drift
    hi03_bal = [m for m in CORPUS_MANIFEST if m["id"] in ("HI03_2020_d1", "HI03_2020_d3", "HI03_2021_d1", "HI03_2021_d3", "HI03_2022_d1", "HI03_2022_d3")]
    hi04_all = [m for m in CORPUS_MANIFEST if m["role"] == "hi04_sync"]
    ms_bal = hi03_bal + hi04_all
    ms_15 = [m for m in CORPUS_MANIFEST if m["role"] == "main_4yr" and m["year"] >= 2020] + hi04_all
    dual_site = {}
    for mode, rule in [("add", "1b_ent"), ("mul", "1b_plus")]:
        for fk in ["f13", "f4"]:
            # Balanced 2x3x2 PSD PERMANOVA
            sf_b = [np.vstack([u[mode][fk] for u in filter_units(unit_cache[m["id"]], mode, rule, meta_cache[m["id"]]["theta_adapt"])]) for m in ms_bal]
            dm_b = compute_dist_mats(sf_b, K=8)
            sites_b = [m["site"] for m in ms_bal]; yrs_b = [m["year"] for m in ms_bal]
            perm_j = permanova_2site_3yr_psd(dm_b["jsd"], True, sites_b, yrs_b)
            perm_e = permanova_2site_3yr_psd(dm_b["ed"], False, sites_b, yrs_b)

            # Full 15-date 2020->2022 parallel drift cosine & permutation p-value
            sf_15 = [np.vstack([u[mode][fk] for u in filter_units(unit_cache[m["id"]], mode, rule, meta_cache[m["id"]]["theta_adapt"])]) for m in ms_15]
            dm_15 = compute_dist_mats(sf_15, K=8)
            Zm = dm_15["Z_means"]
            st15 = [m["site"] for m in ms_15]; yr15 = [m["year"] for m in ms_15]

            def cos2022(yv):
                d3 = Zm[[i for i in range(15) if st15[i] == "HI03" and yv[i] == 2022]].mean(0) - Zm[[i for i in range(15) if st15[i] == "HI03" and yv[i] == 2020]].mean(0)
                d4 = Zm[[i for i in range(15) if st15[i] == "HI04" and yv[i] == 2022]].mean(0) - Zm[[i for i in range(15) if st15[i] == "HI04" and yv[i] == 2020]].mean(0)
                return float(np.dot(d3, d4) / (np.linalg.norm(d3) * np.linalg.norm(d4) + 1e-12))

            c_obs = cos2022(yr15)
            rng_c = np.random.default_rng(20260821)
            ge_c = 1
            idx3 = [i for i in range(15) if st15[i] == "HI03"]
            idx4 = [i for i in range(15) if st15[i] == "HI04"]
            for _ in range(4999):
                yp = list(yr15)
                for idxs in (idx3, idx4):
                    pv = rng_c.permutation([yr15[i] for i in idxs])
                    for i, v in zip(idxs, pv):
                        yp[i] = int(v)
                if cos2022(yp) >= c_obs - 1e-12:
                    ge_c += 1

            # Also pair-type means (within-cell vs 232km same-year vs same-site 1-2yr)
            d_w, d_232, d_1y, d_2y = [], [], [], []
            for i in range(15):
                for j in range(i + 1, 15):
                    dy = abs(yr15[i] - yr15[j]); ss = (st15[i] == st15[j])
                    val = dm_15["ed"][i, j]
                    if ss and dy == 0: d_w.append(val)
                    elif (not ss) and dy == 0: d_232.append(val)
                    elif ss and dy == 1: d_1y.append(val)
                    elif ss and dy == 2: d_2y.append(val)

            dual_site[f"{mode}_{rule}_{fk}"] = {
                "permanova_jsd": perm_j, "permanova_ed": perm_e,
                "cos_drift_2020_2022": round(c_obs, 4), "p_cos_onesided": round(ge_c / 5000.0, 4),
                "ed_within_cell": round(float(np.mean(d_w)), 4),
                "ed_sameyr_232km": round(float(np.mean(d_232)), 4),
                "ed_samesite_1yr": round(float(np.mean(d_1y)), 4),
                "ed_samesite_2yr": round(float(np.mean(d_2y)), 4),
            }

    return {
        "hi03_4yr_panel": panel_rows,
        "hi03_year_pair_matrix_no_sparse11": yr_pairs,
        "jan_2021_month_matched_control": jan_ctrl,
        "dual_site_hi03_hi04_232km": dual_site,
        "main_matrices": main_mats,
    }


# ---------------- Experiment 3: Menzerath-Altmann Mechanism & Trap 8 Trough-Splitting Audit ----------------

def run_exp3(audio_cache, unit_cache):
    song_ms = [m for m in CORPUS_MANIFEST if m["cat"] == "song"]
    # Extract both split (max_dur=2.5s) and nosplit (max_dur=10.0s) using clean P_add + 1b_ent
    units_split = {m["id"]: filter_units(unit_cache[m["id"]], "add", "1b_ent") for m in song_ms}
    units_nosplit = {}
    for m in song_ms:
        us_ns, _ = extract_units_all_modes(audio_cache[m["id"]], max_dur=10.0)
        units_nosplit[m["id"]] = filter_units(us_ns, "add", "1b_ent")

    # 3A. Out-of-sample Zipf's Law of Brevity (duration-blind 12D spectral clustering on all 19 sessions)
    all_u_sp = [u for m in song_ms for u in units_split[m["id"]]]
    durs_all = np.array([u["dur"] for u in all_u_sp], dtype=float)
    Z12 = StandardScaler().fit_transform(np.vstack([u["add"]["f13"][1:] for u in all_u_sp]))
    rng_z = np.random.default_rng(20260830)
    zipf_out = {}
    for K in [8, 12, 16]:
        km = KMeans(n_clusters=K, n_init=30, random_state=20260830 + K).fit(Z12)
        lab = km.labels_
        cnt = np.array([np.sum(lab == k) for k in range(K)], dtype=float)
        md = np.array([np.median(durs_all[lab == k]) for k in range(K)], dtype=float)
        rho_c, _ = stats.spearmanr(cnt, md)
        null_r = np.array([stats.spearmanr(cnt, [np.median(dp[lab == k]) for k in range(K)])[0] for dp in (rng_z.permutation(durs_all) for _ in range(500))])
        p_two = float((np.sum(np.abs(null_r) >= abs(rho_c)) + 1) / (len(null_r) + 1))
        zipf_out[f"K{K}"] = {"n_units": len(all_u_sp), "cluster_rho": round(float(rho_c), 4), "p_perm_two": round(p_two, 4)}

    # 3B. Mechanistic MA dissection (split=2.5s vs nosplit=10.0s across gap > 0.5, 0.8, 1.2s)
    def eval_ma_mode(u_dict, mode_tag, seed):
        all_u = [u for m in song_ms for u in u_dict[m["id"]]]
        X_nd = np.vstack([u["add"]["f13"][1:] for u in all_u])
        sc_nd = StandardScaler().fit(X_nd)
        km6 = KMeans(n_clusters=6, n_init=20, random_state=seed).fit(sc_nd.transform(X_nd))
        rows = []
        for gap_thr in [0.5, 0.8, 1.2]:
            sb = []
            pos_k, pos_drel = [], []
            sess_neg_ma = sess_tot = 0
            for m in song_ms:
                us = u_dict[m["id"]]
                if len(us) < 15:
                    continue
                labs = km6.predict(sc_nd.transform(np.vstack([u["add"]["f13"][1:] for u in us])))
                bouts = [[(us[0], int(labs[0]))]]; gaps = []
                for idx in range(1, len(us)):
                    g = us[idx]["t0"] - us[idx - 1]["t1"]
                    if g > gap_thr:
                        gaps.append(g); bouts.append([(us[idx], int(labs[idx]))])
                    else:
                        bouts[-1].append((us[idx], int(labs[idx])))
                sb.append((m["id"], bouts, gaps))
                sn = [len(b) for b in bouts]
                smd = [float(np.mean([u["dur"] for u, _ in b])) for b in bouts]
                if len(set(sn)) >= 3:
                    sess_tot += 1
                    if stats.spearmanr(sn, smd)[0] < 0:
                        sess_neg_ma += 1
                for b in bouts:
                    if len(b) >= 3:
                        ds = [u["dur"] for u, _ in b]; mdb = float(np.mean(ds))
                        for ki, dk in enumerate(ds):
                            pos_k.append(ki / float(len(b) - 1))
                            pos_drel.append(dk - mdb)

            def calc(sb_l, perm_d=False, perm_b=False, rng_p=None):
                ns, mds, d1s, dls, rns, rmds, Vs, gpr, gpo = [], [], [], [], [], [], [], [], []
                for mid, bouts, gaps in sb_l:
                    ad = [u["dur"] for b in bouts for u, _ in b]
                    if perm_d:
                        ad = list(rng_p.permutation(ad))
                    ptr = 0; bl = []
                    for b in bouts:
                        nb = len(b); ds = ad[ptr:ptr + nb]; ptr += nb
                        dc = int(stats.mode([c for _, c in b], keepdims=True)[0][0])
                        bl.append((nb, float(np.mean(ds)), ds[0], ds[-1], float(sum(ds)), dc))
                    mn, mmd, md1, mdl = [np.mean([x[k] for x in bl]) for k in range(4)]
                    cm = {k: float(np.mean([x[1] for x in bl if x[5] == k])) for k in range(6) if any(x[5] == k for x in bl)}
                    for nb, md, d1, dl, V, dc in bl:
                        ns.append(nb - mn); mds.append(md - mmd); d1s.append(d1 - md1); dls.append(dl - mdl)
                        rns.append(nb - mn); rmds.append(md - cm[dc])
                    if len(bl) >= 4:
                        vs = [bl[i][4] for i in range(1, len(bl) - 1)]
                        gp = [gaps[i - 1] for i in range(1, len(bl) - 1)]
                        go = [gaps[i] for i in range(1, len(bl) - 1)]
                        if perm_b:
                            vs = list(rng_p.permutation(vs))
                        mv, mgp, mgo = np.mean(vs), np.mean(gp), np.mean(go)
                        for v, p1, p2 in zip(vs, gp, go):
                            Vs.append(v - mv); gpr.append(p1 - mgp); gpo.append(p2 - mgo)
                return np.array([
                    stats.spearmanr(ns, mds)[0], stats.spearmanr(ns, d1s)[0], stats.spearmanr(ns, dls)[0],
                    stats.spearmanr(rns, rmds)[0], stats.spearmanr(Vs, gpr)[0], stats.spearmanr(Vs, gpo)[0],
                ], dtype=float)

            obs = calc(sb)
            rng_p = np.random.default_rng(seed + int(gap_thr * 100))
            null_d = np.vstack([calc(sb, perm_d=True, rng_p=rng_p) for _ in range(500)])
            null_b = np.vstack([calc(sb, perm_b=True, rng_p=rng_p) for _ in range(500)])

            def zp(v, arr, tail="neg"):
                z = (v - arr.mean()) / (arr.std() + 1e-12)
                p = (np.sum(arr <= v) + 1) / (len(arr) + 1) if tail == "neg" else (np.sum(np.abs(arr) >= abs(v)) + 1) / (len(arr) + 1)
                return round(float(z), 2), round(float(p), 4), round(float(arr.mean()), 4)

            z_ma, p_ma, n_ma = zp(obs[0], null_d[:, 0], "neg")
            z_d1, p_d1, n_d1 = zp(obs[1], null_d[:, 1], "neg")
            z_dl, p_dl, _ = zp(obs[2], null_d[:, 2], "neg")
            z_cl, p_cl, _ = zp(obs[3], null_d[:, 3], "neg")
            z_pr, p_pr, _ = zp(obs[4], null_b[:, 4], "two")
            z_po, p_po, _ = zp(obs[5], null_b[:, 5], "two")
            r_pos, p_pos = stats.spearmanr(pos_k, pos_drel) if len(pos_k) >= 10 else (0.0, 1.0)
            n_bouts = sum(len(b) for _, b, _ in sb)
            rows.append({
                "seg_mode": mode_tag, "gap_thr_s": gap_thr, "n_sessions": len(sb), "n_bouts": int(n_bouts),
                "ma_rho": round(float(obs[0]), 4), "ma_null_mean": n_ma, "ma_z": z_ma, "ma_p": p_ma,
                "sess_neg": f"{sess_neg_ma}/{sess_tot}",
                "d1_rho": round(float(obs[1]), 4), "d1_null_mean": n_d1, "d1_z": z_d1, "d1_p": p_d1,
                "dlast_rho": round(float(obs[2]), 4), "dlast_z": z_dl, "dlast_p": p_dl,
                "clust_ma_rho": round(float(obs[3]), 4), "clust_ma_z": z_cl, "clust_ma_p": p_cl,
                "pos_slope_rho": round(float(r_pos), 4), "pos_slope_p": round(float(p_pos), 4),
                "pre_gap_rho": round(float(obs[4]), 4), "pre_gap_z": z_pr, "pre_gap_p": p_pr,
                "post_gap_rho": round(float(obs[5]), 4), "post_gap_z": z_po, "post_gap_p": p_po,
            })
        return rows

    real_split_rows = eval_ma_mode(units_split, "split_2.5s", 20260840)
    real_nosplit_rows = eval_ma_mode(units_nosplit, "nosplit_10s", 20260850)

    # 3C. Synthetic 1/2/3-singer ZERO-MA overlap negative controls (split=False vs split=True) -> Trap 8 proof!
    emp_durs_ns = np.array([u["dur"] for m in song_ms for u in units_nosplit[m["id"]]], dtype=float)
    rng_s = np.random.default_rng(20260860)
    syn_rows = []
    for do_split in [False, True]:
        for n_sing in [1, 2, 3]:
            sb = []
            for _ in range(19):
                evs = []
                for _ in range(n_sing):
                    t = float(rng_s.uniform(0.5, 2.0))
                    while t < SONG_TRIM_S:
                        nb_ = int(rng_s.geometric(0.35))
                        for _ in range(nb_):
                            d = float(rng_s.choice(emp_durs_ns))
                            if t + d > SONG_TRIM_S:
                                break
                            evs.append((t, t + d))
                            t += d + float(rng_s.uniform(0.08, 0.35))
                        t += float(rng_s.uniform(1.0, 4.0))
                evs.sort()
                merged = []
                for t0, t1 in evs:
                    if merged and t0 <= merged[-1][1] + 0.06:
                        merged[-1] = (merged[-1][0], max(merged[-1][1], t1))
                    else:
                        merged.append((t0, t1))
                segs = []
                for t0, t1 in merged:
                    if (not do_split) or (t1 - t0 <= 2.5):
                        segs.append((t0, t1))
                    else:
                        cur = t0
                        while cur < t1 - 0.30:
                            nxt = min(t1, cur + float(rng_s.uniform(0.5, 1.0)))
                            segs.append((cur, nxt))
                            cur = nxt + 0.02
                if len(segs) < 10:
                    continue
                bouts = [[segs[0]]]
                for p, c in zip(segs[:-1], segs[1:]):
                    if c[0] - p[1] > 0.8:
                        bouts.append([c])
                    else:
                        bouts[-1].append(c)
                sb.append(bouts)

            def eval_syn(sbl, perm=False, r_=None):
                ns, mds, d1s = [], [], []
                for bs in sbl:
                    ad = [x[1] - x[0] for b in bs for x in b]
                    if perm:
                        ad = list(r_.permutation(ad))
                    ptr = 0; bl = []
                    for b in bs:
                        nb = len(b); ds = ad[ptr:ptr + nb]; ptr += nb
                        bl.append((nb, float(np.mean(ds)), ds[0]))
                    mn = np.mean([x[0] for x in bl]); mm = np.mean([x[1] for x in bl]); md1 = np.mean([x[2] for x in bl])
                    for nb, md, d1 in bl:
                        ns.append(nb - mn); mds.append(md - mm); d1s.append(d1 - md1)
                return float(stats.spearmanr(ns, mds)[0]), float(stats.spearmanr(ns, d1s)[0])

            obs_ma, obs_d1 = eval_syn(sb)
            nulls = np.array([eval_syn(sb, True, rng_s) for _ in range(500)])
            z_ma = (obs_ma - nulls[:, 0].mean()) / (nulls[:, 0].std() + 1e-12)
            p_ma = (np.sum(nulls[:, 0] <= obs_ma) + 1) / (len(nulls) + 1)
            z_d1 = (obs_d1 - nulls[:, 1].mean()) / (nulls[:, 1].std() + 1e-12)
            p_d1 = (np.sum(nulls[:, 1] <= obs_d1) + 1) / (len(nulls) + 1)
            syn_rows.append({
                "condition": f"SYN_{n_sing}singer_{'split2.5s' if do_split else 'nosplit'}",
                "trough_split": do_split, "n_singers": n_sing, "n_bouts": sum(len(b) for b in sb),
                "ma_rho": round(obs_ma, 4), "ma_null_mean": round(float(nulls[:, 0].mean()), 4),
                "ma_z": round(float(z_ma), 2), "ma_p": round(float(p_ma), 4),
                "d1_rho": round(obs_d1, 4), "d1_z": round(float(z_d1), 2), "d1_p": round(float(p_d1), 4),
            })

    return {
        "zipf_brevity_oos_19sess": zipf_out,
        "real_ma_mechanism": real_split_rows + real_nosplit_rows,
        "synthetic_trap8_controls": syn_rows,
    }


# ---------------- Plotting (3 Publication-Quality Figures, Compact Size) ----------------

def make_figures(out_dir, exp1, exp2, exp3):
    plt.rcParams.update({
        "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9,
        "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 7.8,
        "figure.dpi": 140,
    })

    # === FIG 1: Trap 7 Superposition, Chorus Centroid Bias, & Fish Chorus Stress Test ===
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.1))
    # 1A: Controlled Chorus Superposition Fake 13D_noSNR Drift & Centroid Shift
    ax = axes[0]
    dbs = [6, 10, 14]
    jm = [exp1["superposition_fake_drift_13D_noSNR"]["mul"][f"+{d}dB"]["jsd13_bits"] for d in dbs]
    ja = [exp1["superposition_fake_drift_13D_noSNR"]["add"][f"+{d}dB"]["jsd13_bits"] for d in dbs]
    jw = [exp1["superposition_fake_drift_13D_noSNR"]["wie"][f"+{d}dB"]["jsd13_bits"] for d in dbs]
    x = np.arange(len(dbs)); w = 0.26
    ax.bar(x - w, jm, w, color="#c0392b", label="Legacy P_mul (S/B - 1)")
    ax.bar(x, ja, w, color="#1f77b4", label="Physics P_add (S - B_mean)")
    ax.bar(x + w, jw, w, color="#2ca02c", label="Wiener^2 P_wie")
    ax.set_xticks(x); ax.set_xticklabels([f"+{d} dB\nchorus" for d in dbs])
    ax.set_ylabel("Spurious 13D_noSNR JSD vs 0 dB (bit)")
    ax.set_title("A. Trap 7: Fake Drift on Identical Whale Song")
    ax.legend(frameon=False, loc="upper left")
    mb_m = exp1["matched_unit_distortion_0_vs_14dB"]["mul"]["med_delta_fcent_hz"]
    mb_a = exp1["matched_unit_distortion_0_vs_14dB"]["add"]["med_delta_fcent_hz"]
    ax.text(0.03, 0.56, f"Matched 52 units (+14 dB):\nP_mul d_fc = {mb_m:+.1f} Hz\nP_add d_fc = {mb_a:+.1f} Hz",
            transform=ax.transAxes, fontsize=7.6, bbox=dict(boxstyle="round,pad=0.3", fc="#fff8e7", ec="#d4a017"))
    ax.grid(axis="y", alpha=0.25)

    # 1B: Real 19 Whale Sessions: Chorus Hump vs Legacy Centroid Bias (fc_mul - fc_add)
    ax = axes[1]
    songs = [r for r in exp1["corpus_audit"] if r["cat"] == "song"]
    h_hi3 = [r["hump_db"] for r in songs if r["site"] == "HI03"]
    b_hi3 = [r["fc_bias_hz"] for r in songs if r["site"] == "HI03"]
    h_hi4 = [r["hump_db"] for r in songs if r["site"] == "HI04"]
    b_hi4 = [r["fc_bias_hz"] for r in songs if r["site"] == "HI04"]
    ax.scatter(h_hi3, b_hi3, s=46, color="#c0392b", alpha=0.88, label="HI03 Oahu (n=13)")
    ax.scatter(h_hi4, b_hi4, s=46, color="#2980b9", marker="^", alpha=0.88, label="HI04 Kauai (n=6)")
    all_h = np.array(h_hi3 + h_hi4); all_b = np.array(b_hi3 + b_hi4)
    sl, ic = np.polyfit(all_h, all_b, 1)
    xs = np.linspace(all_h.min() - 0.5, all_h.max() + 0.5, 50)
    ax.plot(xs, sl * xs + ic, "--", color="#333333", lw=1.2)
    rb = exp1["real_hump_vs_fc_bias"]["pearson_r"]
    ax.set_xlabel("Chorus Hump H_chorus (300-1000 Hz, dB)")
    ax.set_ylabel("Legacy Upward Centroid Bias: fc_mul - fc_add (Hz)")
    ax.set_title(f"B. Real Chorus-Notch Bias (r = {rb:+.2f}, med +{exp1['real_hump_vs_fc_bias']['median_fc_bias_hz']:.0f} Hz)")
    ax.legend(frameon=False, loc="upper left")
    ax.grid(alpha=0.25)

    # 1C: Retention on Dense Whales vs 100% Rejection on 3 Real 300-1000 Hz Fish Choruses
    ax = axes[2]
    show_ids = ["HI03_2020_d3", "HI03_2021_d1", "HI03_2021_d3", "HI04_2021_d1",
                "CTRL_GR02_FishChorus", "CTRL_HI06_FishChorus", "CTRL_CI01_FishChorus", "CTRL_HI03_Ambient"]
    short_lbls = ["HI03\n20_d3", "HI03\n21_d1", "HI03\n21_d3", "HI04\n21_d1",
                  "GR02\nFish\n(+14dB)", "HI06\nFish\n(+9dB)", "CI01\nFish", "HI03\nAmb"]
    amap = {r["id"]: r for r in exp1["corpus_audit"]}
    v_m1b = [amap[k]["mul_1b_pct"] for k in show_ids]
    v_m1bp = [amap[k]["mul_1bp_pct"] for k in show_ids]
    v_aent = [amap[k]["add_ent_pct"] for k in show_ids]
    x = np.arange(len(show_ids)); w = 0.27
    ax.bar(x - w, v_m1b, w, color="#95a5a6", label="P_mul Stage-1b (0.45)")
    ax.bar(x, v_m1bp, w, color="#e67e22", label="P_mul Stage-1b+ (R7)")
    ax.bar(x + w, v_aent, w, color="#1f77b4", label="P_add H_spec<=0.75 (0-param)")
    ax.axvline(3.5, color="#333333", ls=":", lw=1.1)
    ax.text(1.5, 95, "Dense Whales", ha="center", fontsize=8, fontweight="bold", color="#1f77b4")
    ax.text(5.5, 95, "Whale-Free Controls", ha="center", fontsize=8, fontweight="bold", color="#c0392b")
    ax.set_xticks(x); ax.set_xticklabels(short_lbls, fontsize=7.0)
    ax.set_ylim(0, 106); ax.set_ylabel("Stage-1 Unit Retention (%)")
    ax.set_title("C. Dense Whale Rescue & 3 Fish-Chorus Audit")
    ax.legend(frameon=True, facecolor="white", framealpha=0.88, edgecolor="none", loc="center right", fontsize=7.2)
    ax.grid(axis="y", alpha=0.25)

    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "fig1_trap7_additive_vs_multiplicative.png"), dpi=140)
    plt.close()

    # === FIG 2: 4-Year Same-Hydrophone #1208496153 Evolution, Jan Control & 232 km HI03 vs HI04 ===
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.2))
    # 2A: 4-year HI03 delta-year scaling (P_add 1b_ent vs P_mul 1b_plus, strictly noSNR!)
    ax = axes[0]
    p_map = {(r["subset"], r["mode"], r["rule"], r["feat"]): r for r in exp2["hi03_4yr_panel"]}
    dys = [0, 1, 2, 3]
    for (mode, rule, fk, col, mk, lbl) in [
        ("add", "1b_ent", "f13", "#1f77b4", "o", "P_add 13D_noSNR"),
        ("add", "1b_ent", "f4", "#2ca02c", "s", "P_add 4D_noSNR (shape)"),
        ("mul", "1b_plus", "f13", "#c0392b", "^", "P_mul 13D_noSNR (legacy)"),
        ("mul", "1b_plus", "f4", "#e67e22", "v", "P_mul 4D_noSNR (legacy)"),
    ]:
        row = p_map[("HI03_4yr_all12", mode, rule, fk)]
        ys = [row["jsd_by_dy"][f"dy{d}"]["mean"] for d in dys]
        ls = "-" if mode == "add" else "--"
        ax.plot(dys, ys, ls, marker=mk, color=col, lw=1.8, markersize=5.5,
                label=f"{lbl} (r={row['jsd_mantel_r']:+.2f}, p={row['jsd_p']:.3f})")
    ax.set_xticks(dys); ax.set_xticklabels(["0 yr\n(same yr)", "1 yr", "2 yr", "3 yr\n(19->22)"])
    ax.set_ylabel("Pairwise JSD (bits, K=8)")
    ax.set_title("A. Same Hydrophone #1208496153 (4 Yrs, N=12)")
    ax.legend(frameon=False, loc="upper left", fontsize=7.0)
    ax.grid(alpha=0.25)

    # 2B: Month-matched January 2021 control & Year-by-year step change
    ax = axes[1]
    yrs_lbl = ["2019\n(Jan)", "2020\n(Feb-Mar)", "2021\n(Feb-Mar)", "2022\n(Feb-Mar)"]
    j13 = [exp2["jan_2021_month_matched_control"]["f13"][str(y)]["mean_jsd"] for y in [2019, 2020, 2021, 2022]]
    j4 = [exp2["jan_2021_month_matched_control"]["f4"][str(y)]["mean_jsd"] for y in [2019, 2020, 2021, 2022]]
    x = np.arange(4); w = 0.34
    ax.bar(x - w / 2, j13, w, color="#1f77b4", label="13D_noSNR JSD (P_add)")
    ax.bar(x + w / 2, j4, w, color="#2ca02c", label="4D_noSNR Shape JSD (P_add)")
    ax.set_xticks(x); ax.set_xticklabels(yrs_lbl)
    ax.set_ylabel("JSD from HI03_2021_Jan10 (bits)")
    ax.set_title("B. Month-Matched Control: 2021-Jan-10 vs 2019-2022")
    ax.set_ylim(0, 0.52)
    ax.legend(frameon=True, facecolor="white", framealpha=0.90, edgecolor="none", loc="upper right", fontsize=7.4)
    ax.annotate("Same month (Jan),\ndiff yr -> 1.6-3.1x farther!", xy=(0.0, j13[0]), xytext=(0.72, 0.345),
                arrowprops=dict(arrowstyle="->", color="#c0392b", lw=1.2), fontsize=7.5, color="#c0392b", fontweight="bold")
    ax.grid(axis="y", alpha=0.25)

    # 2C: 232 km HI03 vs HI04 (2020-2022) PSD PERMANOVA Variance & Parallel Drift Cosine
    ax = axes[2]
    d_add13 = exp2["dual_site_hi03_hi04_232km"]["add_1b_ent_f13"]
    d_add4 = exp2["dual_site_hi03_hi04_232km"]["add_1b_ent_f4"]
    d_mul13 = exp2["dual_site_hi03_hi04_232km"]["mul_1b_plus_f13"]
    cats = ["P_add\n13D_noSNR", "P_add\n4D_noSNR", "P_mul\n13D_noSNR"]
    ds_list = [d_add13["permanova_ed"], d_add4["permanova_ed"], d_mul13["permanova_ed"]]
    r_yr = [100 * d["R2_year"] for d in ds_list]
    r_st = [100 * d["R2_site"] for d in ds_list]
    r_in = [100 * d["R2_inter"] for d in ds_list]
    r_re = [100 * d["R2_indiv_resid"] for d in ds_list]
    x = np.arange(3)
    ax.bar(x, r_yr, 0.52, color="#1f77b4", label="Year (2020-2022)")
    ax.bar(x, r_st, 0.52, bottom=r_yr, color="#e67e22", label="Site (HI03 vs HI04, 232 km)")
    b2 = [a + b for a, b in zip(r_yr, r_st)]
    ax.bar(x, r_in, 0.52, bottom=b2, color="#9b59b6", label="Site x Year")
    b3 = [a + b for a, b in zip(b2, r_in)]
    ax.bar(x, r_re, 0.52, bottom=b3, color="#bdc3c7", label="Individual/Day Residual")
    for xi, (dobj, lbl_c) in enumerate([(d_add13, "cos"), (d_add4, "cos"), (d_mul13, "cos")]):
        ax.text(xi, 102.5, f"cos20->22\n={dobj['cos_drift_2020_2022']:+.2f}", ha="center", va="bottom", fontsize=7.5, fontweight="bold")
    ax.set_xticks(x); ax.set_xticklabels(cats)
    ax.set_ylim(0, 122); ax.set_ylabel("PSD PERMANOVA Variance Share (%, ED)")
    ax.set_title("C. HI03 vs HI04 (232 km, 2020-2022) Decomposition")
    ax.legend(frameon=True, facecolor="white", framealpha=0.90, edgecolor="#cccccc", loc="lower center", ncol=2, fontsize=6.6)
    ax.grid(axis="y", alpha=0.25)

    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "fig2_4yr_same_hydrophone_and_hi04.png"), dpi=140)
    plt.close()

    # === FIG 3: Trap 8 Trough-Splitting Pseudo-MA & Real Whale Mechanistic Dissection ===
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.1))
    # 3A: Synthetic Zero-MA 1/2/3-Singer Controls (No-Split vs Split 2.5s) -> Trap 8 Proof!
    ax = axes[0]
    syn = exp3["synthetic_trap8_controls"]
    s_ns = [r for r in syn if not r["trough_split"]]
    s_sp = [r for r in syn if r["trough_split"]]
    x = np.arange(3); w = 0.34
    ax.bar(x - w / 2, [r["ma_z"] for r in s_ns], w, color="#2ca02c", label="No-Split (clean zero-MA)")
    ax.bar(x + w / 2, [r["ma_z"] for r in s_sp], w, color="#c0392b", label="Split >2.5s (Trap 8 artifact!)")
    ax.axhline(-1.96, color="#c0392b", ls="--", lw=1.0, label="z = -1.96 (alpha = 0.05)")
    ax.axhline(0.0, color="#333333", lw=0.8)
    ax.set_xticks(x); ax.set_xticklabels(["1-Singer\ni.i.d.", "2-Singer\nOverlap", "3-Singer\nOverlap"])
    ax.set_ylabel("Within-Session Permutation z-score (MA)")
    ax.set_title("A. Trap 8: Zero-MA Synthetic Controls")
    ax.legend(frameon=False, loc="lower right", fontsize=7.2)
    ax.grid(axis="y", alpha=0.25)

    # 3B: Real 19 Whale Sessions: Split (2.5s) vs No-Split (10.0s) across Mechanisms at gap>0.5s & 0.8s
    ax = axes[1]
    rmap = {(r["seg_mode"], r["gap_thr_s"]): r for r in exp3["real_ma_mechanism"]}
    sp08 = rmap[("split_2.5s", 0.8)]; ns08 = rmap[("nosplit_10s", 0.8)]
    sp05 = rmap[("split_2.5s", 0.5)]; ns05 = rmap[("nosplit_10s", 0.5)]
    metrics = ["MA\n(gap>0.5s)", "Init d1\n(gap>0.5s)", "MA\n(gap>0.8s)", "Clust MA\n(gap>0.8s)", "Init d1\n(gap>0.8s)"]
    z_sp = [sp05["ma_z"], sp05["d1_z"], sp08["ma_z"], sp08["clust_ma_z"], sp08["d1_z"]]
    z_ns = [ns05["ma_z"], ns05["d1_z"], ns08["ma_z"], ns08["clust_ma_z"], ns08["d1_z"]]
    x = np.arange(len(metrics)); w = 0.35
    ax.bar(x - w / 2, z_sp, w, color="#e67e22", alpha=0.88, label="Split >2.5s (Trap 8 inflated)")
    ax.bar(x + w / 2, z_ns, w, color="#1f77b4", label="No-Split 10s (Trap 8 removed)")
    ax.axhline(-1.96, color="#c0392b", ls="--", lw=1.0)
    ax.axhline(0.0, color="#333333", lw=0.8)
    ax.set_xticks(x); ax.set_xticklabels(metrics, fontsize=7.5)
    ax.set_ylabel("Within-Session Permutation z-score")
    ax.set_title("B. Real 19 Whales: Split vs No-Split Mechanism")
    ax.legend(frameon=False, loc="lower right", fontsize=7.2)
    ax.grid(axis="y", alpha=0.25)

    # 3C: No-Split Falsification of Breath Depletion (Pre-Gap, Post-Gap, Position Slope) vs Surviving MA
    ax = axes[2]
    gaps_l = [0.5, 0.8, 1.2]
    x = np.arange(3); w = 0.22
    ax.bar(x - 1.5 * w, [rmap[("nosplit_10s", g)]["ma_rho"] for g in gaps_l], w, color="#1f77b4", label="MA (n vs mean_d)")
    ax.bar(x - 0.5 * w, [rmap[("nosplit_10s", g)]["d1_rho"] for g in gaps_l], w, color="#2ca02c", label="Initial unit d1 vs n")
    ax.bar(x + 0.5 * w, [rmap[("nosplit_10s", g)]["pre_gap_rho"] for g in gaps_l], w, color="#9b59b6", label="V vs Pre-bout gap")
    ax.bar(x + 1.5 * w, [rmap[("nosplit_10s", g)]["post_gap_rho"] for g in gaps_l], w, color="#c0392b", label="V vs Post-bout gap")
    ax.axhline(0.0, color="#333333", lw=0.8)
    ax.set_xticks(x); ax.set_xticklabels(["gap > 0.5 s", "gap > 0.8 s", "gap > 1.2 s"])
    ax.set_ylabel("Within-Session Centered Spearman rho")
    ax.set_title("C. No-Split Breath-Depletion & Planning Audit")
    ax.legend(frameon=False, loc="upper left", fontsize=7.0)
    ax.grid(axis="y", alpha=0.25)

    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "fig3_trap8_menzerath_mechanism.png"), dpi=140)
    plt.close()


def save_csv(path, rows):
    if not rows:
        return
    keys = list(rows[0].keys())
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow({k: (json.dumps(v) if isinstance(v, (dict, list)) else v) for k, v in r.items()})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--download", action="store_true")
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    if args.download:
        download_corpus(args.data_dir)

    print("Decoding & CRC-8/CRC-16 verifying all 23 FLAC prefixes...")
    audio_cache, unit_cache, meta_cache, corpus_records = {}, {}, {}, []
    tot_bytes = tot_frames = tot_err = 0
    for m in CORPUS_MANIFEST:
        fp = os.path.join(args.data_dir, f"{m['id']}.flac.part")
        trim_s = SONG_TRIM_S if m["cat"] == "song" else CTRL_TRIM_S
        xb, info = load_prefix_8k_trimmed(fp, trim_s)
        audio_cache[m["id"]] = xb
        us, ch = extract_units_all_modes(xb, max_dur=2.5)
        unit_cache[m["id"]] = us
        meta_cache[m["id"]] = ch
        tot_bytes += info["bytes"]; tot_frames += info["frames_crc_ok"]; tot_err += info["crc_errors"]
        rec = dict(m); rec.update(info); rec.update(ch)
        corpus_records.append(rec)

    print(f"Verified {len(CORPUS_MANIFEST)} files: {tot_bytes/1e6:.2f} MB, {tot_frames} frames, {tot_err} CRC errors.")
    print("Running Experiment 1 (Trap 7 Physics & Fish Chorus Stress Test)...")
    exp1 = run_exp1(audio_cache, unit_cache, meta_cache)
    print("Running Experiment 2 (4-Year #1208496153 Evolution, Jan Control & 232 km HI03 vs HI04)...")
    exp2 = run_exp2(unit_cache, meta_cache)
    print("Running Experiment 3 (Menzerath-Altmann Mechanism & Trap 8 Trough-Splitting Audit)...")
    exp3 = run_exp3(audio_cache, unit_cache)

    print("Rendering 3 figures & exporting CSV/JSON artifacts...")
    make_figures(args.out_dir, exp1, exp2, exp3)

    save_csv(os.path.join(args.out_dir, "exp1_trap7_and_controls.csv"), exp1["corpus_audit"])
    save_csv(os.path.join(args.out_dir, "exp2_4yr_evolution_panel.csv"), exp2["hi03_4yr_panel"])
    save_csv(os.path.join(args.out_dir, "exp3_ma_mechanism_and_trap8.csv"), exp3["real_ma_mechanism"])

    summary = {
        "total_audio_bytes": tot_bytes,
        "total_audio_mb": round(tot_bytes / 1e6, 2),
        "total_crc_verified_frames": tot_frames,
        "total_crc_errors": tot_err,
        "corpus": corpus_records,
        "exp1_trap7_physics": exp1,
        "exp2_4yr_dual_site_evolution": exp2,
        "exp3_ma_mechanism_trap8": exp3,
    }
    with open(os.path.join(args.out_dir, "results_r8.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)

    # Concise verification printout
    print("\n=== SUMMARY CHECK ===")
    print("Exp1 matched +14dB:", exp1["matched_unit_distortion_0_vs_14dB"])
    print("Exp1 fake drift 13D:", exp1["superposition_fake_drift_13D_noSNR"])
    print("Exp1 real hump vs fc_bias:", exp1["real_hump_vs_fc_bias"])
    print("Exp2 HI03 4yr key rows:")
    for r in exp2["hi03_4yr_panel"]:
        if r["feat"] in ("f13", "f4") and r["rule"] in ("1b_ent", "1b_plus"):
            print(f"  {r['subset']:22s} {r['mode']:3s} {r['rule']:7s} {r['feat']:3s} | JSD r={r['jsd_mantel_r']:+.4f} (p={r['jsd_p']:.4f}) | ED r={r['ed_mantel_r']:+.4f} (p={r['ed_p']:.4f})")
    print("Exp2 Jan21 ctrl:", exp2["jan_2021_month_matched_control"])
    print("Exp2 HI03 vs HI04:", {k: (v["permanova_ed"], v["cos_drift_2020_2022"], v["p_cos_onesided"]) for k, v in exp2["dual_site_hi03_hi04_232km"].items()})
    print("Exp3 Zipf OOS:", exp3["zipf_brevity_oos_19sess"])
    print("Exp3 Trap 8 synthetic:")
    for r in exp3["synthetic_trap8_controls"]:
        print(f"  {r['condition']:26s} | ma_rho={r['ma_rho']:+.4f} (null={r['ma_null_mean']:+.4f}) z={r['ma_z']:+.2f} p={r['ma_p']:.4f} | d1_z={r['d1_z']:+.2f}")
    print("Exp3 Real mechanism:")
    for r in exp3["real_ma_mechanism"]:
        print(f"  {r['seg_mode']:11s} gap>{r['gap_thr_s']:.1f}s (N={r['n_bouts']:3d}) | MA={r['ma_rho']:+.3f}(z={r['ma_z']:+.2f},p={r['ma_p']:.4f}) | d1={r['d1_rho']:+.3f}(z={r['d1_z']:+.2f},p={r['d1_p']:.4f}) | Clust={r['clust_ma_z']:+.2f}(p={r['clust_ma_p']:.4f}) | pos={r['pos_slope_rho']:+.3f}(p={r['pos_slope_p']:.3f}) | pre={r['pre_gap_rho']:+.3f}(p={r['pre_gap_p']:.3f}) | post={r['post_gap_rho']:+.3f}(p={r['post_gap_p']:.3f})")


if __name__ == "__main__":
    main()
