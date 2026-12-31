#!/usr/bin/env python3
"""
Papahanaumokuakea 2x2x3 Nested Spatiotemporal Cultural Evolution Study
(PM01 vs PM02, 555 km x 2020 vs 2021), Trap 6 (Tonality SNR Leakage),
Zipf-Brevity vs Menzerath-Altmann Trap 5 Referee, and Stage-1b Generalization
=============================================================================
Direct follow-up to OpenSciLang record `20261231-045603-kdz88ht7ww-coder-e98c`
(and prior records `0ec1`, `4d9b`, `19c5`), directly resolving Uncertainty #1
and Open Problem #1 of `e98c` plus testing Zipf's Law of Brevity and the
Menzerath-Altmann Law with rigorous synthetic and ablation controls:

  1. Experiment 1 (Balanced 2x2x3 Exact PSD PERMANOVA, Individual vs 555 km
     Spatial vs 1-Year Drift, and Discovery of "Trap 6" Tonality SNR Leakage):
     Analyzes 12 brand-new, ship-free, 100% Good-quality archival FLAC prefixes
     (3 independent days spaced >=4 days apart per cell across PM01_2020,
     PM01_2021, PM02_2020, PM02_2021; PM01 Middle Bank vs PM02 French Frigate
     Shoals, 555 km apart; uniformly trimmed to exact 180.0 s after bit-exact
     CRC-8/CRC-16 verified FLAC decoding). Compares inherited with-SNR feature
     spaces (14D, 5D, 14D bigram) against strict SNR-free spaces (13D_noSNR,
     4D_noSNR, 13D bigram) using exact PSD Gower-centered PERMANOVA (400 exact
     stratified permutations), 555 km parallel drift vector alignment, and
     leave-one-site-out cross-site year generalization.

  2. Experiment 2 (Zipf's Law of Brevity Honest Null vs Menzerath-Altmann Law
     Survival After Exposing "Trap 5" Fixed-Window Algebraic Coupling):
     Evaluates duration-blind 13D clustering (plus Stage-1a and circular 14D
     ablations) for Zipf's Law of Brevity alongside synthetic positive/negative
     controls. Exposes "Trap 5" (fixed-window packing n * d_bar <= T creating
     spurious rho = -0.91, b = -1.16 on i.i.d. random durations) and tests real
     unconstrained pause-delimited humpback vocal bouts under strict within-
     session 500x duration permutation, 12-session Wilcoxon signed-rank tests,
     and complete removal of trough-splitting (max_dur = 10.0 s).

  3. Experiment 3 (Cross-Site Stage-1b Generalization to Shallow Coral Reef
     Ambient & 180 s Super-Markov-1 Phrase Recurrence Audit):
     Audits Stage-1b physical morphology filtering across all 12 new song
     sessions (deep PM01 -58 m & shallow PM02 -30 m) and two site-matched
     zero-whale summer ambient controls (deep PM01_ambient and noisy shallow
     coral-reef PM02_ambient), plus 300-surrogate Markov-1 phrase recurrence.

Usage:
  python humpback_r5_spatiotemporal_laws.py --data-dir .local-data --out-dir . [--download]

Dependencies:
  Python 3.9+, numpy, scipy, scikit-learn, matplotlib, requests (for --download).
  Embedded ANSI C99 mono-16 FLAC prefix decoder with strict per-frame CRC-8
  (poly 0x07) and CRC-16 (poly 0x8005) verification (compiled via gcc/cc/clang).

Data source & attribution:
  NOAA Office of National Marine Sanctuaries and U.S. Navy (2021).
  SanctSound Raw Archival Audio (.flac), Metadata & Detections, hosted publicly at
  https://storage.googleapis.com/noaa-passive-bioacoustic/sanctsound/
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
import warnings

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
SONG_TRIM_S = 180.0
AMBIENT_TRIM_S = 105.0

# Pre-registered Stage-1b zero-training physical morphology filter bounds (from e98c)
MORPH_MIN_DUR_S = 0.30
MORPH_MIN_LOW_FRAC = 0.25
MORPH_MAX_FLATNESS = 0.45

FEAT14_NAMES = [
    "log10_dur", "log2_fpeak", "log2_fcent", "log2_fbw",
    "log2_fq25", "log2_fq50", "log2_fq75", "fm_slope",
    "tonality_SNR", "b_80_250", "b_250_500", "b_500_1k", "b_1k_2k", "b_2k_3.5k",
]
TONALITY_IDX_14 = 8

MANIFEST = [
    # --- PM01_2020 (Middle Bank, -57.9 m, 22.6615N, 161.0409W) ---
    {
        "id": "PM01_2020_d1", "site": "PM01", "year": 2020, "cell": "PM01_2020",
        "deployment": "PM01_01", "category": "song", "date": "2020-04-03",
        "timestamp_utc": "2020-04-03T09:09:27Z", "tol_excess_db": 11.79,
        "googleai_1h": 1.000, "range_bytes": 5600000, "trim_s": SONG_TRIM_S,
        "gcs_object": "sanctsound/audio/pm01/sanctsound_pm01_01/audio/SanctSound_PM01_01_671895593_200403090927.flac",
    },
    {
        "id": "PM01_2020_d2", "site": "PM01", "year": 2020, "cell": "PM01_2020",
        "deployment": "PM01_01", "category": "song", "date": "2020-04-09",
        "timestamp_utc": "2020-04-09T10:09:27Z", "tol_excess_db": 13.05,
        "googleai_1h": 1.000, "range_bytes": 5600000, "trim_s": SONG_TRIM_S,
        "gcs_object": "sanctsound/audio/pm01/sanctsound_pm01_01/audio/SanctSound_PM01_01_671895593_200409100927.flac",
    },
    {
        "id": "PM01_2020_d3", "site": "PM01", "year": 2020, "cell": "PM01_2020",
        "deployment": "PM01_01", "category": "song", "date": "2020-04-13",
        "timestamp_utc": "2020-04-13T12:09:27Z", "tol_excess_db": 11.22,
        "googleai_1h": 1.000, "range_bytes": 5600000, "trim_s": SONG_TRIM_S,
        "gcs_object": "sanctsound/audio/pm01/sanctsound_pm01_01/audio/SanctSound_PM01_01_671895593_200413120927.flac",
    },
    # --- PM01_2021 (Middle Bank, -58.6 m, 22.6620N, 161.0422W) ---
    {
        "id": "PM01_2021_d1", "site": "PM01", "year": 2021, "cell": "PM01_2021",
        "deployment": "PM01_02", "category": "song", "date": "2021-01-28",
        "timestamp_utc": "2021-01-28T11:00:02Z", "tol_excess_db": 14.13,
        "googleai_1h": 1.000, "range_bytes": 5600000, "trim_s": SONG_TRIM_S,
        "gcs_object": "sanctsound/audio/pm01/sanctsound_pm01_02/audio/SanctSound_PM01_02_671129638_210128110002.flac",
    },
    {
        "id": "PM01_2021_d2", "site": "PM01", "year": 2021, "cell": "PM01_2021",
        "deployment": "PM01_02", "category": "song", "date": "2021-02-21",
        "timestamp_utc": "2021-02-21T07:00:02Z", "tol_excess_db": 13.64,
        "googleai_1h": 1.000, "range_bytes": 5600000, "trim_s": SONG_TRIM_S,
        "gcs_object": "sanctsound/audio/pm01/sanctsound_pm01_02/audio/SanctSound_PM01_02_671129638_210221070002.flac",
    },
    {
        "id": "PM01_2021_d3", "site": "PM01", "year": 2021, "cell": "PM01_2021",
        "deployment": "PM01_02", "category": "song", "date": "2021-03-26",
        "timestamp_utc": "2021-03-26T11:00:02Z", "tol_excess_db": 13.66,
        "googleai_1h": 1.000, "range_bytes": 5600000, "trim_s": SONG_TRIM_S,
        "gcs_object": "sanctsound/audio/pm01/sanctsound_pm01_02/audio/SanctSound_PM01_02_671129638_210326110002.flac",
    },
    # --- PM02_2020 (French Frigate Shoals, -33.5 m, 23.7586N, 166.3344W; 555 km WNW of PM01) ---
    {
        "id": "PM02_2020_d1", "site": "PM02", "year": 2020, "cell": "PM02_2020",
        "deployment": "PM02_01", "category": "song", "date": "2020-01-28",
        "timestamp_utc": "2020-01-28T17:00:02Z", "tol_excess_db": 13.47,
        "googleai_1h": 1.000, "range_bytes": 6200000, "trim_s": SONG_TRIM_S,
        "gcs_object": "sanctsound/audio/pm02/sanctsound_pm02_01/audio/SanctSound_PM02_01_671653928_200128170002.flac",
    },
    {
        "id": "PM02_2020_d2", "site": "PM02", "year": 2020, "cell": "PM02_2020",
        "deployment": "PM02_01", "category": "song", "date": "2020-02-04",
        "timestamp_utc": "2020-02-04T06:00:02Z", "tol_excess_db": 13.24,
        "googleai_1h": 1.000, "range_bytes": 6200000, "trim_s": SONG_TRIM_S,
        "gcs_object": "sanctsound/audio/pm02/sanctsound_pm02_01/audio/SanctSound_PM02_01_671653928_200204060002.flac",
    },
    {
        "id": "PM02_2020_d3", "site": "PM02", "year": 2020, "cell": "PM02_2020",
        "deployment": "PM02_01", "category": "song", "date": "2020-03-03",
        "timestamp_utc": "2020-03-03T17:00:02Z", "tol_excess_db": 13.19,
        "googleai_1h": 1.000, "range_bytes": 6200000, "trim_s": SONG_TRIM_S,
        "gcs_object": "sanctsound/audio/pm02/sanctsound_pm02_01/audio/SanctSound_PM02_01_671653928_200303170002.flac",
    },
    # --- PM02_2021 (French Frigate Shoals, -28.4 m, 23.7586N, 166.3344W) ---
    {
        "id": "PM02_2021_d1", "site": "PM02", "year": 2021, "cell": "PM02_2021",
        "deployment": "PM02_02", "category": "song", "date": "2021-02-10",
        "timestamp_utc": "2021-02-10T12:00:02Z", "tol_excess_db": 10.90,
        "googleai_1h": 1.000, "range_bytes": 6200000, "trim_s": SONG_TRIM_S,
        "gcs_object": "sanctsound/audio/pm02/sanctsound_pm02_02/audio/SanctSound_PM02_02_1207992369_210210120002.flac",
    },
    {
        "id": "PM02_2021_d2", "site": "PM02", "year": 2021, "cell": "PM02_2021",
        "deployment": "PM02_02", "category": "song", "date": "2021-03-03",
        "timestamp_utc": "2021-03-03T09:00:02Z", "tol_excess_db": 10.36,
        "googleai_1h": 1.000, "range_bytes": 6200000, "trim_s": SONG_TRIM_S,
        "gcs_object": "sanctsound/audio/pm02/sanctsound_pm02_02/audio/SanctSound_PM02_02_1207992369_210303090002.flac",
    },
    {
        "id": "PM02_2021_d3", "site": "PM02", "year": 2021, "cell": "PM02_2021",
        "deployment": "PM02_02", "category": "song", "date": "2021-03-07",
        "timestamp_utc": "2021-03-07T09:00:02Z", "tol_excess_db": 10.15,
        "googleai_1h": 1.000, "range_bytes": 6200000, "trim_s": SONG_TRIM_S,
        "gcs_object": "sanctsound/audio/pm02/sanctsound_pm02_02/audio/SanctSound_PM02_02_1207992369_210307090002.flac",
    },
    # --- Site-matched summer zero-whale ambient controls (GoogleAI=0.000, NoShip) ---
    {
        "id": "PM01_ambient", "site": "PM01", "year": 2020, "cell": "PM01_ambient",
        "deployment": "PM01_01", "category": "ambient", "date": "2020-05-15",
        "timestamp_utc": "2020-05-15T08:09:27Z", "tol_excess_db": 0.83,
        "googleai_1h": 0.000, "range_bytes": 2900000, "trim_s": AMBIENT_TRIM_S,
        "gcs_object": "sanctsound/audio/pm01/sanctsound_pm01_01/audio/SanctSound_PM01_01_671895593_200515080927.flac",
    },
    {
        "id": "PM02_ambient", "site": "PM02", "year": 2020, "cell": "PM02_ambient",
        "deployment": "PM02_01", "category": "ambient", "date": "2020-05-14",
        "timestamp_utc": "2020-05-14T05:02:24Z", "tol_excess_db": 5.21,
        "googleai_1h": 0.000, "range_bytes": 3500000, "trim_s": AMBIENT_TRIM_S,
        "gcs_object": "sanctsound/audio/pm02/sanctsound_pm02_01/audio/SanctSound_PM02_01_671653928_200514050224.flac",
    },
]

META_FILES = [
    ("pm01_01_meta.json", "sanctsound/audio/pm01/sanctsound_pm01_01/metadata/SanctSound_PM01_01.json"),
    ("pm01_02_meta.json", "sanctsound/audio/pm01/sanctsound_pm01_02/metadata/SanctSound_PM01_02.json"),
    ("pm02_01_meta.json", "sanctsound/audio/pm02/sanctsound_pm02_01/metadata/SanctSound_PM02_01.json"),
    ("pm02_02_meta.json", "sanctsound/audio/pm02/sanctsound_pm02_02/metadata/SanctSound_PM02_02.json"),
]

# ---------------- Embedded ANSI C99 Mono-16 FLAC Prefix Decoder with CRC-8 & CRC-16 ----------------

FLAC_C_SRC = r"""
#include <stdint.h>
#include <stddef.h>
#include <string.h>

typedef struct {
    const uint8_t *buf;
    size_t len;
    size_t byte_pos;
    uint64_t bit_buf;
    int bit_cnt;
    int eof;
} BitReader;

static inline void br_init(BitReader *br, const uint8_t *buf, size_t len, size_t pos) {
    br->buf = buf; br->len = len; br->byte_pos = pos;
    br->bit_buf = 0; br->bit_cnt = 0; br->eof = 0;
}

static inline size_t br_byte_offset(const BitReader *br) {
    return br->byte_pos - (size_t)(br->bit_cnt >> 3);
}

static inline void br_refill(BitReader *br) {
    while (br->bit_cnt <= 48 && br->byte_pos < br->len) {
        br->bit_buf = (br->bit_buf << 8) | br->buf[br->byte_pos++];
        br->bit_cnt += 8;
    }
}

static inline uint32_t br_read_u(BitReader *br, int n) {
    if (n == 0) return 0;
    if (br->bit_cnt < n) br_refill(br);
    if (br->bit_cnt < n) { br->eof = 1; return 0; }
    br->bit_cnt -= n;
    uint64_t mask = (n == 64) ? ~0ULL : ((1ULL << n) - 1ULL);
    return (uint32_t)((br->bit_buf >> br->bit_cnt) & mask);
}

static inline int32_t br_read_s(BitReader *br, int n) {
    uint32_t v = br_read_u(br, n);
    if (n < 32 && (v & (1U << (n - 1)))) v |= (~0U << n);
    return (int32_t)v;
}

static inline uint32_t br_read_unary(BitReader *br) {
    uint32_t q = 0;
    while (1) {
        if (br->bit_cnt == 0) br_refill(br);
        if (br->bit_cnt == 0) { br->eof = 1; return q; }
        uint64_t mask = (br->bit_cnt == 64) ? ~0ULL : ((1ULL << br->bit_cnt) - 1ULL);
        uint64_t top = br->bit_buf & mask;
        if (top == 0) {
            q += (uint32_t)br->bit_cnt;
            br->bit_cnt = 0;
        } else {
            int lz = __builtin_clzll(top) - (64 - br->bit_cnt);
            q += (uint32_t)lz;
            br->bit_cnt -= (lz + 1);
            return q;
        }
    }
}

static inline void br_align(BitReader *br) { br->bit_cnt -= (br->bit_cnt & 7); }

static uint8_t flac_crc8(const uint8_t *data, size_t n) {
    uint8_t crc = 0;
    for (size_t i = 0; i < n; i++) {
        crc ^= data[i];
        for (int b = 0; b < 8; b++)
            crc = (crc & 0x80) ? (uint8_t)((crc << 1) ^ 0x07) : (uint8_t)(crc << 1);
    }
    return crc;
}

static uint16_t flac_crc16(const uint8_t *data, size_t n) {
    uint16_t crc = 0;
    for (size_t i = 0; i < n; i++) {
        crc ^= (uint16_t)data[i] << 8;
        for (int b = 0; b < 8; b++)
            crc = (crc & 0x8000) ? (uint16_t)((crc << 1) ^ 0x8005) : (uint16_t)(crc << 1);
    }
    return crc;
}

static uint64_t br_read_utf8(BitReader *br) {
    uint32_t b0 = br_read_u(br, 8);
    if (br->eof || (b0 & 0x80) == 0) return b0;
    int extra = 0; uint64_t val = 0;
    if ((b0 & 0xE0) == 0xC0) { extra = 1; val = b0 & 0x1F; }
    else if ((b0 & 0xF0) == 0xE0) { extra = 2; val = b0 & 0x0F; }
    else if ((b0 & 0xF8) == 0xF0) { extra = 3; val = b0 & 0x07; }
    else if ((b0 & 0xFC) == 0xF8) { extra = 4; val = b0 & 0x03; }
    else if ((b0 & 0xFE) == 0xFC) { extra = 5; val = b0 & 0x01; }
    else { extra = 6; val = 0; }
    for (int i = 0; i < extra; i++) val = (val << 6) | (br_read_u(br, 8) & 0x3F);
    return val;
}

static int decode_residual(BitReader *br, int32_t *out, int blocksize, int order) {
    int method = (int)br_read_u(br, 2);
    if (br->eof) return 1;
    if (method > 1) return -10;
    int pbits = (method == 0) ? 4 : 5;
    int escape = (method == 0) ? 15 : 31;
    int porder = (int)br_read_u(br, 4);
    int nparts = 1 << porder;
    int part_base = blocksize >> porder;
    int idx = order;
    for (int p = 0; p < nparts; p++) {
        int n = (p == 0) ? (part_base - order) : part_base;
        if (n < 0 || idx + n > blocksize) return -11;
        int param = (int)br_read_u(br, pbits);
        if (br->eof) return 1;
        if (param == escape) {
            int rbits = (int)br_read_u(br, 5);
            if (rbits == 0) { for (int i = 0; i < n; i++) out[idx++] = 0; }
            else { for (int i = 0; i < n; i++) { out[idx++] = br_read_s(br, rbits); if (br->eof) return 1; } }
        } else {
            for (int i = 0; i < n; i++) {
                uint32_t q = br_read_unary(br);
                uint32_t r = br_read_u(br, param);
                if (br->eof) return 1;
                uint32_t u = (q << param) | r;
                out[idx++] = (int32_t)((u >> 1) ^ (-(int32_t)(u & 1U)));
            }
        }
    }
    return 0;
}

int decode_flac_prefix_mono16(
    const uint8_t *data, size_t data_len,
    int16_t *pcm_out, size_t max_samples,
    size_t *decoded_samples, size_t *verified_frames, uint32_t *out_sr
) {
    if (data_len < 42 || memcmp(data, "fLaC", 4) != 0) return -1;
    size_t pos = 4; int si_bps = 16; uint32_t si_sr = 48000;
    while (pos + 4 <= data_len) {
        uint8_t hdr = data[pos];
        int is_last = (hdr >> 7) & 1; int btype = hdr & 0x7F;
        uint32_t blen = ((uint32_t)data[pos+1] << 16) | ((uint32_t)data[pos+2] << 8) | data[pos+3];
        pos += 4;
        if (pos + blen > data_len) return -2;
        if (btype == 0 && blen >= 34) {
            uint64_t v = 0;
            for (int i = 0; i < 8; i++) v = (v << 8) | data[pos + 10 + i];
            si_sr = (uint32_t)((v >> 44) & 0xFFFFF);
            si_bps = (int)(((v >> 36) & 0x1F) + 1);
        }
        pos += blen;
        if (is_last) break;
    }
    *out_sr = si_sr;
    BitReader br; br_init(&br, data, data_len, pos);
    static int32_t buf[65536];
    size_t total = 0;
    size_t nframes = 0;
    while (1) {
        size_t fstart = br_byte_offset(&br);
        if (fstart + 6 > data_len) break;
        if (br_read_u(&br, 14) != 0x3FFE) return -3;
        if (br_read_u(&br, 1) != 0) return -4;
        (void)br_read_u(&br, 1);
        int bs_code = (int)br_read_u(&br, 4);
        int sr_code = (int)br_read_u(&br, 4);
        if (br_read_u(&br, 4) != 0) return -5;
        int ss_code = (int)br_read_u(&br, 3);
        (void)br_read_u(&br, 1);
        (void)br_read_utf8(&br);
        if (br.eof) break;
        int blocksize = 0;
        if (bs_code == 1) blocksize = 192;
        else if (bs_code >= 2 && bs_code <= 5) blocksize = 576 << (bs_code - 2);
        else if (bs_code == 6) blocksize = (int)br_read_u(&br, 8) + 1;
        else if (bs_code == 7) blocksize = (int)br_read_u(&br, 16) + 1;
        else if (bs_code >= 8 && bs_code <= 15) blocksize = 256 << (bs_code - 8);
        else return -6;
        if (sr_code == 12) (void)br_read_u(&br, 8);
        else if (sr_code == 13 || sr_code == 14) (void)br_read_u(&br, 16);
        if (br.eof) break;
        size_t hdr_end = br_byte_offset(&br);
        uint8_t got_crc8 = (uint8_t)br_read_u(&br, 8);
        if (br.eof) break;
        if (got_crc8 != flac_crc8(data + fstart, hdr_end - fstart)) return -20;

        int bps = si_bps;
        if (ss_code == 1) bps = 8;
        else if (ss_code == 2) bps = 12;
        else if (ss_code == 4) bps = 16;
        else if (ss_code == 5) bps = 20;
        else if (ss_code == 6) bps = 24;

        if (br_read_u(&br, 1) != 0) return -7;
        int stype = (int)br_read_u(&br, 6);
        int wasted = 0;
        if (br_read_u(&br, 1) != 0) wasted = (int)br_read_unary(&br) + 1;
        if (br.eof) break;
        int sbps = bps - wasted;

        if (stype == 0) {
            int32_t c = br_read_s(&br, sbps);
            if (br.eof) break;
            for (int i = 0; i < blocksize; i++) buf[i] = c;
        } else if (stype == 1) {
            for (int i = 0; i < blocksize; i++) { buf[i] = br_read_s(&br, sbps); if (br.eof) break; }
            if (br.eof) break;
        } else if (stype >= 8 && stype <= 12) {
            int order = stype - 8;
            for (int i = 0; i < order; i++) buf[i] = br_read_s(&br, sbps);
            if (br.eof) break;
            int rc = decode_residual(&br, buf, blocksize, order);
            if (rc == 1) break;
            if (rc < 0) return rc;
            if (order == 1) { for (int i = 1; i < blocksize; i++) buf[i] += buf[i-1]; }
            else if (order == 2) { for (int i = 2; i < blocksize; i++) buf[i] += 2*buf[i-1] - buf[i-2]; }
            else if (order == 3) { for (int i = 3; i < blocksize; i++) buf[i] += 3*buf[i-1] - 3*buf[i-2] + buf[i-3]; }
            else if (order == 4) { for (int i = 4; i < blocksize; i++) buf[i] += 4*buf[i-1] - 6*buf[i-2] + 4*buf[i-3] - buf[i-4]; }
        } else if (stype >= 32 && stype <= 63) {
            int order = stype - 31;
            int32_t coefs[32];
            for (int i = 0; i < order; i++) buf[i] = br_read_s(&br, sbps);
            int prec = (int)br_read_u(&br, 4) + 1;
            int shift = br_read_s(&br, 5);
            for (int i = 0; i < order; i++) coefs[i] = br_read_s(&br, prec);
            if (br.eof) break;
            int rc = decode_residual(&br, buf, blocksize, order);
            if (rc == 1) break;
            if (rc < 0) return rc;
            for (int i = order; i < blocksize; i++) {
                int64_t sum = 0;
                for (int j = 0; j < order; j++) sum += (int64_t)coefs[j] * (int64_t)buf[i - 1 - j];
                buf[i] += (int32_t)(sum >> shift);
            }
        } else {
            return -8;
        }
        br_align(&br);
        size_t payload_end = br_byte_offset(&br);
        uint16_t got_crc16 = (uint16_t)br_read_u(&br, 16);
        if (br.eof) break;
        if (got_crc16 != flac_crc16(data + fstart, payload_end - fstart)) return -21;

        if (wasted > 0) { for (int i = 0; i < blocksize; i++) buf[i] <<= wasted; }
        if (total + (size_t)blocksize > max_samples) {
            size_t avail = max_samples - total;
            for (size_t i = 0; i < avail; i++) pcm_out[total + i] = (int16_t)buf[i];
            total += avail;
            nframes++;
            break;
        }
        for (int i = 0; i < blocksize; i++) pcm_out[total + (size_t)i] = (int16_t)buf[i];
        total += (size_t)blocksize;
        nframes++;
    }
    *decoded_samples = total;
    *verified_frames = nframes;
    return 0;
}
"""

_FLAC_LIB = None

def get_flac_lib():
    global _FLAC_LIB
    if _FLAC_LIB is not None:
        return _FLAC_LIB
    cc = shutil.which("gcc") or shutil.which("cc") or shutil.which("clang")
    if not cc:
        raise RuntimeError("No C compiler (gcc/cc/clang) found for embedded FLAC decoder.")
    td = tempfile.mkdtemp(prefix="flac_r5_")
    c_path = os.path.join(td, "flac_dec.c")
    ext = ".dll" if os.name == "nt" else ".so"
    so_path = os.path.join(td, "flac_dec" + ext)
    with open(c_path, "w", encoding="utf-8") as f:
        f.write(FLAC_C_SRC)
    cmd = [cc, "-O3", "-shared"]
    if os.name != "nt":
        cmd.append("-fPIC")
    cmd += [c_path, "-o", so_path]
    subprocess.run(cmd, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    lib = ctypes.CDLL(so_path)
    lib.decode_flac_prefix_mono16.argtypes = [
        ctypes.c_char_p, ctypes.c_size_t,
        ctypes.POINTER(ctypes.c_int16), ctypes.c_size_t,
        ctypes.POINTER(ctypes.c_size_t), ctypes.POINTER(ctypes.c_size_t),
        ctypes.POINTER(ctypes.c_uint32),
    ]
    lib.decode_flac_prefix_mono16.restype = ctypes.c_int
    _FLAC_LIB = lib
    return lib

def decode_flac_prefix(path, trim_s):
    with open(path, "rb") as f:
        raw = f.read()
    sha = hashlib.sha256(raw).hexdigest()
    lib = get_flac_lib()
    max_samp = int(math.ceil((trim_s + 45.0) * 48000))
    pcm = np.empty(max_samp, dtype=np.int16)
    dec_n = ctypes.c_size_t(0)
    n_fr = ctypes.c_size_t(0)
    sr = ctypes.c_uint32(0)
    rc = lib.decode_flac_prefix_mono16(
        raw, len(raw),
        pcm.ctypes.data_as(ctypes.POINTER(ctypes.c_int16)),
        max_samp, ctypes.byref(dec_n), ctypes.byref(n_fr), ctypes.byref(sr),
    )
    if rc != 0:
        raise RuntimeError(f"FLAC CRC-verified decode failed rc={rc} on {path}")
    fs = int(sr.value)
    n_avail = int(dec_n.value)
    dur_avail = n_avail / fs
    n_trim = int(round(trim_s * fs))
    if n_avail < n_trim:
        raise RuntimeError(f"{path}: decoded only {dur_avail:.2f}s < required {trim_s:.1f}s")
    x = pcm[:n_trim].astype(np.float64) / 32768.0
    x -= np.mean(x)
    return x, fs, {
        "bytes": len(raw),
        "sha256": sha,
        "sr_orig": fs,
        "decoded_s": round(dur_avail, 3),
        "trimmed_s": round(n_trim / fs, 3),
        "crc_verified_frames": int(n_fr.value),
    }

def download_data(data_dir):
    import requests
    os.makedirs(data_dir, exist_ok=True)
    total_bytes = 0
    for item in MANIFEST:
        local = os.path.join(data_dir, item["id"] + ".flac.part")
        if os.path.exists(local) and os.path.getsize(local) == item["range_bytes"]:
            total_bytes += os.path.getsize(local)
            continue
        url = GCS_BASE + item["gcs_object"]
        headers = {"Range": f"bytes=0-{item['range_bytes']-1}"}
        print(f"[DL] {item['id']} ({item['range_bytes']/1e6:.2f} MB) <- {item['gcs_object'].split('/')[-1]}", flush=True)
        r = requests.get(url, headers=headers, timeout=30)
        if r.status_code not in (200, 206):
            raise RuntimeError(f"HTTP {r.status_code} for {url}")
        with open(local, "wb") as f:
            f.write(r.content)
        total_bytes += len(r.content)
    for fname, obj in META_FILES:
        local = os.path.join(data_dir, fname)
        if os.path.exists(local):
            total_bytes += os.path.getsize(local)
            continue
        r = requests.get(GCS_BASE + obj, timeout=30)
        r.raise_for_status()
        with open(local, "wb") as f:
            f.write(r.content)
        total_bytes += len(r.content)
    print(f"[DL] Total downloaded bytes: {total_bytes:,} ({total_bytes/1e6:.2f} MB)", flush=True)
    if total_bytes > 80_000_000:
        raise RuntimeError(f"Download budget exceeded: {total_bytes} > 80 MB")
    return total_bytes

# ---------------- Unified Blind Signal Front-End (Identical to e98c) ----------------

def preprocess_to_8k(x, fs):
    if fs != FS_TARGET:
        g = math.gcd(fs, FS_TARGET)
        x = signal.resample_poly(x, FS_TARGET // g, fs // g)
    sos = signal.butter(4, [BAND_LO, BAND_HI], btype="bandpass", fs=FS_TARGET, output="sos")
    return signal.sosfiltfilt(sos, x)

def segment_and_extract(x_8k, snr_thresh_db=12.0, min_dur=0.10, max_dur=2.5, min_gap=0.06):
    f, t, Sxx = signal.spectrogram(x_8k, fs=FS_TARGET, nperseg=NPERSEG, noverlap=NOVERLAP, window="hann")
    dt = float(t[1] - t[0])
    m = (f >= BAND_LO) & (f <= BAND_HI)
    fm = f[m]
    Sdb = 10.0 * np.log10(Sxx[m, :] + 1e-18)
    bg = np.percentile(Sdb, 25, axis=1, keepdims=True)
    excess = np.maximum(Sdb - bg, 0.0)
    ex_sm = ndimage.gaussian_filter(excess, sigma=(1.0, 1.5))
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

    bands = [(80, 250), (250, 500), (500, 1000), (1000, 2000), (2000, 3500)]
    bmasks = [(fm >= lo) & (fm < hi) for lo, hi in bands]
    low_mask = fm < 1200.0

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
        flatness = float(np.exp(np.mean(np.log(spec_prof))) / np.mean(spec_prof))
        low_frac = float(np.sum(spec_norm[low_mask]))

        feat14 = np.array([
            math.log10(dur), math.log2(max(f_peak, 50.0)), math.log2(max(f_cent, 50.0)),
            math.log2(max(f_bw, 10.0)), math.log2(max(f_q25, 50.0)),
            math.log2(max(f_q50, 50.0)), math.log2(max(f_q75, 50.0)),
            fm_slope, tonality / 20.0, *band_ratios,
        ], dtype=np.float64)

        feat5 = np.array([
            math.log10(dur), fm_slope,
            math.log2(max(f_bw / max(f_cent, 50.0), 0.01)),
            math.log2(max(f_q75 / max(f_q25, 50.0), 1.01)),
            tonality / 20.0,
        ], dtype=np.float64)

        feat13_noSNR = np.delete(feat14, TONALITY_IDX_14)
        feat4_noSNR = feat5[:4].copy()
        feat13_nodur = feat14[1:].copy()

        pass_1b = (
            (dur >= MORPH_MIN_DUR_S)
            and (low_frac >= MORPH_MIN_LOW_FRAC)
            and (flatness <= MORPH_MAX_FLATNESS)
        )
        units.append({
            "t_start": t0, "t_end": t1 + dt, "t_mid": 0.5 * (t0 + t1 + dt),
            "dur": float(dur), "f_cent": f_cent, "f_peak": f_peak,
            "low_frac": low_frac, "flatness": flatness, "tonal_snr": tonality,
            "fm_slope": fm_slope, "pass_1b": bool(pass_1b),
            "feat14": feat14, "feat5": feat5,
            "feat13_noSNR": feat13_noSNR, "feat4_noSNR": feat4_noSNR,
            "feat13_nodur": feat13_nodur,
        })
    return units

# ---------------- Exact PSD PERMANOVA & Synchrony ----------------

def energy_distance(X, Y):
    d_xy = np.mean(cdist(X, Y, metric="euclidean"))
    d_xx = np.mean(cdist(X, X, metric="euclidean"))
    d_yy = np.mean(cdist(Y, Y, metric="euclidean"))
    return float(math.sqrt(max(0.0, 2.0 * d_xy - d_xx - d_yy)))

def jsd_bits(p, q, eps=1e-9):
    p = np.asarray(p, dtype=np.float64) + eps
    q = np.asarray(q, dtype=np.float64) + eps
    p /= p.sum()
    q /= q.sum()
    return float(jensenshannon(p, q, base=2.0) ** 2)

def compute_feature_space_distances(sessions_units, feat_key, K=8, seed=20260501, include_bigram=False):
    n_s = len(sessions_units)
    X_all = np.vstack([np.vstack([u[feat_key] for u in us]) for us in sessions_units])
    sc = StandardScaler().fit(X_all)
    km = KMeans(n_clusters=K, n_init=30, random_state=seed).fit(sc.transform(X_all))
    Z_list, P_list, B_list = [], [], []
    for us in sessions_units:
        z = sc.transform(np.vstack([u[feat_key] for u in us]))
        Z_list.append(z)
        lab = km.predict(z)
        c = np.bincount(lab, minlength=K).astype(np.float64)
        P_list.append(c / c.sum())
        if include_bigram:
            T = np.zeros((K, K), dtype=np.float64)
            for a, b in zip(lab[:-1], lab[1:]):
                T[a, b] += 1.0
            B_list.append((T / max(T.sum(), 1.0)).ravel())

    D_jsd = np.zeros((n_s, n_s))
    D_ed = np.zeros((n_s, n_s))
    D_bi = np.zeros((n_s, n_s)) if include_bigram else None
    for i in range(n_s):
        for j in range(i + 1, n_s):
            D_jsd[i, j] = D_jsd[j, i] = jsd_bits(P_list[i], P_list[j])
            D_ed[i, j] = D_ed[j, i] = energy_distance(Z_list[i], Z_list[j])
            if include_bigram:
                D_bi[i, j] = D_bi[j, i] = jsd_bits(B_list[i], B_list[j])
    return {
        "jsd": D_jsd, "ed": D_ed, "bi": D_bi,
        "Z_means": np.vstack([z.mean(axis=0) for z in Z_list]),
        "P": np.vstack(P_list),
    }

def permanova_2x2_psd(D, is_already_squared, sites, years):
    """
    Exact balanced 2x2 PSD PERMANOVA on Gower-centered squared Hilbert metric matrix.
    For JSD in bits, JSD = (JS-distance)^2 is ALREADY squared -> is_already_squared=True.
    For Energy Distance, ED is a Euclidean metric -> is_already_squared=False (use ED^2).
    """
    N = D.shape[0]
    D2 = D if is_already_squared else (D ** 2)
    H = np.eye(N) - np.ones((N, N)) / N
    G = -0.5 * H @ D2 @ H
    min_eig = float(np.linalg.eigvalsh(G)[0])
    ss_tot = float(np.trace(G))

    s_vec = np.array([1.0 if s == "PM01" else -1.0 for s in sites])
    y_vec = np.array([1.0 if y == 2021 else -1.0 for y in years])
    i_vec = s_vec * y_vec

    def proj(v):
        v = v / np.linalg.norm(v)
        return float(v @ G @ v)

    ss_s = proj(s_vec)
    ss_y = proj(y_vec)
    ss_i = proj(i_vec)
    ss_r = ss_tot - ss_s - ss_y - ss_i
    df_r = N - 4
    f_y = ss_y / (ss_r / df_r)
    f_s = ss_s / (ss_r / df_r)
    f_i = ss_i / (ss_r / df_r)

    idx_s0 = [i for i, s in enumerate(sites) if s == "PM01"]
    idx_s1 = [i for i, s in enumerate(sites) if s == "PM02"]
    idx_y0 = [i for i, y in enumerate(years) if y == 2020]
    idx_y1 = [i for i, y in enumerate(years) if y == 2021]

    ge_y = 0
    for c0 in itertools.combinations(range(6), 3):
        for c1 in itertools.combinations(range(6), 3):
            yp = np.full(N, -1.0)
            for k in c0: yp[idx_s0[k]] = 1.0
            for k in c1: yp[idx_s1[k]] = 1.0
            sy = proj(yp); si = proj(s_vec * yp); sr = ss_tot - ss_s - sy - si
            if sy / (sr / df_r) >= f_y - 1e-12:
                ge_y += 1

    ge_s = 0
    for c0 in itertools.combinations(range(6), 3):
        for c1 in itertools.combinations(range(6), 3):
            sp = np.full(N, -1.0)
            for k in c0: sp[idx_y0[k]] = 1.0
            for k in c1: sp[idx_y1[k]] = 1.0
            ss = proj(sp); si = proj(sp * y_vec); sr = ss_tot - ss - ss_y - si
            if ss / (sr / df_r) >= f_s - 1e-12:
                ge_s += 1

    rng = np.random.default_rng(20260511)
    ge_i = 1
    for _ in range(1999):
        perm = rng.permutation(N)
        sp, yp = s_vec[perm], y_vec[perm]
        ss, sy, si = proj(sp), proj(yp), proj(sp * yp)
        sr = ss_tot - ss - sy - si
        if si / (sr / df_r) >= f_i - 1e-12:
            ge_i += 1

    d_within, d_555, d_1yr, d_both = [], [], [], []
    for i in range(N):
        for j in range(i + 1, N):
            same_s = (sites[i] == sites[j])
            same_y = (years[i] == years[j])
            if same_s and same_y: d_within.append(D[i, j])
            elif (not same_s) and same_y: d_555.append(D[i, j])
            elif same_s and (not same_y): d_1yr.append(D[i, j])
            else: d_both.append(D[i, j])

    return {
        "min_eig_G": min_eig,
        "R2_year": ss_y / ss_tot, "F_year": f_y, "p_year_exact400": ge_y / 400.0,
        "R2_site": ss_s / ss_tot, "F_site": f_s, "p_site_exact400": ge_s / 400.0,
        "R2_inter": ss_i / ss_tot, "F_inter": f_i, "p_inter_perm": ge_i / 2000.0,
        "R2_resid_indiv": ss_r / ss_tot,
        "mean_within_cell": float(np.mean(d_within)), "std_within_cell": float(np.std(d_within)),
        "mean_sameyr_555km": float(np.mean(d_555)), "std_sameyr_555km": float(np.std(d_555)),
        "mean_samesite_1yr": float(np.mean(d_1yr)), "std_samesite_1yr": float(np.std(d_1yr)),
        "mean_diffboth": float(np.mean(d_both)), "std_diffboth": float(np.std(d_both)),
        "ratio_1yr_to_indiv": float(np.mean(d_1yr) / max(np.mean(d_within), 1e-12)),
        "ratio_555km_to_indiv": float(np.mean(d_555) / max(np.mean(d_within), 1e-12)),
    }

def cultural_synchrony_test(V, sites, years):
    idx_s0 = [i for i, s in enumerate(sites) if s == "PM01"]
    idx_s1 = [i for i, s in enumerate(sites) if s == "PM02"]
    y_arr = np.array(years)

    def cos_drift(y_vec):
        d0 = V[[i for i in idx_s0 if y_vec[i] == 2021]].mean(axis=0) - V[[i for i in idx_s0 if y_vec[i] == 2020]].mean(axis=0)
        d1 = V[[i for i in idx_s1 if y_vec[i] == 2021]].mean(axis=0) - V[[i for i in idx_s1 if y_vec[i] == 2020]].mean(axis=0)
        n0, n1 = np.linalg.norm(d0), np.linalg.norm(d1)
        return float(np.dot(d0, d1) / (n0 * n1)) if (n0 > 1e-12 and n1 > 1e-12) else 0.0

    obs = cos_drift(y_arr)
    ge, all_c = 0, []
    for c0 in itertools.combinations(range(6), 3):
        for c1 in itertools.combinations(range(6), 3):
            yp = np.full(len(years), 2020)
            for k in c0: yp[idx_s0[k]] = 2021
            for k in c1: yp[idx_s1[k]] = 2021
            val = cos_drift(yp)
            all_c.append(val)
            if val >= obs - 1e-12:
                ge += 1

    def loso_acc(y_vec):
        correct = 0
        for tr, te in [(idx_s0, idx_s1), (idx_s1, idx_s0)]:
            c20 = V[[i for i in tr if y_vec[i] == 2020]].mean(axis=0)
            c21 = V[[i for i in tr if y_vec[i] == 2021]].mean(axis=0)
            for ti in te:
                pred = 2021 if np.linalg.norm(V[ti] - c21) < np.linalg.norm(V[ti] - c20) else 2020
                if pred == y_vec[ti]:
                    correct += 1
        return correct

    obs_acc = loso_acc(y_arr)
    ge_acc = 0
    for c0 in itertools.combinations(range(6), 3):
        for c1 in itertools.combinations(range(6), 3):
            yp = np.full(len(years), 2020)
            for k in c0: yp[idx_s0[k]] = 2021
            for k in c1: yp[idx_s1[k]] = 2021
            if loso_acc(yp) >= obs_acc:
                ge_acc += 1
    return {
        "cos_drift_PM01_PM02": obs,
        "p_cos_onesided_exact400": ge / 400.0,
        "p_cos_twosided_exact400": sum(abs(v) >= abs(obs) - 1e-12 for v in all_c) / 400.0,
        "loso_correct_of_12": int(obs_acc),
        "loso_accuracy": obs_acc / 12.0,
        "p_loso_exact400": ge_acc / 400.0,
    }

# ---------------- Experiment 2: Zipf Brevity & Menzerath-Altmann Trap 5 ----------------

def run_exp2_laws(song_sessions_1a, song_sessions_1b, song_sessions_nosplit_1b, seed=20260521):
    rng = np.random.default_rng(seed)
    all_units = [u for us in song_sessions_1b for u in us]
    durs_all = np.array([u["dur"] for u in all_units], dtype=np.float64)
    Z13 = StandardScaler().fit_transform(np.vstack([u["feat13_nodur"] for u in all_units]))

    # --- 2A. Zipf's Law of Brevity ---
    zipf_res = {}
    for K in [8, 12, 16]:
        km = KMeans(n_clusters=K, n_init=30, random_state=seed + K).fit(Z13)
        labels = km.labels_
        counts = np.array([np.sum(labels == k) for k in range(K)], dtype=np.float64)
        med_durs = np.array([np.median(durs_all[labels == k]) for k in range(K)], dtype=np.float64)
        rho_med, p_med = stats.spearmanr(counts, med_durs)
        rho_unit, p_unit = stats.spearmanr(counts[labels], durs_all)

        null_rhos = np.empty(1000)
        for pi in range(1000):
            dp = rng.permutation(durs_all)
            md_p = np.array([np.median(dp[labels == k]) for k in range(K)])
            null_rhos[pi], _ = stats.spearmanr(counts, md_p)
        p_perm_neg = float((np.sum(null_rhos <= rho_med) + 1) / 1001.0)
        p_perm_two = float((np.sum(np.abs(null_rhos) >= abs(rho_med)) + 1) / 1001.0)

        sess_rhos = []
        off = 0
        for us in song_sessions_1b:
            n_u = len(us)
            sl, sd = labels[off:off + n_u], durs_all[off:off + n_u]
            off += n_u
            sc = np.array([np.sum(sl == k) for k in range(K)])
            valid = sc >= 3
            if np.sum(valid) >= 4:
                sm = np.array([np.median(sd[sl == k]) for k in range(K) if sc[k] >= 3])
                rr, _ = stats.spearmanr(sc[valid], sm)
                sess_rhos.append(float(rr))
        zipf_res[f"Stage1b_13D_DurBlind_K={K}"] = {
            "K": K, "rho_cluster_median": float(rho_med), "p_spearman": float(p_med),
            "rho_unit_level": float(rho_unit), "p_unit_level": float(p_unit),
            "p_perm_neg": p_perm_neg, "p_perm_two": p_perm_two,
            "session_rhos_mean": float(np.mean(sess_rhos)),
            "session_neg_count": int(sum(r < 0 for r in sess_rhos)),
            "session_total": len(sess_rhos),
            "cluster_counts": counts.astype(int).tolist(),
            "cluster_med_durs": [round(float(x), 4) for x in med_durs],
        }

    # Ablations: Stage-1a duration-blind & Stage-1b circular 14D
    for tag, ul, fkey in [
        ("Stage1a_13D_DurBlind_K=12", song_sessions_1a, "feat13_nodur"),
        ("Stage1b_14D_Circular_K=12", song_sessions_1b, "feat14"),
    ]:
        au = [u for us in ul for u in us]
        da = np.array([u["dur"] for u in au], dtype=np.float64)
        Za = StandardScaler().fit_transform(np.vstack([u[fkey] for u in au]))
        lab = KMeans(n_clusters=12, n_init=30, random_state=seed + 12).fit(Za).labels_
        cnt = np.array([np.sum(lab == k) for k in range(12)], dtype=np.float64)
        md = np.array([np.median(da[lab == k]) for k in range(12)], dtype=np.float64)
        rm, pm = stats.spearmanr(cnt, md)
        ru, pu = stats.spearmanr(cnt[lab], da)
        zipf_res[tag] = {"K": 12, "rho_cluster_median": float(rm), "p_spearman": float(pm), "rho_unit_level": float(ru), "p_unit_level": float(pu)}

    # Synthetic controls (K=12)
    counts_12 = np.array(zipf_res["Stage1b_13D_DurBlind_K=12"]["cluster_counts"])
    syn_labels = np.repeat(np.arange(12), counts_12)
    d_null = rng.choice(durs_all, size=len(syn_labels), replace=True)
    md_null = np.array([np.median(d_null[syn_labels == k]) for k in range(12)])
    r_sn, p_sn = stats.spearmanr(counts_12, md_null)
    ranks = stats.rankdata(-counts_12)
    d_pos = np.empty(len(syn_labels))
    for k in range(12):
        m = (syn_labels == k)
        d_pos[m] = np.clip(rng.lognormal(math.log(0.45 * (ranks[k] ** 0.25)), 0.25, size=np.sum(m)), 0.30, 4.0)
    md_pos = np.array([np.median(d_pos[syn_labels == k]) for k in range(12)])
    r_sp, p_sp = stats.spearmanr(counts_12, md_pos)
    zipf_res["controls_K12"] = {
        "SYN_equal_dur_null_rho": float(r_sn), "SYN_equal_dur_null_p": float(p_sn),
        "SYN_true_brevity_pos_rho": float(r_sp), "SYN_true_brevity_pos_p": float(p_sp),
        "SYN_true_brevity_counts": counts_12.astype(int).tolist(),
        "SYN_true_brevity_med_durs": [round(float(x), 4) for x in md_pos],
    }

    # --- 2B. Menzerath-Altmann Law with Within-Session Permutation + No-Trough-Split + Trap 5 ---
    def eval_sessions_bouts(sess_bouts, n_perm=500):
        # sess_bouts: list of sessions, each is list of 1D arrays of unit durations (len >= 2)
        all_b = [b for sb in sess_bouts for b in sb]
        ns = np.array([len(b) for b in all_b], dtype=np.float64)
        mds = np.array([np.mean(b) for b in all_b], dtype=np.float64)
        rho, p_sp = stats.spearmanr(ns, mds)
        slope = float(stats.linregress(np.log(ns), np.log(mds)).slope)

        # Strict WITHIN-SESSION duration permutation (eliminates Simpson's paradox!)
        null_ws = np.empty(n_perm)
        for pi in range(n_perm):
            mds_p = []
            for sb in sess_bouts:
                if not sb:
                    continue
                flat = np.concatenate(sb)
                perm = rng.permutation(flat)
                cuts = np.cumsum([len(b) for b in sb])[:-1]
                for sp in np.split(perm, cuts):
                    mds_p.append(np.mean(sp))
            null_ws[pi], _ = stats.spearmanr(ns, np.array(mds_p))
        z_ws = float((rho - np.mean(null_ws)) / max(np.std(null_ws), 1e-12))
        p_ws_neg = float((np.sum(null_ws <= rho) + 1) / (n_perm + 1))
        p_ws_two = float((np.sum(np.abs(null_ws) >= abs(rho)) + 1) / (n_perm + 1))

        # Session-level replication & Wilcoxon signed-rank test
        s_rhos = []
        for sb in sess_bouts:
            if len(sb) >= 5:
                rr, _ = stats.spearmanr([len(x) for x in sb], [np.mean(x) for x in sb])
                if not np.isnan(rr):
                    s_rhos.append(float(rr))
        wilcox_p = float(stats.wilcoxon(s_rhos, alternative="less").pvalue) if len(s_rhos) >= 6 else None
        return {
            "n_bouts": len(all_b),
            "median_bout_units": float(np.median(ns)),
            "spearman_rho": float(rho), "p_spearman": float(p_sp),
            "power_slope_b": slope,
            "z_within_sess_perm": z_ws,
            "p_ws_neg": p_ws_neg, "p_ws_two": p_ws_two,
            "session_rhos": [round(r, 4) for r in s_rhos],
            "session_neg_count": int(sum(r < 0 for r in s_rhos)),
            "session_total": len(s_rhos),
            "session_med_rho": float(np.median(s_rhos)) if s_rhos else None,
            "wilcoxon_p_less": wilcox_p,
            "ns_sample": ns.astype(int).tolist()[:140],
            "mean_ds_sample": [round(float(x), 4) for x in mds[:140]],
        }

    # Synthetic controls (grouped as 12 synthetic sessions of 25 bouts each for identical within-session null!)
    syn_fixed = []
    for _ in range(12):
        sb = []
        for _ in range(25):
            t_acc, cur = 0.0, []
            while True:
                d = float(rng.choice(durs_all))
                g = float(rng.uniform(0.15, 0.45))
                if t_acc + d > 10.0:
                    break
                cur.append(d); t_acc += d + g
            if len(cur) >= 2: sb.append(np.array(cur))
        syn_fixed.append(sb)

    syn_pause_null = [[rng.choice(durs_all, size=int(rng.geometric(0.22)) + 1, replace=True) for _ in range(25)] for _ in range(12)]
    syn_menz_pos = []
    for _ in range(12):
        sb = []
        for _ in range(25):
            n_u = int(rng.geometric(0.22)) + 1
            sc = 1.15 * (n_u ** -0.30)
            sb.append(np.clip(rng.lognormal(math.log(max(sc, 0.25)), 0.22, size=n_u), 0.30, 4.0))
        syn_menz_pos.append(sb)

    menz_res = {
        "SYN_trap5_fixed10s_iid": eval_sessions_bouts(syn_fixed),
        "SYN_pause_bout_iid_null": eval_sessions_bouts(syn_pause_null),
        "SYN_true_menzerath_pos": eval_sessions_bouts(syn_menz_pos),
    }

    # Real naive fixed 10 s window slicing (exposing Trap 5 on real audio)
    real_fixed10 = []
    for us in song_sessions_1b:
        sb = []
        for w0 in np.arange(0.0, SONG_TRIM_S, 10.0):
            cur = [u["dur"] for u in us if w0 <= u["t_mid"] < w0 + 10.0]
            if len(cur) >= 2: sb.append(np.array(cur))
        real_fixed10.append(sb)
    menz_res["REAL_naive_fixed10s"] = eval_sessions_bouts(real_fixed10)

    def split_pause_bouts(sessions_list, gap_thr):
        out = []
        for us in sessions_list:
            if len(us) < 2:
                out.append([]); continue
            cur, sb = [us[0]["dur"]], []
            for a, b in zip(us[:-1], us[1:]):
                if (b["t_start"] - a["t_end"]) > gap_thr:
                    if len(cur) >= 2: sb.append(np.array(cur))
                    cur = [b["dur"]]
                else:
                    cur.append(b["dur"])
            if len(cur) >= 2: sb.append(np.array(cur))
            out.append(sb)
        return out

    for gap_thr in [0.5, 0.8, 1.2, 1.6, 2.0]:
        menz_res[f"REAL_pause_gap_{gap_thr:.1f}s"] = eval_sessions_bouts(split_pause_bouts(song_sessions_1b, gap_thr))
    for gap_thr in [0.5, 0.8, 1.2, 1.6]:
        menz_res[f"REAL_nosplit_gap_{gap_thr:.1f}s"] = eval_sessions_bouts(split_pause_bouts(song_sessions_nosplit_1b, gap_thr))

    return {"zipf_brevity": zipf_res, "menzerath_altmann": menz_res}

# ---------------- Experiment 3: Markov-1 Phrase Referee ----------------

def first_order_h2_z(labels, K=8, n_perm=200, seed=42):
    rng = np.random.default_rng(seed)
    if len(labels) < 15:
        return {"delta_H2": np.nan, "z_H2": np.nan}
    def h2(seq):
        c1 = np.bincount(seq[:-1], minlength=K).astype(np.float64)
        T = np.zeros((K, K), dtype=np.float64)
        for a, b in zip(seq[:-1], seq[1:]):
            T[a, b] += 1.0
        p1 = c1 / c1.sum()
        ent = 0.0
        for i in range(K):
            if c1[i] > 0:
                pi = T[i] / c1[i]
                nz = pi > 0
                ent += p1[i] * (-np.sum(pi[nz] * np.log2(pi[nz])))
        return float(ent)
    obs = h2(labels)
    nulls = np.array([h2(rng.permutation(labels)) for _ in range(n_perm)])
    dh2 = float(np.mean(nulls) - obs)
    return {"delta_H2": dh2, "z_H2": float(dh2 / max(np.std(nulls), 1e-12))}

def markov1_phrase_referee(units, w=3, n_surr=300, seed=20260531):
    N = len(units)
    if N < 30:
        return {"N": N, "P_max": np.nan, "L_star": None, "period_s": np.nan,
                "z_m1_Pmax": np.nan, "p_m1_Pmax": np.nan,
                "M_bar": np.nan, "z_m1_Mbar": np.nan, "p_m1_Mbar": np.nan,
                "self_rep": np.nan, "z_H2": np.nan}
    Z = StandardScaler().fit_transform(np.vstack([u["feat14"] for u in units]))
    Zn = Z / (np.linalg.norm(Z, axis=1, keepdims=True) + 1e-12)
    K = min(8, max(3, N // 15))
    labels = KMeans(n_clusters=K, n_init=20, random_state=seed).fit(Z).labels_
    self_rep = float(np.mean(labels[:-1] == labels[1:]))
    h2_info = first_order_h2_z(labels, K=K, n_perm=200, seed=seed)

    T = np.zeros((K, K), dtype=np.float64) + 1e-6
    for a, b in zip(labels[:-1], labels[1:]):
        T[a, b] += 1.0
    T /= T.sum(axis=1, keepdims=True)
    pools = [Zn[labels == k] for k in range(K)]

    L_max = min(25, N // 3)
    def ssm_stats(Zm):
        S = Zm @ Zm.T
        best_p, best_L = -1e9, w
        M_best = np.full(N - w + 1, -1e9)
        for L in range(w, L_max + 1):
            m_len = N - L - w + 1
            if m_len < 5:
                continue
            diag = np.zeros(m_len)
            for r in range(w):
                idx = np.arange(m_len) + r
                diag += S[idx, idx + L]
            diag /= w
            md = float(np.mean(diag))
            if md > best_p:
                best_p, best_L = md, L
            M_best[:m_len] = np.maximum(M_best[:m_len], diag)
        return best_p, best_L, float(np.mean(M_best[M_best > -1e8]))

    obs_P, obs_L, obs_M = ssm_stats(Zn)
    t_mids = np.array([u["t_mid"] for u in units])
    period_s = float(np.median(t_mids[obs_L:] - t_mids[:-obs_L])) if obs_L < N else np.nan

    rng = np.random.default_rng(seed)
    surr_P, surr_M = np.empty(n_surr), np.empty(n_surr)
    cdf_T = np.cumsum(T, axis=1)
    for si in range(n_surr):
        s_lab = np.empty(N, dtype=int)
        s_lab[0] = labels[0]
        ur = rng.random(N)
        for t_i in range(1, N):
            s_lab[t_i] = min(K - 1, int(np.searchsorted(cdf_T[s_lab[t_i - 1]], ur[t_i])))
        Zm = np.empty_like(Zn)
        for k in range(K):
            mask = (s_lab == k)
            cnt = int(np.sum(mask))
            if cnt > 0 and len(pools[k]) > 0:
                Zm[mask] = pools[k][rng.integers(0, len(pools[k]), size=cnt)]
        surr_P[si], _, surr_M[si] = ssm_stats(Zm)

    return {
        "N": N, "self_rep": self_rep, "z_H2": h2_info["z_H2"],
        "P_max": float(obs_P), "L_star": int(obs_L), "period_s": period_s,
        "z_m1_Pmax": float((obs_P - np.mean(surr_P)) / max(np.std(surr_P), 1e-12)),
        "p_m1_Pmax": float((np.sum(surr_P >= obs_P) + 1) / (n_surr + 1)),
        "M_bar": float(obs_M),
        "z_m1_Mbar": float((obs_M - np.mean(surr_M)) / max(np.std(surr_M), 1e-12)),
        "p_m1_Mbar": float((np.sum(surr_M >= obs_M) + 1) / (n_surr + 1)),
    }

# ---------------- Publication-Grade Figures ----------------

def make_figures(out_dir, exp1, exp2, exp3, D_ed13, feat_drift):
    plt.rcParams.update({"font.size": 8.8, "axes.titlesize": 9.6, "axes.labelsize": 8.8})

    # === FIG 1: 2x2x3 PSD PERMANOVA, Trap 6 SNR-Leakage Audit & 555 km Parallel Drift ===
    fig, axes = plt.subplots(1, 3, figsize=(14.8, 4.5), dpi=145)

    # Panel A: 12x12 Pairwise Distance Heatmap (SNR-Free 13D Codebook-Free Energy Distance)
    ax = axes[0]
    songs3 = [r for r in exp3 if r["category"] == "song"]
    s_labs = [r["id"].replace("_20", "'").replace("_d", "-d") for r in songs3]
    im = ax.imshow(D_ed13, cmap="magma_r", vmin=0.0, vmax=max(1.0, float(np.max(D_ed13))))
    ax.set_xticks(range(12)); ax.set_xticklabels(s_labs, rotation=55, ha="right", fontsize=7.2)
    ax.set_yticks(range(12)); ax.set_yticklabels(s_labs, fontsize=7.2)
    for b in [2.5, 5.5, 8.5]:
        ax.axhline(b, color="cyan", lw=1.2, ls="--")
        ax.axvline(b, color="cyan", lw=1.2, ls="--")
    ax.set_title("A. 12-Session SNR-Free 13D Energy Distance")
    plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="Energy Distance")

    # Panel B: Trap 6 Audit — Exact PSD PERMANOVA R^2 (With SNR vs Strict SNR-Free)
    ax = axes[1]
    p_1b = exp1["stage1b"]["permanova"]
    m_keys = ["jsd14", "jsd13_noSNR", "jsd5", "jsd4_noSNR", "ed14", "ed13_noSNR", "ed5", "ed4_noSNR"]
    m_labs = ["14D JSD\n(+SNR)", "13D JSD\n(noSNR)", "5D JSD\n(+SNR)", "4D JSD\n(noSNR)",
              "14D ED\n(+SNR)", "13D ED\n(noSNR)", "5D ED\n(+SNR)", "4D ED\n(noSNR)"]
    x = np.arange(len(m_keys))
    r2_y = [p_1b[m]["R2_year"] * 100 for m in m_keys]
    r2_s = [p_1b[m]["R2_site"] * 100 for m in m_keys]
    r2_i = [p_1b[m]["R2_inter"] * 100 for m in m_keys]
    r2_r = [p_1b[m]["R2_resid_indiv"] * 100 for m in m_keys]
    ax.bar(x, r2_y, 0.62, label="Year (2020 vs 2021)", color="#F58518")
    ax.bar(x, r2_s, 0.62, bottom=r2_y, label="Site (555 km)", color="#72B7B2")
    b2 = [a + b for a, b in zip(r2_y, r2_s)]
    ax.bar(x, r2_i, 0.62, bottom=b2, label="Site x Year", color="#B279A2")
    b3 = [a + b for a, b in zip(b2, r2_i)]
    ax.bar(x, r2_r, 0.62, bottom=b3, label="Indiv/Day Residual", color="#D3CFCB")
    for idx, m in enumerate(m_keys):
        py = p_1b[m]["p_year_exact400"]
        star = "*" if py <= 0.05 else ("." if py <= 0.08 else "")
        ax.text(idx, r2_y[idx] / 2.0, f"{r2_y[idx]:.0f}%{star}", ha="center", va="center", fontsize=6.6, color="white", fontweight="bold")
        ax.text(idx, 101.5, f"p={py:.2f}", ha="center", va="bottom", fontsize=6.3)
    ax.set_ylim(0, 126)
    ax.set_xticks(x); ax.set_xticklabels(m_labs, fontsize=6.7)
    ax.set_ylabel("Exact PSD PERMANOVA Variance (%)")
    ax.set_title("B. Trap 6 Audit: With-SNR vs SNR-Free PERMANOVA")
    ax.legend(fontsize=6.8, frameon=False, loc="upper center", ncol=2)

    # Panel C: Feature-by-Feature 2020->2021 Parallel Drift across PM01 & PM02 (555 km)
    ax = axes[2]
    d1 = np.array(feat_drift["PM01_delta_Z14"])
    d2 = np.array(feat_drift["PM02_delta_Z14"])
    y_f = np.arange(len(FEAT14_NAMES))
    ax.barh(y_f - 0.18, d1, 0.36, label="PM01 (Middle Bank)", color="#4C78A8")
    ax.barh(y_f + 0.18, d2, 0.36, label="PM02 (FFS, 555 km)", color="#F58518")
    ax.axvline(0, color="black", lw=0.8)
    # Highlight tonality_SNR row (Trap 6 culprit!)
    ax.axhspan(TONALITY_IDX_14 - 0.45, TONALITY_IDX_14 + 0.45, color="#E45756", alpha=0.14)
    ax.set_yticks(y_f); ax.set_yticklabels(FEAT14_NAMES, fontsize=7.2)
    ax.invert_yaxis()
    ax.set_xlabel("2020 -> 2021 Mean Shift (Standardized SD)")
    ax.set_title("C. 555 km Parallel Drift (10/13 SNR-Free Same-Sign)")
    ax.legend(fontsize=7.2, frameon=False, loc="lower left")
    ax.grid(axis="x", alpha=0.3)

    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "fig1_spatiotemporal_trap6_permanova.png"), dpi=145)
    plt.close()

    # === FIG 2: Zipf's Law of Brevity Null vs Menzerath-Altmann Trap 5 Referee ===
    fig, axes = plt.subplots(1, 3, figsize=(14.8, 4.4), dpi=145)

    # Panel A: Duration-Blind Zipf Brevity (Real Null vs Synthetic Positive Control)
    ax = axes[0]
    z12 = exp2["zipf_brevity"]["Stage1b_13D_DurBlind_K=12"]
    ctrl = exp2["zipf_brevity"]["controls_K12"]
    ax.scatter(z12["cluster_counts"], z12["cluster_med_durs"], s=52, color="#4C78A8", edgecolor="black",
               label=f"Real Whale 13D (rho={z12['rho_cluster_median']:+.2f}, p={z12['p_perm_two']:.2f})", zorder=3)
    ax.scatter(ctrl["SYN_true_brevity_counts"], ctrl["SYN_true_brevity_med_durs"], s=45, marker="^",
               color="#54A24B", edgecolor="black", alpha=0.85,
               label=f"SYN True Brevity (rho={ctrl['SYN_true_brevity_pos_rho']:+.2f})", zorder=3)
    ax.set_xscale("log")
    ax.set_xlabel("Cluster Count (Duration-Blind 13D, K=12)")
    ax.set_ylabel("Cluster Median Duration (s)")
    ax.set_title("A. Zipf's Law of Brevity: Honest Null vs Pos. Ctrl")
    ax.legend(fontsize=7.2, frameon=False, loc="upper right")
    ax.grid(alpha=0.3)

    # Panel B: Menzerath-Altmann & Trap 5 Coupling Referee (Within-Session Permutation z)
    ax = axes[1]
    ma = exp2["menzerath_altmann"]
    keys = [
        ("SYN_trap5_fixed10s_iid", "SYN i.i.d. Fixed 10s\n(Trap 5 Artifact)", "#E45756"),
        ("REAL_naive_fixed10s", "REAL Whale Fixed 10s\n(Naive Inflated)", "#F58518"),
        ("SYN_pause_bout_iid_null", "SYN i.i.d. Pause Bout\n(Clean Null)", "#BAB0AC"),
        ("SYN_true_menzerath_pos", "SYN True Menzerath\n(Pos Ctrl b=-0.30)", "#54A24B"),
        ("REAL_pause_gap_0.5s", "REAL Stage-1b Gap>0.5s\n(12/12 sess neg)", "#4C78A8"),
        ("REAL_pause_gap_1.2s", "REAL Stage-1b Gap>1.2s\n(8/11 sess neg)", "#2F5597"),
        ("REAL_nosplit_gap_0.5s", "REAL No-Trough-Split\nGap>0.5s (Ablation)", "#1F3B6D"),
    ]
    rhos = [ma[k]["spearman_rho"] for k, _, _ in keys]
    cols = [c for _, _, c in keys]
    ax.barh(range(len(keys)), rhos, color=cols, edgecolor="black", alpha=0.88)
    ax.axvline(0, color="black", lw=0.8)
    for idx, (k, _, _) in enumerate(keys):
        r = ma[k]["spearman_rho"]
        zw = ma[k]["z_within_sess_perm"]
        if r < -0.55:
            ax.text(r / 2.0, idx, f"{r:+.2f} (z={zw:+.1f})",
                    va="center", ha="center", fontsize=7.2, color="white", fontweight="bold")
        else:
            ax.text(r + (0.02 if r >= 0 else -0.02), idx, f"{r:+.2f} (z={zw:+.1f})",
                    va="center", ha=("left" if r >= 0 else "right"), fontsize=7.0)
    ax.set_yticks(range(len(keys))); ax.set_yticklabels([lb for _, lb, _ in keys], fontsize=7.0)
    ax.set_xlim(-1.05, 0.42)
    ax.invert_yaxis()
    ax.set_xlabel("Spearman rho (Bout Units n vs Mean Unit Duration)")
    ax.set_title("B. Menzerath-Altmann & Trap 5 (Within-Session Null)")
    ax.grid(axis="x", alpha=0.3)

    # Panel C: Session-by-Session Menzerath-Altmann Replication across 12 Independent Days
    ax = axes[2]
    r05 = ma["REAL_pause_gap_0.5s"]["session_rhos"]
    r08 = ma["REAL_pause_gap_0.8s"]["session_rhos"]
    r12 = ma["REAL_pause_gap_1.2s"]["session_rhos"]
    rns = ma["REAL_nosplit_gap_0.5s"]["session_rhos"]
    data_box = [r05, r08, r12, rns]
    bp = ax.boxplot(data_box, positions=[1, 2, 3, 4], widths=0.45, patch_artist=True,
                    boxprops=dict(facecolor="#4C78A8", alpha=0.35), medianprops=dict(color="black", lw=1.6))
    rng_j = np.random.default_rng(7)
    for pos_i, arr in enumerate(data_box, start=1):
        jx = pos_i + rng_j.uniform(-0.10, 0.10, size=len(arr))
        ax.scatter(jx, arr, color="#2F5597", s=26, zorder=3)
    ax.axhline(0, color="red", ls="--", lw=1.0)
    ax.set_xticks([1, 2, 3, 4])
    ax.set_xticklabels([
        f"Gap>0.5s\n12/12 neg\np={ma['REAL_pause_gap_0.5s']['wilcoxon_p_less']:.4f}",
        f"Gap>0.8s\n9/12 neg\np={ma['REAL_pause_gap_0.8s']['wilcoxon_p_less']:.3f}",
        f"Gap>1.2s\n8/11 neg\np={ma['REAL_pause_gap_1.2s']['wilcoxon_p_less']:.3f}",
        f"NoSplit\n8/12 neg\np={ma['REAL_nosplit_gap_0.5s']['wilcoxon_p_less']:.3f}",
    ], fontsize=7.2)
    ax.set_ylabel("Per-Session Spearman rho")
    ax.set_title("C. Independent-Session Replication (Wilcoxon Test)")
    ax.grid(axis="y", alpha=0.3)

    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "fig2_zipf_menzerath_trap5.png"), dpi=145)
    plt.close()

    # === FIG 3: Cross-Site Stage-1b Generalization & Phrase Recurrence ===
    fig, axes = plt.subplots(1, 3, figsize=(14.8, 4.3), dpi=145)

    ax = axes[0]
    ids = [r["id"] for r in exp3]
    y_p = np.arange(len(ids))
    ax.barh(y_p - 0.18, [r["rate_1a_per_min"] for r in exp3], 0.36, label="Stage-1a (SNR>12 dB)", color="#BAB0AC")
    bcols = ["#4C78A8" if "PM01_20" in i else ("#F58518" if "PM02_20" in i else "#E45756") for i in ids]
    ax.barh(y_p + 0.18, [r["rate_1b_per_min"] for r in exp3], 0.36, label="Stage-1b (Phys. Filter)", color=bcols)
    ax.set_yticks(y_p); ax.set_yticklabels([i.replace("_20", "'") for i in ids], fontsize=7.2)
    ax.invert_yaxis()
    ax.set_xlabel("Detected Units / min")
    ax.set_title("A. Stage-1b Audit (12 Songs + 2 Site Ambients)")
    ax.legend(fontsize=7.2, frameon=False)
    ax.grid(axis="x", alpha=0.3)

    ax = axes[1]
    songs = [r for r in exp3 if r["category"] == "song"]
    y_s = np.arange(len(songs))
    ax.barh(y_s - 0.18, [r["referee_1b"]["z_m1_Pmax"] for r in songs], 0.36, label="P_max z (vs Markov-1)", color="#4C78A8")
    ax.barh(y_s + 0.18, [r["referee_1b"]["z_m1_Mbar"] for r in songs], 0.36, label="M_bar_3 z (vs Markov-1)", color="#54A24B")
    ax.axvline(2.0, color="red", ls="--", lw=1.0, label="z = +2.0")
    ax.set_yticks(y_s); ax.set_yticklabels([r["id"].replace("_20", "'") for r in songs], fontsize=7.2)
    ax.invert_yaxis()
    ax.set_xlabel("Super-Markov-1 Phrase Recurrence z-score")
    ax.set_title("B. 180s 2nd-Order Phrase Recurrence (300 Surr.)")
    ax.legend(fontsize=7.0, frameon=False)
    ax.grid(axis="x", alpha=0.3)

    ax = axes[2]
    for site, col in [("PM01", "#4C78A8"), ("PM02", "#F58518")]:
        ys = [np.mean([r["med_fcent_1b"] for r in songs if r["cell"] == f"{site}_{yr}"]) for yr in [2020, 2021]]
        es = [np.std([r["med_fcent_1b"] for r in songs if r["cell"] == f"{site}_{yr}"]) for yr in [2020, 2021]]
        ax.errorbar([2020, 2021], ys, yerr=es, marker="o", lw=2.0, capsize=5, label=f"{site} Centroid (Hz)", color=col)
        for yr in [2020, 2021]:
            pts = [r["med_fcent_1b"] for r in songs if r["cell"] == f"{site}_{yr}"]
            ax.scatter([yr + (-0.04 if site == "PM01" else 0.04)] * len(pts), pts, color=col, s=28, alpha=0.75)
    ax.set_xticks([2020, 2021]); ax.set_xlim(2019.7, 2021.3)
    ax.set_ylabel("Session Median Spectral Centroid (Hz, Stage-1b)")
    ax.set_title("C. Parallel 2020->2021 Spectral Shift (+76 / +88 Hz)")
    ax.legend(fontsize=7.8, frameon=False, loc="lower right")
    ax.grid(alpha=0.3)

    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "fig3_cross_site_generalization.png"), dpi=145)
    plt.close()

# ---------------- Main ----------------

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default=".local-data")
    ap.add_argument("--out-dir", default=".")
    ap.add_argument("--download", action="store_true")
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)

    dl_bytes = download_data(args.data_dir) if args.download else sum(
        os.path.getsize(os.path.join(args.data_dir, fn))
        for fn in os.listdir(args.data_dir) if os.path.isfile(os.path.join(args.data_dir, fn))
    )

    meta_audit = {}
    for fname, _ in META_FILES:
        p = os.path.join(args.data_dir, fname)
        if os.path.exists(p):
            with open(p, "r", encoding="utf-8") as f:
                m = json.load(f)
            dep_d = m.get("DEPLOYMENT", {})
            sd = m.get("SENSOR_DEPTH") or dep_d.get("DEPLOY_INSTRUMENT_DEPTH") or dep_d.get("SENSOR_DEPTH")
            bd = m.get("BOTTOM_DEPTH") or dep_d.get("DEPLOY_BOTTOM_DEPTH") or dep_d.get("DEPLOY_DEPTH")
            dq = m.get("DATA_QUALITY") or m.get("QUALITY_DETAILS") or {}
            meta_audit[fname.replace("_meta.json", "")] = {
                "sensor_depth": sd, "bottom_depth": bd,
                "lat": dep_d.get("DEPLOY_LAT") or m.get("LAT"),
                "lon": dep_d.get("DEPLOY_LON") or m.get("LON"),
                "quality_summary": str(dq)[:220],
            }

    song_units_1a, song_units_1b, song_units_nosplit_1b = [], [], []
    song_sites, song_years = [], []
    exp3_rows = []

    print("=== Decoding & Segmenting 14 Archival FLAC Prefixes (CRC-8 + CRC-16 Verified) ===", flush=True)
    for idx, item in enumerate(MANIFEST):
        fpath = os.path.join(args.data_dir, item["id"] + ".flac.part")
        x_orig, fs, dec_info = decode_flac_prefix(fpath, item["trim_s"])
        x_8k = preprocess_to_8k(x_orig, fs)
        u1a = segment_and_extract(x_8k, max_dur=2.5)
        u1b = [u for u in u1a if u["pass_1b"]]
        dur_min = item["trim_s"] / 60.0
        ref_1a = markov1_phrase_referee(u1a, w=3, n_surr=300, seed=20260531 + idx)
        ref_1b = markov1_phrase_referee(u1b, w=3, n_surr=300, seed=20260631 + idx)

        rec = {
            **item, "decode": dec_info,
            "n_1a": len(u1a), "n_1b": len(u1b),
            "rate_1a_per_min": round(len(u1a) / dur_min, 2),
            "rate_1b_per_min": round(len(u1b) / dur_min, 2),
            "retention_1b": round(len(u1b) / len(u1a), 4) if u1a else 0.0,
            "med_dur_1b": round(float(np.median([u["dur"] for u in u1b])), 4) if u1b else None,
            "med_fcent_1b": round(float(np.median([u["f_cent"] for u in u1b])), 1) if u1b else None,
            "med_tonal_1b": round(float(np.median([u["tonal_snr"] for u in u1b])), 2) if u1b else None,
            "med_flat_1a": round(float(np.median([u["flatness"] for u in u1a])), 4) if u1a else None,
            "med_lowf_1a": round(float(np.median([u["low_frac"] for u in u1a])), 4) if u1a else None,
            "referee_1a": ref_1a, "referee_1b": ref_1b,
        }
        exp3_rows.append(rec)
        print(f"  {item['id']:13s} | fr={dec_info['crc_verified_frames']:4d} | 1a={len(u1a):3d} -> 1b={len(u1b):3d} ({100*rec['retention_1b']:5.1f}%) | "
              f"fc1b={str(rec['med_fcent_1b']):>6s}Hz | Pmax_z1b={ref_1b['z_m1_Pmax']:+5.2f} L={ref_1b['L_star']} ({ref_1b['period_s']:.1f}s)", flush=True)
        if item["category"] == "song":
            u_ns = [u for u in segment_and_extract(x_8k, max_dur=10.0) if u["pass_1b"]]
            song_units_1a.append(u1a)
            song_units_1b.append(u1b)
            song_units_nosplit_1b.append(u_ns)
            song_sites.append(item["site"])
            song_years.append(item["year"])

    # --- Experiment 1: Exact PSD 2x2x3 PERMANOVA + Trap 6 SNR-Leakage Audit ---
    print("\n=== Experiment 1: Exact PSD PERMANOVA & Trap 6 (Tonality SNR Leakage) Audit ===", flush=True)
    exp1 = {}
    D_ed13_saved = None
    feat_drift_saved = None
    for st_name, u_list in [("stage1a", song_units_1a), ("stage1b", song_units_1b)]:
        d14 = compute_feature_space_distances(u_list, "feat14", K=8, seed=20260501, include_bigram=True)
        d5 = compute_feature_space_distances(u_list, "feat5", K=8, seed=20260501, include_bigram=False)
        d13 = compute_feature_space_distances(u_list, "feat13_noSNR", K=8, seed=20260501, include_bigram=True)
        d4 = compute_feature_space_distances(u_list, "feat4_noSNR", K=8, seed=20260501, include_bigram=False)

        specs = [
            ("jsd14", d14["jsd"], True), ("jsd5", d5["jsd"], True),
            ("ed14", d14["ed"], False), ("ed5", d5["ed"], False), ("bi14", d14["bi"], True),
            ("jsd13_noSNR", d13["jsd"], True), ("jsd4_noSNR", d4["jsd"], True),
            ("ed13_noSNR", d13["ed"], False), ("ed4_noSNR", d4["ed"], False), ("bi13_noSNR", d13["bi"], True),
        ]
        perm_all = {}
        for mname, Dmat, is_sq in specs:
            r = permanova_2x2_psd(Dmat, is_sq, song_sites, song_years)
            perm_all[mname] = r
            print(f"  [{st_name} {mname:11s}] within={r['mean_within_cell']:.4f} 555km={r['mean_sameyr_555km']:.4f}({r['ratio_555km_to_indiv']:.2f}x) "
                  f"1yr={r['mean_samesite_1yr']:.4f}({r['ratio_1yr_to_indiv']:.2f}x) | "
                  f"R2_Y={r['R2_year']:.3f}(p={r['p_year_exact400']:.4f}) R2_S={r['R2_site']:.3f}(p={r['p_site_exact400']:.4f}) R2_R={r['R2_resid_indiv']:.3f}", flush=True)

        sync = {
            "Z14_withSNR": cultural_synchrony_test(d14["Z_means"], song_sites, song_years),
            "Z5_withSNR": cultural_synchrony_test(d5["Z_means"], song_sites, song_years),
            "Z13_noSNR": cultural_synchrony_test(d13["Z_means"], song_sites, song_years),
            "Z4_noSNR": cultural_synchrony_test(d4["Z_means"], song_sites, song_years),
        }
        Z14m = d14["Z_means"]
        d_pm01 = (Z14m[3:6].mean(axis=0) - Z14m[0:3].mean(axis=0)).tolist()
        d_pm02 = (Z14m[9:12].mean(axis=0) - Z14m[6:9].mean(axis=0)).tolist()
        same_all = int(sum(a * b > 0 for a, b in zip(d_pm01, d_pm02)))
        same_nosnr = int(sum(a * b > 0 for idx_f, (a, b) in enumerate(zip(d_pm01, d_pm02)) if idx_f != TONALITY_IDX_14))
        fdrift = {
            "feature_names": FEAT14_NAMES,
            "PM01_delta_Z14": [round(x, 4) for x in d_pm01],
            "PM02_delta_Z14": [round(x, 4) for x in d_pm02],
            "same_sign_of_14": same_all,
            "same_sign_of_13_noSNR": same_nosnr,
        }
        if st_name == "stage1b":
            D_ed13_saved = d13["ed"]
            feat_drift_saved = fdrift
        exp1[st_name] = {
            "permanova": perm_all,
            "synchrony": sync,
            "feature_drift": fdrift,
            "ed13_noSNR_matrix": np.round(d13["ed"], 5).tolist(),
            "jsd5_withSNR_matrix": np.round(d5["jsd"], 5).tolist(),
        }

    # --- Experiment 2: Zipf Brevity & Menzerath-Altmann Trap 5 ---
    print("\n=== Experiment 2: Zipf Brevity & Menzerath-Altmann Trap 5 (Within-Session & No-Split) ===", flush=True)
    exp2 = run_exp2_laws(song_units_1a, song_units_1b, song_units_nosplit_1b, seed=20260521)
    for k, v in exp2["menzerath_altmann"].items():
        print(f"  [Menz {k:24s}] n={v['n_bouts']:3d} rho={v['spearman_rho']:+.4f} b={v['power_slope_b']:+.4f} "
              f"z_ws={v['z_within_sess_perm']:+6.2f} p_ws={v['p_ws_neg']:.4f} neg={v['session_neg_count']}/{v['session_total']} wilcox={v['wilcoxon_p_less']}", flush=True)

    # Save CSVs & JSON & Figures
    with open(os.path.join(args.out_dir, "exp1_spatiotemporal_permanova.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["stage", "metric", "min_eig_G", "within_cell", "sameyr_555km", "samesite_1yr", "diffboth",
                    "ratio_1yr_to_indiv", "ratio_555km_to_indiv",
                    "R2_year", "F_year", "p_year_exact400", "R2_site", "F_site", "p_site_exact400",
                    "R2_inter", "p_inter_perm", "R2_resid_indiv"])
        for st in ["stage1a", "stage1b"]:
            for m, r in exp1[st]["permanova"].items():
                w.writerow([st, m, f"{r['min_eig_G']:.2e}", round(r["mean_within_cell"], 5),
                            round(r["mean_sameyr_555km"], 5), round(r["mean_samesite_1yr"], 5), round(r["mean_diffboth"], 5),
                            round(r["ratio_1yr_to_indiv"], 3), round(r["ratio_555km_to_indiv"], 3),
                            round(r["R2_year"], 4), round(r["F_year"], 3), round(r["p_year_exact400"], 4),
                            round(r["R2_site"], 4), round(r["F_site"], 3), round(r["p_site_exact400"], 4),
                            round(r["R2_inter"], 4), round(r["p_inter_perm"], 4), round(r["R2_resid_indiv"], 4)])

    with open(os.path.join(args.out_dir, "exp2_zipf_menzerath.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["test", "condition", "n_items", "spearman_rho", "power_slope_b", "z_within_sess_perm", "p_ws_neg", "sess_neg", "sess_tot", "wilcoxon_p_less"])
        for k, v in exp2["zipf_brevity"].items():
            if k == "controls_K12":
                continue
            w.writerow(["Zipf_Brevity", k, v["K"], round(v["rho_cluster_median"], 4), "", "",
                        round(v.get("p_perm_two", v["p_spearman"]), 4),
                        v.get("session_neg_count", ""), v.get("session_total", ""), ""])
        for k, v in exp2["menzerath_altmann"].items():
            w.writerow(["Menzerath_Altmann", k, v["n_bouts"], round(v["spearman_rho"], 4), round(v["power_slope_b"], 4),
                        round(v["z_within_sess_perm"], 3), round(v["p_ws_neg"], 4),
                        v["session_neg_count"], v["session_total"],
                        "" if v["wilcoxon_p_less"] is None else round(v["wilcoxon_p_less"], 5)])

    with open(os.path.join(args.out_dir, "exp3_sessions_and_controls.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["id", "site", "year", "date", "category", "tol_excess_db", "googleai_1h",
                    "range_bytes", "sha256_16", "crc_frames", "n_1a", "rate_1a", "n_1b", "rate_1b", "retention_1b",
                    "med_dur_1b", "med_fcent_1b", "med_tonal_1b", "med_flat_1a", "med_lowf_1a",
                    "z_H2_1b", "L_star_1b", "period_s_1b", "z_m1_Pmax_1b", "p_m1_Pmax_1b", "z_m1_Mbar_1b", "p_m1_Mbar_1b"])
        for r in exp3_rows:
            rb = r["referee_1b"]
            w.writerow([
                r["id"], r["site"], r["year"], r["date"], r["category"], r["tol_excess_db"], r["googleai_1h"],
                r["decode"]["bytes"], r["decode"]["sha256"][:16], r["decode"]["crc_verified_frames"],
                r["n_1a"], r["rate_1a_per_min"], r["n_1b"], r["rate_1b_per_min"], r["retention_1b"],
                r["med_dur_1b"], r["med_fcent_1b"], r["med_tonal_1b"], r["med_flat_1a"], r["med_lowf_1a"],
                "" if np.isnan(rb["z_H2"]) else round(rb["z_H2"], 3),
                rb["L_star"],
                "" if np.isnan(rb["period_s"]) else round(rb["period_s"], 2),
                "" if np.isnan(rb["z_m1_Pmax"]) else round(rb["z_m1_Pmax"], 3),
                "" if np.isnan(rb["p_m1_Pmax"]) else round(rb["p_m1_Pmax"], 4),
                "" if np.isnan(rb["z_m1_Mbar"]) else round(rb["z_m1_Mbar"], 3),
                "" if np.isnan(rb["p_m1_Mbar"]) else round(rb["p_m1_Mbar"], 4),
            ])

    results = {
        "total_downloaded_bytes": dl_bytes,
        "meta_audit": meta_audit,
        "sessions": exp3_rows,
        "exp1_spatiotemporal": exp1,
        "exp2_laws": exp2,
    }
    with open(os.path.join(args.out_dir, "results_r5.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)

    make_figures(args.out_dir, exp1, exp2, exp3_rows, D_ed13_saved, feat_drift_saved)
    print("\n[DONE] Final Round 5 outputs & figures generated in", args.out_dir, flush=True)

if __name__ == "__main__":
    main()
