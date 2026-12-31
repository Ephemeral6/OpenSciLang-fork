#!/usr/bin/env python3
"""
Cross-Ocean Humpback Song Divergence Across Six Sanctuaries, Causal Chorus-Superposition
Bias Audit, and Mechanistic Referee of Information-Theoretic Compression Laws
========================================================================================
Orthogonal B-track study extending OpenSciLang records `9efd` and `6a8f` (and prior
`0ec1`, `4d9b`, `19c5`, `e98c`) to brand-new, zero-overlap archival 48 kHz `.flac`
recordings across 6 NOAA SanctSound sanctuaries spanning 3 oceanic provinces / 2 ocean
basins (Central North Pacific: PM05 Gardner Pinnacles, HI04 Kauai, HI01 Maui; Eastern
North Pacific: CI04 & CI02 Channel Islands, MB01 Monterey Bay, OC02 Olympic Coast;
North Atlantic: SB03 Stellwagen Bank) plus 3 basin-matched zero-whale ambient controls.

Core Innovations & Experiments:
  1. Double-CRC-8/CRC-16 Verified Mid-File FLAC Seeking:
     Unlocks full equal-duration (180.0 s) lossless 48 kHz segments from deep inside
     300-600 MB archival FLAC files across Eastern North Pacific and North Atlantic
     sites without downloading full files (strictly <= 80 MB total download).

  2. Experiment 1 (Cross-Ocean & Trans-Pacific Repertoire Divergence + Information-
     Theoretic Cross-Compression Transfer, Strict SNR-Free 13D/4D & Stage-1b+):
     Quantifies acoustic divergence across 4 geographic scales (<300 km within-province,
     900-1,230 km Hawaiian Archipelago PM05<->HI, 3,800-4,600 km Trans-Pacific
     Central<->Eastern, and 7,800-8,600 km Cross-Ocean Pacific<->North Atlantic) using
     exact PSD Gower-centered PERMANOVA, Mantel & Partial Mantel tests (controlling for
     chorus hump H_chorus and hydrophone depth), and a new Markov-1 cross-entropy &
     LZ77 (zlib) Normalized Compression Distance (NCD) transfer matrix.

  3. Experiment 2 (Causal Acoustic Superposition — Solo vs Chorus Separation Audit):
     Acoustically superposes real pure-solo whale recordings into 2-whale (-6, -3, 0 dB),
     3-whale (0 dB), and same-whale self-shifted 2-whale choruses (plus a synthetic
     2-whale i.i.d. superposition control) to causally quantify how chorus overlap
     affects: (a) apparent repertoire divergence ("Trap 7: Chorus Superposition Fake
     Divergence"), (b) Menzerath-Altmann compression, (c) Zipf rank-frequency & Heaps
     scaling, and (d) Markov-1 / LZ77 lossless sequence compressibility.

  4. Experiment 3 (Mechanistic Referee of Compression Laws Across Ocean Basins):
     Replicates Zipf brevity (duration-blind 12D_noSNR_nodur), Zipf rank-frequency,
     Heaps' sublinear growth, LZ77/Markov-1 compressibility, and Menzerath-Altmann law
     (with Trap-5 fixed-window control, pause-delimited within-session permutation, and
     nosplit ablation) across 3 oceanic provinces, and directly solves `9efd` Open
     Problem #3 by testing Biomechanical Lung-Exhaustion (intra-bout positional decay
     & post-bout silence recovery) vs Anticipatory Compression (first-unit compression)
     against deterministic mechanistic positive/negative controls.

Usage:
  python humpback_b1_cross_ocean_chorus_laws.py --data-dir .local-data --out-dir . [--download]

Data source & attribution:
  NOAA Office of National Marine Sanctuaries and U.S. Navy (2019-2021).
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
import zlib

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
AMBIENT_TRIM_S = 80.0

# Stage-1b / Stage-1b+ zero-training morphology parameters (from e98c & 6a8f)
MORPH_MIN_DUR_S = 0.30
MORPH_MIN_LOW_FRAC = 0.25
MORPH_BASE_FLAT = 0.45
MORPH_MAX_FLAT_PLUS = 0.60
MORPH_SLOPE_CHORUS = 0.01

FEAT14_NAMES = [
    "log10_dur", "log2_fpeak", "log2_fcent", "log2_fbw",
    "log2_fq25", "log2_fq50", "log2_fq75", "fm_slope",
    "tonality_SNR", "b_80_250", "b_250_500", "b_500_1k", "b_1k_2k", "b_2k_3.5k",
]
TONALITY_IDX_14 = 8
FEAT13_NOSNR_NAMES = [n for i, n in enumerate(FEAT14_NAMES) if i != TONALITY_IDX_14]

# All 14 song segments (180.0 s each) + 3 basin-matched zero-whale ambient controls (90.0 s each)
# 100% brand-new files, zero overlap with records 0ec1, 4d9b, 19c5, e98c, 9efd, 6a8f
MANIFEST = [
    # --- Central North Pacific: PM05 Gardner Pinnacles (24.8168N, -168.1341W; Good 20-24kHz; 0 ships) ---
    {
        "id": "PM05_2020_Mar15", "site": "PM05", "province": "Central_Pacific", "basin": "North_Pacific",
        "deployment": "PM05_01", "category": "song", "date": "2020-03-15", "year": 2020,
        "lat": 24.8168, "lon": -168.1341, "depth_m": 60.0, "b_start": 0, "range_bytes": 6500000, "trim_s": SONG_TRIM_S,
        "gcs_object": "sanctsound/audio/pm05/sanctsound_pm05_01/audio/SanctSound_PM05_01_671125544_200315120612.flac",
        "meta_object": "sanctsound/audio/pm05/sanctsound_pm05_01/metadata/SanctSound_PM05_01.json",
    },
    {
        "id": "PM05_2020_Mar23", "site": "PM05", "province": "Central_Pacific", "basin": "North_Pacific",
        "deployment": "PM05_01", "category": "song", "date": "2020-03-23", "year": 2020,
        "lat": 24.8168, "lon": -168.1341, "depth_m": 60.0, "b_start": 0, "range_bytes": 6500000, "trim_s": SONG_TRIM_S,
        "gcs_object": "sanctsound/audio/pm05/sanctsound_pm05_01/audio/SanctSound_PM05_01_671125544_200323100612.flac",
        "meta_object": "sanctsound/audio/pm05/sanctsound_pm05_01/metadata/SanctSound_PM05_01.json",
    },
    {
        "id": "PM05_2020_Apr13", "site": "PM05", "province": "Central_Pacific", "basin": "North_Pacific",
        "deployment": "PM05_01", "category": "song", "date": "2020-04-13", "year": 2020,
        "lat": 24.8168, "lon": -168.1341, "depth_m": 60.0, "b_start": 0, "range_bytes": 6500000, "trim_s": SONG_TRIM_S,
        "gcs_object": "sanctsound/audio/pm05/sanctsound_pm05_01/audio/SanctSound_PM05_01_671125544_200413110612.flac",
        "meta_object": "sanctsound/audio/pm05/sanctsound_pm05_01/metadata/SanctSound_PM05_01.json",
    },
    # --- Central North Pacific: HI04 Kauai (22.2635N, -159.5864W; Good 20-24kHz) ---
    {
        "id": "HI04_2020_Feb14", "site": "HI04", "province": "Central_Pacific", "basin": "North_Pacific",
        "deployment": "HI04_02", "category": "song", "date": "2020-02-14", "year": 2020,
        "lat": 22.2635, "lon": -159.5864, "depth_m": 77.8, "b_start": 0, "range_bytes": 4950000, "trim_s": SONG_TRIM_S,
        "gcs_object": "sanctsound/audio/hi04/sanctsound_hi04_02/audio/SanctSound_HI04_02_1207992369_200214174829.flac",
        "meta_object": "sanctsound/audio/hi04/sanctsound_hi04_02/metadata/SanctSound_HI04_02.json",
    },
    {
        "id": "HI04_2020_Mar31", "site": "HI04", "province": "Central_Pacific", "basin": "North_Pacific",
        "deployment": "HI04_02", "category": "song", "date": "2020-03-31", "year": 2020,
        "lat": 22.2635, "lon": -159.5864, "depth_m": 77.8, "b_start": 0, "range_bytes": 5100000, "trim_s": SONG_TRIM_S,
        "gcs_object": "sanctsound/audio/hi04/sanctsound_hi04_02/audio/SanctSound_HI04_02_1207992369_200331021427.flac",
        "meta_object": "sanctsound/audio/hi04/sanctsound_hi04_02/metadata/SanctSound_HI04_02.json",
    },
    # --- Central North Pacific: HI01 Maui Peak Breeding Chorus (20.8070N, -156.6547W; Good 20-24kHz) ---
    {
        "id": "HI01_2020_Feb03", "site": "HI01", "province": "Central_Pacific", "basin": "North_Pacific",
        "deployment": "HI01_02", "category": "song", "date": "2020-02-03", "year": 2020,
        "lat": 20.8070, "lon": -156.6547, "depth_m": 59.7, "b_start": 0, "range_bytes": 5400000, "trim_s": SONG_TRIM_S,
        "gcs_object": "sanctsound/audio/hi01/sanctsound_hi01_02/audio/SanctSound_HI01_02_671129638_200203235651.flac",
        "meta_object": "sanctsound/audio/hi01/sanctsound_hi01_02/metadata/SanctSound_HI01_02.json",
    },
    {
        "id": "HI01_2020_Mar27", "site": "HI01", "province": "Central_Pacific", "basin": "North_Pacific",
        "deployment": "HI01_02", "category": "song", "date": "2020-03-27", "year": 2020,
        "lat": 20.8070, "lon": -156.6547, "depth_m": 59.7, "b_start": 0, "range_bytes": 5300000, "trim_s": SONG_TRIM_S,
        "gcs_object": "sanctsound/audio/hi01/sanctsound_hi01_02/audio/SanctSound_HI01_02_671129638_200327234916.flac",
        "meta_object": "sanctsound/audio/hi01/sanctsound_hi01_02/metadata/SanctSound_HI01_02.json",
    },
    # --- Eastern North Pacific: Channel Islands CI04/CI02, Monterey Bay MB01, Olympic Coast OC02 (Mid-file CRC seek!) ---
    {
        "id": "CI04_2020_Feb13", "site": "CI04", "province": "Eastern_Pacific", "basin": "North_Pacific",
        "deployment": "CI04_04", "category": "song", "date": "2020-02-13", "year": 2020,
        "lat": 33.8480, "lon": -120.1160, "depth_m": 151.5, "b_start": 371683484, "range_bytes": 4400000, "trim_s": SONG_TRIM_S,
        "gcs_object": "sanctsound/audio/ci04/sanctsound_ci04_04/audio/SanctSound_CI04_04_671387685_200213075750.flac",
        "meta_object": "sanctsound/audio/ci04/sanctsound_ci04_04/metadata/SanctSound_CI04_04.json",
    },
    {
        "id": "CI04_2020_Feb25", "site": "CI04", "province": "Eastern_Pacific", "basin": "North_Pacific",
        "deployment": "CI04_04", "category": "song", "date": "2020-02-25", "year": 2020,
        "lat": 33.8480, "lon": -120.1160, "depth_m": 151.5, "b_start": 301802852, "range_bytes": 4400000, "trim_s": SONG_TRIM_S,
        "gcs_object": "sanctsound/audio/ci04/sanctsound_ci04_04/audio/SanctSound_CI04_04_671387685_200225075605.flac",
        "meta_object": "sanctsound/audio/ci04/sanctsound_ci04_04/metadata/SanctSound_CI04_04.json",
    },
    {
        "id": "CI02_2020_Oct14", "site": "CI02", "province": "Eastern_Pacific", "basin": "North_Pacific",
        "deployment": "CI02_05", "category": "song", "date": "2020-10-14", "year": 2020,
        "lat": 34.0860, "lon": -120.5170, "depth_m": 74.0, "b_start": 479171617, "range_bytes": 5100000, "trim_s": SONG_TRIM_S,
        "gcs_object": "sanctsound/audio/ci02/sanctsound_ci02_05/audio/SanctSound_CI02_05_671359013_201014084049.flac",
        "meta_object": "sanctsound/audio/ci02/sanctsound_ci02_05/metadata/SanctSound_CI02_05.json",
    },
    {
        "id": "MB01_2020_Apr23", "site": "MB01", "province": "Eastern_Pacific", "basin": "North_Pacific",
        "deployment": "MB01_05", "category": "song", "date": "2020-04-23", "year": 2020,
        "lat": 36.7977, "lon": -121.9757, "depth_m": 115.5, "b_start": 47322845, "range_bytes": 4200000, "trim_s": SONG_TRIM_S,
        "gcs_object": "sanctsound/audio/mb01/sanctsound_mb01_05/audio/SanctSound_MB01_05_671621160_200423045837.flac",
        "meta_object": "sanctsound/audio/mb01/sanctsound_mb01_05/metadata/SanctSound_MB01_05.json",
    },
    {
        "id": "OC02_2019_Oct24", "site": "OC02", "province": "Eastern_Pacific", "basin": "North_Pacific",
        "deployment": "OC02_02", "category": "song", "date": "2019-10-24", "year": 2019,
        "lat": 48.4903, "lon": -125.0037, "depth_m": 90.5, "b_start": 8229409, "range_bytes": 4200000, "trim_s": SONG_TRIM_S,
        "gcs_object": "sanctsound/audio/oc02/sanctsound_oc02_02/audio/SanctSound_OC02_02_671117349_191024073613.flac",
        "meta_object": "sanctsound/audio/oc02/sanctsound_oc02_02/metadata/SanctSound_OC02_02.json",
    },
    # --- North Atlantic: Stellwagen Bank SB03 (42.2551N, -70.1789W; Good 20-24kHz; Mid-file CRC seek!) ---
    {
        "id": "SB03_2020_Apr30", "site": "SB03", "province": "North_Atlantic", "basin": "North_Atlantic",
        "deployment": "SB03_09", "category": "song", "date": "2020-04-30", "year": 2020,
        "lat": 42.2551, "lon": -70.1789, "depth_m": 42.1, "b_start": 191671648, "range_bytes": 4600000, "trim_s": SONG_TRIM_S,
        "gcs_object": "sanctsound/audio/sb03/sanctsound_sb03_09/audio/SanctSound_SB03_09_805867544_200429232854.flac",
        "meta_object": "sanctsound/audio/sb03/sanctsound_sb03_09/metadata/SanctSound_SB03_09.json",
    },
    {
        "id": "SB03_2019_Sep09", "site": "SB03", "province": "North_Atlantic", "basin": "North_Atlantic",
        "deployment": "SB03_05", "category": "song", "date": "2019-09-09", "year": 2019,
        "lat": 42.2551, "lon": -70.1789, "depth_m": 41.3, "b_start": 185200470, "range_bytes": 3800000, "trim_s": SONG_TRIM_S,
        "gcs_object": "sanctsound/audio/sb03/sanctsound_sb03_05/audio/SanctSound_SB03_05_1677778970_190909180738.flac",
        "meta_object": "sanctsound/audio/sb03/sanctsound_sb03_05/metadata/SanctSound_SB03_05.json",
    },
    # --- Basin-Matched Zero-Whale Ambient Controls (90.0 s each; GoogleAI=0 or Presence=0; NoShip; Good) ---
    {
        "id": "PM05_ambient", "site": "PM05", "province": "Central_Pacific", "basin": "North_Pacific",
        "deployment": "PM05_01", "category": "ambient", "date": "2019-11-25", "year": 2019,
        "lat": 24.8168, "lon": -168.1341, "depth_m": 60.0, "b_start": 0, "range_bytes": 3100000, "trim_s": AMBIENT_TRIM_S,
        "gcs_object": "sanctsound/audio/pm05/sanctsound_pm05_01/audio/SanctSound_PM05_01_671125544_191125110002.flac",
        "meta_object": "sanctsound/audio/pm05/sanctsound_pm05_01/metadata/SanctSound_PM05_01.json",
    },
    {
        "id": "CI02_ambient", "site": "CI02", "province": "Eastern_Pacific", "basin": "North_Pacific",
        "deployment": "CI02_04", "category": "ambient", "date": "2020-03-07", "year": 2020,
        "lat": 34.0860, "lon": -120.5170, "depth_m": 74.0, "b_start": 0, "range_bytes": 2300000, "trim_s": AMBIENT_TRIM_S,
        "gcs_object": "sanctsound/audio/ci02/sanctsound_ci02_04/audio/SanctSound_CI02_04_671883305_200307135510.flac",
        "meta_object": "sanctsound/audio/ci02/sanctsound_ci02_04/metadata/SanctSound_CI02_04.json",
    },
    {
        "id": "SB01_ambient", "site": "SB01", "province": "North_Atlantic", "basin": "North_Atlantic",
        "deployment": "SB01_09", "category": "ambient", "date": "2020-06-07", "year": 2020,
        "lat": 42.5390, "lon": -70.3550, "depth_m": 47.3, "b_start": 0, "range_bytes": 2100000, "trim_s": AMBIENT_TRIM_S,
        "gcs_object": "sanctsound/audio/sb01/sanctsound_sb01_09/audio/SanctSound_SB01_09_67403784_200607044942.flac",
        "meta_object": "sanctsound/audio/sb01/sanctsound_sb01_09/metadata/SanctSound_SB01_09.json",
    },
]

# ---------------- Embedded ANSI C99 Double-CRC FLAC Decoder (Prefix & Mid-File Sync-Scan) ----------------

FLAC_C_SRC = r"""
#include <stdint.h>
#include <stddef.h>
#include <string.h>

typedef struct {
    const uint8_t *buf; size_t len; size_t byte_pos;
    uint64_t bit_buf; int bit_cnt; int eof;
} BitReader;

static inline void br_init(BitReader *br, const uint8_t *buf, size_t len, size_t pos) {
    br->buf = buf; br->len = len; br->byte_pos = pos;
    br->bit_buf = 0; br->bit_cnt = 0; br->eof = 0;
}
static inline size_t br_byte_offset(const BitReader *br) { return br->byte_pos - (size_t)(br->bit_cnt >> 3); }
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
    uint64_t m = (n == 64) ? ~0ULL : ((1ULL << n) - 1ULL);
    return (uint32_t)((br->bit_buf >> br->bit_cnt) & m);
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
        uint64_t m = (br->bit_cnt == 64) ? ~0ULL : ((1ULL << br->bit_cnt) - 1ULL);
        uint64_t top = br->bit_buf & m;
        if (top == 0) { q += (uint32_t)br->bit_cnt; br->bit_cnt = 0; }
        else {
            int lz = __builtin_clzll(top) - (64 - br->bit_cnt);
            q += (uint32_t)lz; br->bit_cnt -= (lz + 1);
            return q;
        }
    }
}
static inline void br_align(BitReader *br) { br->bit_cnt -= (br->bit_cnt & 7); }
static uint8_t flac_crc8(const uint8_t *d, size_t n) {
    uint8_t c = 0;
    for (size_t i = 0; i < n; i++) {
        c ^= d[i];
        for (int b = 0; b < 8; b++) c = (c & 0x80) ? (uint8_t)((c << 1) ^ 0x07) : (uint8_t)(c << 1);
    }
    return c;
}
static uint16_t flac_crc16(const uint8_t *d, size_t n) {
    uint16_t c = 0;
    for (size_t i = 0; i < n; i++) {
        c ^= (uint16_t)d[i] << 8;
        for (int b = 0; b < 8; b++) c = (c & 0x8000) ? (uint16_t)((c << 1) ^ 0x8005) : (uint16_t)(c << 1);
    }
    return c;
}
static uint64_t br_read_utf8(BitReader *br) {
    uint32_t b0 = br_read_u(br, 8);
    if (br->eof || (b0 & 0x80) == 0) return b0;
    int ex = 0; uint64_t v = 0;
    if ((b0 & 0xE0) == 0xC0) { ex = 1; v = b0 & 0x1F; }
    else if ((b0 & 0xF0) == 0xE0) { ex = 2; v = b0 & 0x0F; }
    else if ((b0 & 0xF8) == 0xF0) { ex = 3; v = b0 & 0x07; }
    else if ((b0 & 0xFC) == 0xF8) { ex = 4; v = b0 & 0x03; }
    else if ((b0 & 0xFE) == 0xFC) { ex = 5; v = b0 & 0x01; }
    else { ex = 6; v = 0; }
    for (int i = 0; i < ex; i++) v = (v << 6) | (br_read_u(br, 8) & 0x3F);
    return v;
}
static int decode_residual(BitReader *br, int32_t *out, int bs, int order) {
    int m = (int)br_read_u(br, 2);
    if (br->eof) return 1;
    if (m > 1) return -10;
    int pb = (m == 0) ? 4 : 5, esc = (m == 0) ? 15 : 31;
    int po = (int)br_read_u(br, 4), np = 1 << po, pbase = bs >> po, idx = order;
    for (int p = 0; p < np; p++) {
        int n = (p == 0) ? (pbase - order) : pbase;
        if (n < 0 || idx + n > bs) return -11;
        int pr = (int)br_read_u(br, pb);
        if (br->eof) return 1;
        if (pr == esc) {
            int rb = (int)br_read_u(br, 5);
            if (rb == 0) { for (int i = 0; i < n; i++) out[idx++] = 0; }
            else { for (int i = 0; i < n; i++) { out[idx++] = br_read_s(br, rb); if (br->eof) return 1; } }
        } else {
            for (int i = 0; i < n; i++) {
                uint32_t q = br_read_unary(br), r = br_read_u(br, pr);
                if (br->eof) return 1;
                uint32_t u = (q << pr) | r;
                out[idx++] = (int32_t)((u >> 1) ^ (-(int32_t)(u & 1U)));
            }
        }
    }
    return 0;
}

static size_t try_decode_frame(
    const uint8_t *data, size_t data_len, size_t pos, int si_bps,
    int32_t *buf, int *out_bs, uint64_t *out_fnum, int *out_var
) {
    if (pos + 8 > data_len) return 0;
    if (data[pos] != 0xFF || (data[pos + 1] & 0xFC) != 0xF8) return 0;
    BitReader br; br_init(&br, data, data_len, pos);
    if (br_read_u(&br, 14) != 0x3FFE) return 0;
    if (br_read_u(&br, 1) != 0) return 0;
    int var_bs = (int)br_read_u(&br, 1);
    int bsc = (int)br_read_u(&br, 4), src = (int)br_read_u(&br, 4);
    if (br_read_u(&br, 4) != 0) return 0;
    int ssc = (int)br_read_u(&br, 3);
    if (br_read_u(&br, 1) != 0) return 0;
    uint64_t fnum = br_read_utf8(&br);
    if (br.eof) return 0;
    int bs = 0;
    if (bsc == 1) bs = 192;
    else if (bsc >= 2 && bsc <= 5) bs = 576 << (bsc - 2);
    else if (bsc == 6) bs = (int)br_read_u(&br, 8) + 1;
    else if (bsc == 7) bs = (int)br_read_u(&br, 16) + 1;
    else if (bsc >= 8 && bsc <= 15) bs = 256 << (bsc - 8);
    else return 0;
    if (bs <= 0 || bs > 65536) return 0;
    if (src == 12) (void)br_read_u(&br, 8);
    else if (src == 13 || src == 14) (void)br_read_u(&br, 16);
    else if (src == 15) return 0;
    if (br.eof) return 0;
    size_t hend = br_byte_offset(&br);
    uint8_t crc8 = (uint8_t)br_read_u(&br, 8);
    if (br.eof || crc8 != flac_crc8(data + pos, hend - pos)) return 0;
    int bps = si_bps;
    if (ssc == 1) bps = 8; else if (ssc == 2) bps = 12; else if (ssc == 4) bps = 16;
    else if (ssc == 5) bps = 20; else if (ssc == 6) bps = 24; else if (ssc == 3 || ssc == 7) return 0;
    if (br_read_u(&br, 1) != 0) return 0;
    int st = (int)br_read_u(&br, 6), w = 0;
    if (br_read_u(&br, 1)) w = (int)br_read_unary(&br) + 1;
    if (br.eof) return 0;
    int sbps = bps - w; if (sbps <= 0 || sbps > 32) return 0;
    if (st == 0) { int32_t c = br_read_s(&br, sbps); if (br.eof) return 0; for (int i = 0; i < bs; i++) buf[i] = c; }
    else if (st == 1) { for (int i = 0; i < bs; i++) { buf[i] = br_read_s(&br, sbps); if (br.eof) return 0; } }
    else if (st >= 8 && st <= 12) {
        int o = st - 8;
        for (int i = 0; i < o; i++) buf[i] = br_read_s(&br, sbps);
        if (br.eof || decode_residual(&br, buf, bs, o) != 0) return 0;
        if (o == 1) { for (int i = 1; i < bs; i++) buf[i] += buf[i - 1]; }
        else if (o == 2) { for (int i = 2; i < bs; i++) buf[i] += 2 * buf[i - 1] - buf[i - 2]; }
        else if (o == 3) { for (int i = 3; i < bs; i++) buf[i] += 3 * buf[i - 1] - 3 * buf[i - 2] + buf[i - 3]; }
        else if (o == 4) { for (int i = 4; i < bs; i++) buf[i] += 4 * buf[i - 1] - 6 * buf[i - 2] + 4 * buf[i - 3] - buf[i - 4]; }
    } else if (st >= 32 && st <= 63) {
        int o = st - 31; int32_t cf[32];
        for (int i = 0; i < o; i++) buf[i] = br_read_s(&br, sbps);
        int pr = (int)br_read_u(&br, 4) + 1, sh = br_read_s(&br, 5);
        for (int i = 0; i < o; i++) cf[i] = br_read_s(&br, pr);
        if (br.eof || decode_residual(&br, buf, bs, o) != 0) return 0;
        for (int i = o; i < bs; i++) {
            int64_t sm = 0;
            for (int j = 0; j < o; j++) sm += (int64_t)cf[j] * (int64_t)buf[i - 1 - j];
            buf[i] += (int32_t)(sm >> sh);
        }
    } else return 0;
    br_align(&br);
    size_t pend = br_byte_offset(&br);
    uint16_t crc16 = (uint16_t)br_read_u(&br, 16);
    if (br.eof || crc16 != flac_crc16(data + pos, pend - pos)) return 0;
    if (w > 0) { for (int i = 0; i < bs; i++) buf[i] <<= w; }
    *out_bs = bs; *out_fnum = fnum; *out_var = var_bs;
    return pend + 2;
}

int decode_flac_chunk_mono(
    const uint8_t *data, size_t data_len, int si_bps, int is_prefix,
    int32_t *pcm_out, size_t max_samples,
    size_t *dec_n, size_t *nfr, uint64_t *first_sample_out, uint32_t *out_sr
) {
    static int32_t buf[65536];
    static int32_t buf2[65536];
    size_t start_pos = 0;
    *out_sr = 48000;
    if (is_prefix) {
        if (data_len < 42 || memcmp(data, "fLaC", 4) != 0) return -1;
        size_t pos = 4;
        while (pos + 4 <= data_len) {
            uint8_t h = data[pos]; int last = (h >> 7) & 1, bt = h & 0x7F;
            uint32_t bl = ((uint32_t)data[pos + 1] << 16) | ((uint32_t)data[pos + 2] << 8) | data[pos + 3];
            pos += 4; if (pos + bl > data_len) return -2;
            if (bt == 0 && bl >= 34) {
                uint64_t v = 0; for (int i = 0; i < 8; i++) v = (v << 8) | data[pos + 10 + i];
                *out_sr = (uint32_t)((v >> 44) & 0xFFFFF);
                si_bps = (int)(((v >> 36) & 0x1F) + 1);
            }
            pos += bl; if (last) break;
        }
        start_pos = pos;
        *first_sample_out = 0;
    } else {
        start_pos = data_len;
        for (size_t p = 0; p + 16 < data_len; p++) {
            if (data[p] == 0xFF && (data[p + 1] & 0xFC) == 0xF8) {
                int bs1 = 0, v1 = 0, bs2 = 0, v2 = 0; uint64_t fn1 = 0, fn2 = 0;
                size_t p2 = try_decode_frame(data, data_len, p, si_bps, buf, &bs1, &fn1, &v1);
                if (p2 > p) {
                    size_t p3 = try_decode_frame(data, data_len, p2, si_bps, buf2, &bs2, &fn2, &v2);
                    if (p3 > p2) {
                        start_pos = p;
                        *first_sample_out = v1 ? fn1 : (fn1 * (uint64_t)bs1);
                        break;
                    }
                }
            }
        }
        if (start_pos >= data_len) return -99;
    }
    size_t pos = start_pos, total = 0, frames = 0;
    while (pos < data_len) {
        int bs = 0, v = 0; uint64_t fn = 0;
        size_t nxt = try_decode_frame(data, data_len, pos, si_bps, buf, &bs, &fn, &v);
        if (nxt <= pos) break;
        size_t avail = (total + (size_t)bs > max_samples) ? (max_samples - total) : (size_t)bs;
        for (size_t i = 0; i < avail; i++) pcm_out[total + i] = buf[i];
        total += avail; frames++; pos = nxt;
        if (total >= max_samples) break;
    }
    *dec_n = total; *nfr = frames;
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
    td = tempfile.mkdtemp(prefix="flac_b1_")
    c_path = os.path.join(td, "flac_dec.c")
    so_path = os.path.join(td, "flac_dec" + (".dll" if os.name == "nt" else ".so"))
    with open(c_path, "w", encoding="utf-8") as f:
        f.write(FLAC_C_SRC)
    cmd = [cc, "-O3", "-shared"]
    if os.name != "nt":
        cmd.append("-fPIC")
    cmd += [c_path, "-o", so_path]
    subprocess.run(cmd, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    lib = ctypes.CDLL(so_path)
    lib.decode_flac_chunk_mono.argtypes = [
        ctypes.c_char_p, ctypes.c_size_t, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_int32), ctypes.c_size_t,
        ctypes.POINTER(ctypes.c_size_t), ctypes.POINTER(ctypes.c_size_t),
        ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_uint32),
    ]
    lib.decode_flac_chunk_mono.restype = ctypes.c_int
    _FLAC_LIB = lib
    return lib

def decode_flac_segment(path, item):
    with open(path, "rb") as f:
        raw = f.read()
    sha = hashlib.sha256(raw).hexdigest()
    lib = get_flac_lib()
    is_prefix = 1 if item["b_start"] == 0 else 0
    max_samp = int(math.ceil((item["trim_s"] + 60.0) * 48000))
    pcm = np.empty(max_samp, dtype=np.int32)
    dn = ctypes.c_size_t(0); nf = ctypes.c_size_t(0)
    fsamp = ctypes.c_uint64(0); sr = ctypes.c_uint32(48000)
    rc = lib.decode_flac_chunk_mono(
        raw, len(raw), 16, is_prefix,
        pcm.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)), max_samp,
        ctypes.byref(dn), ctypes.byref(nf), ctypes.byref(fsamp), ctypes.byref(sr),
    )
    if rc != 0:
        raise RuntimeError(f"FLAC CRC decode failed rc={rc} on {item['id']}")
    fs = int(sr.value)
    n_avail = int(dn.value)
    dur_avail = n_avail / fs
    n_trim = int(round(item["trim_s"] * fs))
    if n_avail < n_trim:
        raise RuntimeError(f"{item['id']}: decoded {dur_avail:.2f}s < required {item['trim_s']:.1f}s")
    x = pcm[:n_trim].astype(np.float64) / 32768.0
    x -= np.mean(x)
    return x, fs, {
        "bytes": len(raw),
        "b_start": item["b_start"],
        "sha256": sha,
        "sr_orig": fs,
        "start_offset_s": round(float(fsamp.value) / fs, 2),
        "decoded_s": round(dur_avail, 2),
        "trimmed_s": round(n_trim / fs, 2),
        "crc_verified_frames": int(nf.value),
    }

def download_data(data_dir):
    import requests
    from requests.adapters import HTTPAdapter
    from urllib3.util.retry import Retry
    os.makedirs(data_dir, exist_ok=True)
    sess = requests.Session()
    sess.mount("https://", HTTPAdapter(max_retries=Retry(total=4, backoff_factor=0.5, status_forcelist=[429, 500, 502, 503, 504])))
    total_bytes = 0
    seen_meta = set()
    for item in MANIFEST:
        local = os.path.join(data_dir, item["id"] + ".flac.part")
        if os.path.exists(local) and os.path.getsize(local) == item["range_bytes"]:
            total_bytes += os.path.getsize(local)
        else:
            url = GCS_BASE + item["gcs_object"]
            b0 = item["b_start"]
            b1 = b0 + item["range_bytes"] - 1
            print(f"[DL] {item['id']:16s} ({item['range_bytes']/1e6:.2f} MB @ {b0}) <- {item['gcs_object'].split('/')[-1]}", flush=True)
            r = sess.get(url, headers={"Range": f"bytes={b0}-{b1}"}, timeout=30)
            if r.status_code not in (200, 206):
                raise RuntimeError(f"HTTP {r.status_code} for {url}")
            with open(local, "wb") as f:
                f.write(r.content)
            total_bytes += len(r.content)
        mobj = item["meta_object"]
        if mobj not in seen_meta:
            seen_meta.add(mobj)
            mlocal = os.path.join(data_dir, item["deployment"] + "_meta.json")
            if os.path.exists(mlocal):
                total_bytes += os.path.getsize(mlocal)
            else:
                r = sess.get(GCS_BASE + mobj, timeout=30)
                r.raise_for_status()
                with open(mlocal, "wb") as f:
                    f.write(r.content)
                total_bytes += len(r.content)
    print(f"[DL] Total downloaded bytes: {total_bytes:,} ({total_bytes/1e6:.2f} MB)", flush=True)
    if total_bytes > 80_000_000:
        raise RuntimeError(f"Download budget exceeded: {total_bytes} > 80 MB")
    return total_bytes

# ---------------- Signal Front-End & Feature Extraction ----------------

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
    bg1 = bg[:, 0]
    h_chorus = float(
        np.mean(bg1[(fm >= 300.0) & (fm <= 1000.0)])
        - np.mean(bg1[((fm >= 100.0) & (fm <= 200.0)) | ((fm >= 2000.0) & (fm <= 3500.0))])
    )
    flat_thresh_plus = float(min(MORPH_MAX_FLAT_PLUS, MORPH_BASE_FLAT + MORPH_SLOPE_CHORUS * max(0.0, h_chorus)))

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
        feat12_noSNR_nodur = feat13_noSNR[1:].copy()

        pass_1b = (dur >= MORPH_MIN_DUR_S) and (low_frac >= MORPH_MIN_LOW_FRAC) and (flatness <= MORPH_BASE_FLAT)
        pass_1bp = (dur >= MORPH_MIN_DUR_S) and (low_frac >= MORPH_MIN_LOW_FRAC) and (flatness <= flat_thresh_plus)
        units.append({
            "t_start": t0, "t_end": t1 + dt, "t_mid": 0.5 * (t0 + t1 + dt),
            "dur": float(dur), "f_cent": f_cent, "f_peak": f_peak,
            "low_frac": low_frac, "flatness": flatness, "tonal_snr": tonality,
            "fm_slope": fm_slope, "pass_1b": bool(pass_1b), "pass_1bp": bool(pass_1bp),
            "feat14": feat14, "feat5": feat5,
            "feat13_noSNR": feat13_noSNR, "feat4_noSNR": feat4_noSNR,
            "feat12_noSNR_nodur": feat12_noSNR_nodur,
        })
    return units, {"h_chorus_db": h_chorus, "flat_thresh_plus": flat_thresh_plus}

# ---------------- Distance, PERMANOVA, Mantel & Information-Theoretic Helpers ----------------

def haversine_km(lat1, lon1, lat2, lon2):
    R = 6371.0
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dp = math.radians(lat2 - lat1); dl = math.radians(lon2 - lon1)
    a = math.sin(dp / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2) ** 2
    return 2.0 * R * math.asin(min(1.0, math.sqrt(a)))

def energy_distance(X, Y):
    d_xy = np.mean(cdist(X, Y, metric="euclidean"))
    d_xx = np.mean(cdist(X, X, metric="euclidean"))
    d_yy = np.mean(cdist(Y, Y, metric="euclidean"))
    return float(math.sqrt(max(0.0, 2.0 * d_xy - d_xx - d_yy)))

def jsd_bits(p, q, eps=1e-9):
    p = np.asarray(p, dtype=np.float64) + eps
    q = np.asarray(q, dtype=np.float64) + eps
    p /= p.sum(); q /= q.sum()
    return float(jensenshannon(p, q, base=2.0) ** 2)

def permanova_oneway_psd(D_sq, labels, n_perm=2000, seed=20260701):
    """Exact PSD Gower-centered one-way PERMANOVA on squared Euclidean distance matrix D_sq."""
    n = D_sq.shape[0]
    H = np.eye(n) - np.ones((n, n)) / n
    G = -0.5 * H @ D_sq @ H
    min_eig = float(np.min(np.linalg.eigvalsh(G)))
    ss_tot = float(np.trace(G))
    uniq = sorted(set(labels))
    k = len(uniq)

    def calc_r2_f(lbls):
        ss_between = 0.0
        for u in uniq:
            idx = [i for i, l in enumerate(lbls) if l == u]
            if len(idx) > 0:
                ss_between += float(np.sum(G[np.ix_(idx, idx)])) / len(idx)
        ss_within = max(ss_tot - ss_between, 1e-15)
        r2 = ss_between / max(ss_tot, 1e-15)
        f_stat = (ss_between / max(k - 1, 1)) / (ss_within / max(n - k, 1))
        return r2, f_stat

    r2_obs, f_obs = calc_r2_f(labels)
    rng = np.random.default_rng(seed)
    ge = 0
    arr = list(labels)
    for _ in range(n_perm):
        perm = list(rng.permutation(arr))
        _, fp = calc_r2_f(perm)
        if fp >= f_obs - 1e-12:
            ge += 1
    p_val = (ge + 1.0) / (n_perm + 1.0)
    return {"R2": round(r2_obs, 4), "F": round(f_obs, 4), "p": round(p_val, 4), "min_eig": min_eig}

def mantel_test(D1, D2, Z_ctrl=None, n_perm=2000, seed=20260702):
    """Mantel & Partial Mantel test (Pearson r on upper triangle, controlling for optional covariate matrices)."""
    n = D1.shape[0]
    iu = np.triu_indices(n, 1)
    y = D1[iu].astype(np.float64)
    x = D2[iu].astype(np.float64)

    def residualize(v, Zs):
        if not Zs:
            return v - np.mean(v)
        M = np.column_stack([np.ones(len(v))] + [z[iu] for z in Zs])
        beta, _, _, _ = np.linalg.lstsq(M, v, rcond=None)
        return v - M @ beta

    def corr(a, b):
        return float(np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b) + 1e-15))

    x_res = residualize(x, Z_ctrl)
    y_res = residualize(y, Z_ctrl)
    r_obs = corr(x_res, y_res)

    rng = np.random.default_rng(seed)
    ge = 0
    for _ in range(n_perm):
        p = rng.permutation(n)
        D1p = D1[np.ix_(p, p)]
        yp_res = residualize(D1p[iu], Z_ctrl)
        if corr(x_res, yp_res) >= r_obs - 1e-12:
            ge += 1
    return {"r": round(r_obs, 4), "p": round((ge + 1.0) / (n_perm + 1.0), 4)}

def markov1_cross_entropy(seq_train, seq_test, K, alpha=0.5):
    """Laplace-smoothed Markov-1 cross-entropy H(test || train) in bits/unit."""
    counts = np.full((K, K), alpha, dtype=np.float64)
    for a, b in zip(seq_train[:-1], seq_train[1:]):
        counts[a, b] += 1.0
    probs = counts / np.sum(counts, axis=1, keepdims=True)
    if len(seq_test) < 2:
        return float("nan")
    ll = 0.0
    for a, b in zip(seq_test[:-1], seq_test[1:]):
        ll -= math.log2(probs[a, b])
    return float(ll / (len(seq_test) - 1))

def lz_ncd(seq_a, seq_b):
    """Normalized Compression Distance using zlib (LZ77) on ASCII-encoded discrete unit sequences."""
    ba = bytes([65 + int(x) for x in seq_a])
    bb = bytes([65 + int(x) for x in seq_b])
    ca = len(zlib.compress(ba, level=9))
    cb = len(zlib.compress(bb, level=9))
    cab = len(zlib.compress(ba + bb, level=9))
    cba = len(zlib.compress(bb + ba, level=9))
    c_both = 0.5 * (cab + cba)
    return float((c_both - min(ca, cb)) / max(ca, cb, 1))

def seq_entropy_and_lz(seq, K, n_surr=300, seed=20260703):
    """Compute H1, H2, Markov-1 redundancy (dH2), LZ77 compression ratio, and z-scores vs i.i.d. & Markov-1."""
    n = len(seq)
    if n < 20:
        return None
    seq = np.asarray(seq, dtype=np.int64)
    p1 = np.bincount(seq, minlength=K).astype(np.float64)
    p1 /= p1.sum()
    h1 = float(-np.sum(p1[p1 > 0] * np.log2(p1[p1 > 0])))

    T = np.zeros((K, K), dtype=np.float64)
    for a, b in zip(seq[:-1], seq[1:]):
        T[a, b] += 1.0
    row_s = T.sum(axis=1)
    h2 = 0.0
    for i in range(K):
        if row_s[i] > 0:
            pi = T[i] / row_s[i]
            h2 += (row_s[i] / (n - 1)) * float(-np.sum(pi[pi > 0] * np.log2(pi[pi > 0])))
    dh2 = h1 - h2

    # LZ77 bytes per unit (lower = more compressible)
    bseq = bytes([65 + int(x) for x in seq])
    lz_raw = len(zlib.compress(bseq, level=9)) / float(n)

    # Zipf rank-frequency exponent alpha on occupied types (freq >= 1)
    freqs = np.sort(np.bincount(seq, minlength=K))[::-1]
    freqs_nz = freqs[freqs > 0]
    ranks = np.arange(1, len(freqs_nz) + 1, dtype=np.float64)
    if len(freqs_nz) >= 3:
        slope_z, _, r_z, _, _ = stats.linregress(np.log10(ranks), np.log10(freqs_nz))
        zipf_alpha = float(-slope_z); zipf_r2 = float(r_z ** 2)
    else:
        zipf_alpha, zipf_r2 = 0.0, 0.0

    # Heaps' law exponent beta: mean unique types V(m) over random prefix lengths
    rng = np.random.default_rng(seed)
    ms = np.unique(np.linspace(max(5, n // 10), n, 15).astype(int))
    vs = [len(set(seq[:m])) for m in ms]
    if len(ms) >= 4 and len(set(vs)) > 1:
        heaps_beta = float(stats.linregress(np.log10(ms), np.log10(vs))[0])
    else:
        heaps_beta = 0.0

    # Surrogates: i.i.d. shuffle + empirical Markov-1 chain
    dh2_iid, lz_iid, lz_m1 = [], [], []
    T_prob = np.where(row_s[:, None] > 0, T / np.maximum(row_s[:, None], 1.0), p1[None, :])
    cdf_T = np.cumsum(T_prob, axis=1)
    cdf_T[:, -1] = 1.0
    for _ in range(n_surr):
        sh = rng.permutation(seq)
        Ts = np.zeros((K, K), dtype=np.float64)
        for a, b in zip(sh[:-1], sh[1:]): Ts[a, b] += 1.0
        rs = Ts.sum(axis=1)
        h2s = 0.0
        for i in range(K):
            if rs[i] > 0:
                pi = Ts[i] / rs[i]
                h2s += (rs[i] / (n - 1)) * float(-np.sum(pi[pi > 0] * np.log2(pi[pi > 0])))
        dh2_iid.append(h1 - h2s)
        lz_iid.append(len(zlib.compress(bytes([65 + int(x) for x in sh]), level=9)) / float(n))

        # Markov-1 surrogate
        m1 = np.empty(n, dtype=np.int64)
        m1[0] = int(seq[0])
        u = rng.random(n - 1)
        for t_i in range(n - 1):
            m1[t_i + 1] = int(np.searchsorted(cdf_T[m1[t_i]], u[t_i]))
        lz_m1.append(len(zlib.compress(bytes([65 + int(x) for x in m1]), level=9)) / float(n))

    z_dh2 = float((dh2 - np.mean(dh2_iid)) / (np.std(dh2_iid) + 1e-12))
    # Higher LZ gain = more compressible than surrogate (surrogate_bytes - obs_bytes) / sd
    z_lz_iid = float((np.mean(lz_iid) - lz_raw) / (np.std(lz_iid) + 1e-12))
    z_lz_m1 = float((np.mean(lz_m1) - lz_raw) / (np.std(lz_m1) + 1e-12))
    lz_gain_iid_pct = float(100.0 * (np.mean(lz_iid) - lz_raw) / np.mean(lz_iid))
    lz_gain_m1_pct = float(100.0 * (np.mean(lz_m1) - lz_raw) / np.mean(lz_m1))

    return {
        "n": int(n), "K": int(K), "H1": round(h1, 4), "H2": round(h2, 4),
        "dH2": round(dh2, 4), "z_dH2_iid": round(z_dh2, 2),
        "lz_bpu": round(lz_raw, 4), "lz_gain_iid_pct": round(lz_gain_iid_pct, 2),
        "z_lz_iid": round(z_lz_iid, 2), "lz_gain_m1_pct": round(lz_gain_m1_pct, 2),
        "z_lz_m1": round(z_lz_m1, 2),
        "zipf_alpha": round(zipf_alpha, 3), "zipf_r2": round(zipf_r2, 3),
        "heaps_beta": round(heaps_beta, 3),
    }

# ---------------- Menzerath-Altmann & Mechanistic Lung-Exhaustion vs Anticipatory Referee ----------------

def build_pause_bouts(units, tau_gap):
    """Group units into unconstrained pause-delimited bouts (split when inter-unit gap > tau_gap)."""
    if len(units) < 2:
        return []
    bouts = [[units[0]]]
    gaps_between = []
    for u_prev, u_cur in zip(units[:-1], units[1:]):
        gap = u_cur["t_start"] - u_prev["t_end"]
        if gap > tau_gap:
            gaps_between.append(float(gap))
            bouts.append([u_cur])
        else:
            bouts[-1].append(u_cur)
    # Return list of dicts with pre_gap and post_gap
    out = []
    for i, b in enumerate(bouts):
        durs = [u["dur"] for u in b]
        out.append({
            "n": len(b),
            "durs": durs,
            "mean_d": float(np.mean(durs)),
            "first_d": float(durs[0]),
            "last_d": float(durs[-1]),
            "total_d": float(np.sum(durs)),
            "pre_gap": gaps_between[i - 1] if i > 0 else None,
            "post_gap": gaps_between[i] if i < len(gaps_between) else None,
        })
    return out

def eval_menzerath_within_session(sess_units_dict, tau_gap=0.8, mode="pause", win_s=10.0, drop_zero_gap_bouts=False, n_perm=500, seed=20260710):
    """Evaluate Menzerath-Altmann law with strict within-session duration permutation, optional zero-gap drop, and per-session Wilcoxon."""
    def get_pairs(u_list, durs_override=None):
        if mode == "fixed_window":
            if not u_list: return [], []
            t_max = max(u["t_end"] for u in u_list)
            ns, mds = [], []
            for w0 in np.arange(0.0, t_max, win_s):
                idx = [i for i, u in enumerate(u_list) if w0 <= u["t_mid"] < w0 + win_s]
                if len(idx) >= 2:
                    ds = [durs_override[i] if durs_override is not None else u_list[i]["dur"] for i in idx]
                    ns.append(len(idx)); mds.append(float(np.mean(ds)))
            return ns, mds
        else:
            if len(u_list) < 2: return [], []
            bouts = [[0]]
            for i in range(1, len(u_list)):
                if (u_list[i]["t_start"] - u_list[i - 1]["t_end"]) > tau_gap:
                    bouts.append([i])
                else:
                    bouts[-1].append(i)
            ns, mds = [], []
            for b in bouts:
                if len(b) < 2: continue
                if drop_zero_gap_bouts:
                    has_zg = any((u_list[b[m]]["t_start"] - u_list[b[m - 1]]["t_end"]) < 0.05 for m in range(1, len(b)))
                    if has_zg: continue
                ds = [durs_override[i] if durs_override is not None else u_list[i]["dur"] for i in b]
                ns.append(len(b)); mds.append(float(np.mean(ds)))
            return ns, mds

    all_n, all_md = [], []
    per_sess_rhos = []
    sess_keys = sorted(sess_units_dict.keys())
    for k in sess_keys:
        ns, mds = get_pairs(sess_units_dict[k])
        all_n.extend(ns); all_md.extend(mds)
        if len(ns) >= 5 and len(set(ns)) >= 2:
            per_sess_rhos.append(float(stats.spearmanr(ns, mds).statistic))
    if len(all_n) < 10 or len(set(all_n)) < 2:
        return None
    rho_obs = float(stats.spearmanr(all_n, all_md).statistic)
    b_obs = float(stats.linregress(np.log(all_n), np.log(all_md)).slope)

    rng = np.random.default_rng(seed)
    null_rhos = []
    for _ in range(n_perm):
        pn, pmd = [], []
        for k in sess_keys:
            ul = sess_units_dict[k]
            if len(ul) < 2: continue
            d_perm = rng.permutation([u["dur"] for u in ul])
            ns, mds = get_pairs(ul, durs_override=d_perm)
            pn.extend(ns); pmd.extend(mds)
        null_rhos.append(float(stats.spearmanr(pn, pmd).statistic))
    null_rhos = np.array(null_rhos)
    z_ws = float((rho_obs - np.mean(null_rhos)) / (np.std(null_rhos) + 1e-12))
    p_ws = float((np.sum(null_rhos <= rho_obs) + 1.0) / (n_perm + 1.0))

    n_neg = sum(1 for r in per_sess_rhos if r < 0)
    if len(per_sess_rhos) >= 5:
        wilc_p = float(stats.wilcoxon(per_sess_rhos, alternative="less").pvalue)
    else:
        wilc_p = None
    return {
        "N_bouts": int(len(all_n)), "rho": round(rho_obs, 4), "null_mu": round(float(np.mean(null_rhos)), 4),
        "b": round(b_obs, 4), "z_ws": round(z_ws, 2), "p_ws": round(p_ws, 4),
        "n_sess_neg": f"{n_neg}/{len(per_sess_rhos)}",
        "med_sess_rho": round(float(np.median(per_sess_rhos)), 4) if per_sess_rhos else None,
        "wilcoxon_p": round(wilc_p, 5) if wilc_p is not None else None,
    }

def eval_mechanistic_lung_vs_anticipatory(sess_units_dict, tau_gap=0.8, n_perm=500, seed=20260720):
    """
    Mechanistic disentanglement of Menzerath-Altmann (solves 9efd Open Problem #3):
      1. First-unit anticipatory test: rho(bout_len n, first_unit_dur d_1) vs within-session duration perm.
      2. Intra-bout positional decay: rho(norm_pos u_k, d_k / mean_d_bout) on bouts n >= 3 vs within-bout order perm.
      3. Respiratory recovery asymmetry: rho(total_bout_dur D, post_gap) vs rho(total_bout_dur D, pre_gap) vs within-session perm.
    """
    sess_bouts = {k: build_pause_bouts(v, tau_gap) for k, v in sorted(sess_units_dict.items())}
    # 1. First-unit compression (n >= 2)
    ns_f, d1s = [], []
    for k, bs in sess_bouts.items():
        for b in bs:
            if b["n"] >= 2:
                ns_f.append(b["n"]); d1s.append(b["first_d"])
    rho_d1 = float(stats.spearmanr(ns_f, d1s).statistic) if len(ns_f) >= 10 else float("nan")

    # 2. Intra-bout positional decay (n >= 3)
    pos_all, rel_d_all = [], []
    bouts_ge3 = []
    for k, bs in sess_bouts.items():
        for b in bs:
            if b["n"] >= 3:
                bouts_ge3.append(b["durs"])
                md = b["mean_d"]
                for idx_i, d in enumerate(b["durs"]):
                    pos_all.append(idx_i / (b["n"] - 1.0))
                    rel_d_all.append(d / md)
    rho_pos = float(stats.spearmanr(pos_all, rel_d_all).statistic) if len(pos_all) >= 15 else float("nan")

    # 3. Post-bout vs Pre-bout silence recovery (all bouts n >= 1 with defined gap)
    D_post, g_post, D_pre, g_pre = [], [], [], []
    for k, bs in sess_bouts.items():
        for b in bs:
            if b["post_gap"] is not None:
                D_post.append(b["total_d"]); g_post.append(b["post_gap"])
            if b["pre_gap"] is not None:
                D_pre.append(b["total_d"]); g_pre.append(b["pre_gap"])
    rho_post = float(stats.spearmanr(D_post, g_post).statistic) if len(D_post) >= 15 else float("nan")
    rho_pre = float(stats.spearmanr(D_pre, g_pre).statistic) if len(D_pre) >= 15 else float("nan")

    rng = np.random.default_rng(seed)
    null_d1, null_pos, null_post, null_pre = [], [], [], []
    for _ in range(n_perm):
        # Null 1: permute durations within each session, keep bout boundaries
        pn1, pd1 = [], []
        for k, ul in sorted(sess_units_dict.items()):
            bs = sess_bouts[k]
            all_d = [u["dur"] for u in ul]
            if len(all_d) < 2: continue
            dp = rng.permutation(all_d)
            cur = 0
            for b in bs:
                seg = dp[cur:cur + b["n"]]; cur += b["n"]
                if b["n"] >= 2:
                    pn1.append(b["n"]); pd1.append(float(seg[0]))
        null_d1.append(float(stats.spearmanr(pn1, pd1).statistic))

        # Null 2: permute unit order WITHIN each bout (n >= 3)
        p_pos, p_rel = [], []
        for durs in bouts_ge3:
            dp = rng.permutation(durs)
            md = float(np.mean(dp))
            n_b = len(dp)
            for idx_i, d in enumerate(dp):
                p_pos.append(idx_i / (n_b - 1.0)); p_rel.append(d / md)
        null_pos.append(float(stats.spearmanr(p_pos, p_rel).statistic))

        # Null 3: permute gap assignment within each session
        pDp, pgp, pDpr, pgpr = [], [], [], []
        for k, bs in sess_bouts.items():
            post_pairs = [(b["total_d"], b["post_gap"]) for b in bs if b["post_gap"] is not None]
            if len(post_pairs) >= 2:
                Ds = [x[0] for x in post_pairs]; gs = rng.permutation([x[1] for x in post_pairs])
                pDp.extend(Ds); pgp.extend(gs)
            pre_pairs = [(b["total_d"], b["pre_gap"]) for b in bs if b["pre_gap"] is not None]
            if len(pre_pairs) >= 2:
                Ds = [x[0] for x in pre_pairs]; gs = rng.permutation([x[1] for x in pre_pairs])
                pDpr.extend(Ds); pgpr.extend(gs)
        null_post.append(float(stats.spearmanr(pDp, pgp).statistic))
        null_pre.append(float(stats.spearmanr(pDpr, pgpr).statistic))

    def z_p(obs, arr, alt="less"):
        arr = np.array(arr)
        z = float((obs - np.mean(arr)) / (np.std(arr) + 1e-12))
        if alt == "less":
            p = float((np.sum(arr <= obs) + 1.0) / (len(arr) + 1.0))
        elif alt == "greater":
            p = float((np.sum(arr >= obs) + 1.0) / (len(arr) + 1.0))
        else:
            p = float((np.sum(np.abs(arr - np.mean(arr)) >= abs(obs - np.mean(arr))) + 1.0) / (len(arr) + 1.0))
        return round(z, 2), round(p, 4)

    z_d1, p_d1 = z_p(rho_d1, null_d1, "less")
    z_pos, p_pos = z_p(rho_pos, null_pos, "two")
    z_post, p_post = z_p(rho_post, null_post, "greater")
    z_pre, p_pre = z_p(rho_pre, null_pre, "greater")

    return {
        "N_bouts_ge2": len(ns_f), "N_bouts_ge3": len(bouts_ge3), "N_gaps": len(D_post),
        "first_unit_rho": round(rho_d1, 4), "first_unit_z": z_d1, "first_unit_p": p_d1,
        "pos_decay_rho": round(rho_pos, 4), "pos_decay_z": z_pos, "pos_decay_p_2s": p_pos,
        "post_gap_rho": round(rho_post, 4), "post_gap_z": z_post, "post_gap_p": p_post,
        "pre_gap_rho": round(rho_pre, 4), "pre_gap_z": z_pre, "pre_gap_p": p_pre,
    }

# ---------------- Deterministic Synthetic Controls ----------------

def synth_audio_stream(mode, dur_s=180.0, seed=20260750):
    """Synthesize realistic underwater tonal FM syllables at 8 kHz (iid / markov1 / hier_song)."""
    rng = np.random.default_rng(seed)
    n_samp = int(round(dur_s * FS_TARGET))
    # Pink-ish ocean ambient noise floor
    white = rng.standard_normal(n_samp)
    sos_bg = signal.butter(2, [100.0, 2500.0], btype="bandpass", fs=FS_TARGET, output="sos")
    x = 0.015 * signal.sosfiltfilt(sos_bg, white)

    # 8 distinct harmonic-FM prototypes (f0, f1, dur)
    protos = [
        (320, 480, 0.72), (620, 440, 0.58), (850, 1150, 0.65), (1200, 900, 0.52),
        (420, 420, 0.85), (720, 1020, 0.48), (980, 680, 0.78), (520, 760, 0.60),
    ]
    # Transition matrix for markov1 (strong bout persistence)
    T = np.full((8, 8), 0.035)
    for i in range(8):
        T[i, i] = 0.55
        T[i, (i + 1) % 8] = 0.205
    T /= T.sum(axis=1, keepdims=True)
    cdf_T = np.cumsum(T, axis=1); cdf_T[:, -1] = 1.0

    # Hierarchical 3-theme 6-unit phrases
    themes = [[0, 1, 2, 1, 0, 3], [4, 5, 6, 5, 4, 7], [2, 6, 3, 7, 1, 5]]

    t_cur = 0.5
    state = 0
    step = 0
    while t_cur < dur_s - 2.0:
        if mode == "iid":
            state = int(rng.integers(0, 8))
        elif mode == "markov1":
            state = int(np.searchsorted(cdf_T[state], rng.random()))
        elif mode == "hier_song":
            th = themes[(step // 30) % 3]
            state = th[step % 6]
            if rng.random() < 0.04:
                state = int(rng.integers(0, 8))
        f0, f1, base_d = protos[state]
        d = max(0.32, float(base_d * rng.uniform(0.88, 1.12)))
        ns = int(round(d * FS_TARGET))
        i0 = int(round(t_cur * FS_TARGET))
        if i0 + ns >= n_samp:
            break
        tt = np.arange(ns) / FS_TARGET
        freq = np.linspace(f0, f1, ns) * rng.uniform(0.96, 1.04)
        phase = 2.0 * math.pi * np.cumsum(freq) / FS_TARGET
        env = np.sin(math.pi * np.arange(ns) / ns) ** 1.5
        sig = env * (0.28 * np.sin(phase) + 0.12 * np.sin(2.0 * phase) + 0.05 * np.sin(3.0 * phase))
        x[i0:i0 + ns] += sig
        gap = float(rng.exponential(0.55) + 0.18)
        t_cur += d + gap
        step += 1
    return x

def synth_mechanistic_bouts(mode, real_durs, n_sess=12, bouts_per_sess=25, seed=20260760):
    """Synthetic mechanistic controls for Menzerath-Altmann & lung-exhaustion vs anticipatory compression."""
    rng = np.random.default_rng(seed)
    out = {}
    for s in range(n_sess):
        units = []
        t = 0.0
        for _ in range(bouts_per_sess):
            n = int(min(12, rng.geometric(0.32)))
            durs_b = []
            if mode == "iid_null":
                durs_b = list(rng.choice(real_durs, size=n, replace=True))
                post_gap = float(1.5 + rng.exponential(1.2))
            elif mode == "anticipatory":
                scale = n ** (-0.28)
                durs_b = [max(0.30, float(d * scale)) for d in rng.choice(real_durs, size=n, replace=True)]
                post_gap = float(1.5 + rng.exponential(1.2))
            elif mode == "lung_exhaust":
                # First unit unaffected by n; later units decay with cumulative duration; post_gap tracks total_d
                cum = 0.0
                for k in range(n):
                    base = float(rng.choice(real_durs))
                    d = max(0.30, base * math.exp(-0.14 * cum))
                    durs_b.append(d); cum += d
                post_gap = float(1.2 + 0.45 * sum(durs_b) + rng.exponential(0.5))
            elif mode == "trap5_fixed10s":
                # Pack i.i.d. durations into fixed 10s windows
                pass
            for k, d in enumerate(durs_b):
                units.append({"t_start": t, "t_end": t + d, "t_mid": t + 0.5 * d, "dur": float(d)})
                t += d + (0.25 if k < n - 1 else post_gap)
        if mode == "trap5_fixed10s":
            units = []
            for w in range(bouts_per_sess):
                t0 = w * 10.0; tc = t0 + 0.1
                while tc < t0 + 9.2:
                    d = float(rng.choice(real_durs))
                    if tc + d > t0 + 9.8: break
                    units.append({"t_start": tc, "t_end": tc + d, "t_mid": tc + 0.5 * d, "dur": d})
                    tc += d + float(rng.uniform(0.15, 0.70))
        out[f"SYN_{s:02d}"] = units
    return out

# ---------------- Main Analysis Pipeline ----------------

def run_all(data_dir, out_dir, do_download):
    os.makedirs(out_dir, exist_ok=True)
    if do_download:
        total_dl = download_data(data_dir)
    else:
        total_dl = sum(os.path.getsize(os.path.join(data_dir, f)) for f in os.listdir(data_dir) if f.endswith('.flac.part') or f.endswith('_meta.json'))

    print("\n=== STEP 1: Decode, Verify CRC-8/16, Audit Metadata & Extract Features ===", flush=True)
    records = {}
    audio_8k = {}
    units_std = {}      # max_dur=2.5s
    units_nosplit = {}  # max_dur=10.0s ablation
    meta_audit = {}

    for item in MANIFEST:
        # Audit NOAA metadata JSON
        mpath = os.path.join(data_dir, item["deployment"] + "_meta.json")
        if os.path.exists(mpath) and item["deployment"] not in meta_audit:
            with open(mpath, "r", encoding="utf-8") as f:
                mj = json.load(f)
            qd = mj.get("QUALITY_DETAILS") or mj.get("DATA_QUALITY") or {}
            if isinstance(qd, dict) and "quality_details" in qd:
                q_summary = [(x.get("quality"), x.get("low_freq"), x.get("high_freq")) for x in qd["quality_details"]]
            else:
                q_summary = str(qd)[:140]
            dep_d = mj.get("DEPLOYMENT", {})
            meta_audit[item["deployment"]] = {
                "instrument": f"{mj.get('INSTRUMENT_TYPE', mj.get('INSTRUMENT_NAME'))} #{mj.get('INSTRUMENT_ID')}",
                "quality": q_summary,
                "lat": dep_d.get("DEPLOY_LAT") or mj.get("DEPLOY_LAT") or item["lat"],
                "lon": dep_d.get("DEPLOY_LON") or mj.get("DEPLOY_LON") or item["lon"],
                "depth": dep_d.get("AUDIO_START_DEPTH") or mj.get("SENSOR_DEPTH") or mj.get("BOTTOM_DEPTH") or item["depth_m"],
            }

        fpath = os.path.join(data_dir, item["id"] + ".flac.part")
        x, fs, dec_info = decode_flac_segment(fpath, item)
        x8 = preprocess_to_8k(x, fs)
        audio_8k[item["id"]] = x8

        u_std, seg_meta = segment_and_extract(x8, max_dur=2.5)
        u_nos, _ = segment_and_extract(x8, max_dur=10.0)
        units_std[item["id"]] = u_std
        units_nosplit[item["id"]] = u_nos

        u1b = [u for u in u_std if u["pass_1b"]]
        u1bp = [u for u in u_std if u["pass_1bp"]]
        records[item["id"]] = {
            **item, **dec_info, **seg_meta,
            "n_1a": len(u_std), "n_1b": len(u1b), "n_1bp": len(u1bp),
            "ret_1b_pct": round(100.0 * len(u1b) / max(len(u_std), 1), 1),
            "ret_1bp_pct": round(100.0 * len(u1bp) / max(len(u_std), 1), 1),
            "rate_1bp_pm": round(len(u1bp) / (item["trim_s"] / 60.0), 1),
            "med_dur_1bp": round(float(np.median([u["dur"] for u in u1bp])), 3) if u1bp else None,
            "med_fc_1bp": round(float(np.median([u["f_cent"] for u in u1bp])), 1) if u1bp else None,
            "med_flat_1a": round(float(np.median([u["flatness"] for u in u_std])), 3) if u_std else None,
            "med_snr_1bp": round(float(np.median([u["tonal_snr"] for u in u1bp])), 2) if u1bp else None,
        }
        r = records[item["id"]]
        print(f"  {r['id']:16s} | {r['province']:15s} | off={r['start_offset_s']:7.1f}s fr={r['crc_verified_frames']:4d} | Hch={r['h_chorus_db']:+5.2f}dB | S1a={r['n_1a']:3d} S1b={r['n_1b']:3d} S1b+={r['n_1bp']:3d} ({r['ret_1bp_pct']:5.1f}%) | fc={str(r['med_fc_1bp']):>6s}Hz d={str(r['med_dur_1bp']):>5s}s", flush=True)

    song_ids = [item["id"] for item in MANIFEST if item["category"] == "song"]
    amb_ids = [item["id"] for item in MANIFEST if item["category"] == "ambient"]

    # ---------------- EXPERIMENT 1: Cross-Ocean & Trans-Pacific Divergence + Cross-Compression ----------------
    print("\n=== EXPERIMENT 1: Cross-Ocean & Trans-Pacific Divergence (SNR-Free 13D/4D & Cross-Compression) ===", flush=True)
    # Build pooled Stage-1b+ and Stage-1a unit matrices for songs
    def run_exp1_stage(stage_name):
        sess_u = {}
        for sid in song_ids:
            if stage_name == "Stage-1b+":
                sess_u[sid] = [u for u in units_std[sid] if u["pass_1bp"]]
            elif stage_name == "Stage-1b_045":
                sess_u[sid] = [u for u in units_std[sid] if u["pass_1b"]]
            else:
                sess_u[sid] = units_std[sid]

        n_s = len(song_ids)
        # Fit scalers & K=8 codebooks on pooled units
        X13 = np.vstack([np.array([u["feat13_noSNR"] for u in sess_u[s]]) for s in song_ids])
        X4 = np.vstack([np.array([u["feat4_noSNR"] for u in sess_u[s]]) for s in song_ids])
        X14 = np.vstack([np.array([u["feat14"] for u in sess_u[s]]) for s in song_ids])
        sc13 = StandardScaler().fit(X13)
        sc4 = StandardScaler().fit(X4)
        sc14 = StandardScaler().fit(X14)
        km13 = KMeans(n_clusters=8, n_init=30, random_state=20260701).fit(sc13.transform(X13))
        km4 = KMeans(n_clusters=8, n_init=30, random_state=20260701).fit(sc4.transform(X4))
        km14 = KMeans(n_clusters=8, n_init=30, random_state=20260701).fit(sc14.transform(X14))

        Z13 = {s: sc13.transform(np.array([u["feat13_noSNR"] for u in sess_u[s]])) for s in song_ids}
        Z4 = {s: sc4.transform(np.array([u["feat4_noSNR"] for u in sess_u[s]])) for s in song_ids}
        Z14 = {s: sc14.transform(np.array([u["feat14"] for u in sess_u[s]])) for s in song_ids}
        L13 = {s: km13.predict(Z13[s]) for s in song_ids}
        L4 = {s: km4.predict(Z4[s]) for s in song_ids}
        L14 = {s: km14.predict(Z14[s]) for s in song_ids}

        def hist_p(lbls, K=8):
            c = np.bincount(lbls, minlength=K).astype(np.float64)
            return c / max(c.sum(), 1.0)

        def bi_p(lbls, K=8):
            M = np.zeros((K, K), dtype=np.float64)
            for a, b in zip(lbls[:-1], lbls[1:]): M[a, b] += 1.0
            return M.ravel() / max(M.sum(), 1.0)

        P13 = {s: hist_p(L13[s]) for s in song_ids}
        P4 = {s: hist_p(L4[s]) for s in song_ids}
        P14 = {s: hist_p(L14[s]) for s in song_ids}
        B13 = {s: bi_p(L13[s]) for s in song_ids}

        D = {k: np.zeros((n_s, n_s)) for k in [
            "jsd13", "jsd4", "jsd14", "bi13", "ed13", "ed4", "ed14",
            "xent_m1", "xent_excess", "ncd_lz", "geo_km", "d_chorus", "d_depth", "diff_basin", "diff_prov"
        ]}
        for i, si in enumerate(song_ids):
            ri = records[si]
            self_ce_i = markov1_cross_entropy(L13[si], L13[si], 8)
            for j, sj in enumerate(song_ids):
                rj = records[sj]
                if i == j:
                    D["xent_m1"][i, j] = self_ce_i
                    continue
                D["jsd13"][i, j] = jsd_bits(P13[si], P13[sj])
                D["jsd4"][i, j] = jsd_bits(P4[si], P4[sj])
                D["jsd14"][i, j] = jsd_bits(P14[si], P14[sj])
                D["bi13"][i, j] = jsd_bits(B13[si], B13[sj])
                D["ed13"][i, j] = energy_distance(Z13[si], Z13[sj])
                D["ed4"][i, j] = energy_distance(Z4[si], Z4[sj])
                D["ed14"][i, j] = energy_distance(Z14[si], Z14[sj])
                ce_ij = markov1_cross_entropy(L13[si], L13[sj], 8)
                ce_ji = markov1_cross_entropy(L13[sj], L13[si], 8)
                self_ce_j = markov1_cross_entropy(L13[sj], L13[sj], 8)
                D["xent_m1"][i, j] = ce_ij
                D["xent_excess"][i, j] = 0.5 * ((ce_ij - self_ce_j) + (ce_ji - self_ce_i))
                D["ncd_lz"][i, j] = lz_ncd(L13[si], L13[sj])
                D["geo_km"][i, j] = haversine_km(ri["lat"], ri["lon"], rj["lat"], rj["lon"])
                D["d_chorus"][i, j] = abs(ri["h_chorus_db"] - rj["h_chorus_db"])
                D["d_depth"][i, j] = abs(ri["depth_m"] - rj["depth_m"])
                D["diff_basin"][i, j] = 0.0 if ri["basin"] == rj["basin"] else 1.0
                D["diff_prov"][i, j] = 0.0 if ri["province"] == rj["province"] else 1.0

        # Scale stratification of all 91 unique pairs
        scales = {
            "1_Within_Subregion(<300km)": [],
            "2_Within_Archipelago(900-1300km)": [],
            "3_Within_EastPac_Corridor(300-1800km)": [],
            "4_TransPacific(3800-4800km)": [],
            "5_CrossOcean_Pac_vs_Atl(7600-8800km)": [],
        }
        for i in range(n_s):
            for j in range(i + 1, n_s):
                ri, rj = records[song_ids[i]], records[song_ids[j]]
                g = D["geo_km"][i, j]
                if ri["basin"] != rj["basin"]:
                    cat = "5_CrossOcean_Pac_vs_Atl(7600-8800km)"
                elif ri["province"] != rj["province"]:
                    cat = "4_TransPacific(3800-4800km)"
                elif g < 350.0:
                    cat = "1_Within_Subregion(<300km)"
                elif ri["province"] == "Central_Pacific":
                    cat = "2_Within_Archipelago(900-1300km)"
                else:
                    cat = "3_Within_EastPac_Corridor(300-1800km)"
                scales[cat].append((i, j))

        scale_summary = {}
        for cname, pairs in scales.items():
            if not pairs: continue
            scale_summary[cname] = {
                "n_pairs": len(pairs),
                "mean_km": round(float(np.mean([D["geo_km"][i, j] for i, j in pairs])), 0),
                "jsd13": round(float(np.mean([D["jsd13"][i, j] for i, j in pairs])), 4),
                "jsd4": round(float(np.mean([D["jsd4"][i, j] for i, j in pairs])), 4),
                "ed13": round(float(np.mean([D["ed13"][i, j] for i, j in pairs])), 4),
                "ed4": round(float(np.mean([D["ed4"][i, j] for i, j in pairs])), 4),
                "bi13": round(float(np.mean([D["bi13"][i, j] for i, j in pairs])), 4),
                "xent_excess": round(float(np.mean([D["xent_excess"][i, j] for i, j in pairs])), 4),
                "ncd_lz": round(float(np.mean([D["ncd_lz"][i, j] for i, j in pairs])), 4),
            }

        provs = [records[s]["province"] for s in song_ids]
        basins = [records[s]["basin"] for s in song_ids]
        # Note: JSD (base 2) IS squared Euclidean distance (d_JS^2); ED must be squared (ED^2)
        perm_res = {}
        for mname, Dmat, is_sq in [
            ("jsd13_noSNR", D["jsd13"], True),
            ("jsd4_noSNR", D["jsd4"], True),
            ("jsd14_withSNR", D["jsd14"], True),
            ("bi13_noSNR", D["bi13"], True),
            ("ed13_noSNR", D["ed13"], False),
            ("ed4_noSNR", D["ed4"], False),
        ]:
            D_sq = Dmat if is_sq else (Dmat ** 2)
            D_lin = np.sqrt(np.maximum(Dmat, 0.0)) if is_sq else Dmat
            # Also Pacific-only (Central vs Eastern Pacific, N=12)
            pac_idx = [i for i, s in enumerate(song_ids) if records[s]["basin"] == "North_Pacific"]
            pac_provs = [records[song_ids[i]]["province"] for i in pac_idx]
            perm_res[mname] = {
                "PERMANOVA_3Prov": permanova_oneway_psd(D_sq, provs),
                "PERMANOVA_2Basin": permanova_oneway_psd(D_sq, basins),
                "PERMANOVA_Cent_vs_EastPac": permanova_oneway_psd(D_sq[np.ix_(pac_idx, pac_idx)], pac_provs),
                "Mantel_Geo": mantel_test(D_lin, D["geo_km"]),
                "PartialMantel_Geo_ctrl_ChorusDepth": mantel_test(D_lin, D["geo_km"], [D["d_chorus"], D["d_depth"]]),
                "Mantel_Chorus": mantel_test(D_lin, D["d_chorus"]),
            }

        return {
            "scale_summary": scale_summary,
            "permanova_mantel": perm_res,
            "matrices": {k: D[k].tolist() for k in ["jsd13", "jsd4", "ed13", "ed4", "xent_excess", "ncd_lz", "geo_km"]},
            "scalers_km": (sc13, sc4, km13, km4, Z13, Z4, P13, P4, L13),
        }

    exp1_1bp = run_exp1_stage("Stage-1b+")
    exp1_1a = run_exp1_stage("Stage-1a")
    sc13, sc4, km13, km4, Z13_real, Z4_real, P13_real, P4_real, L13_real = exp1_1bp["scalers_km"]

    print("  [Stage-1b+ Scale Summary]:", flush=True)
    for k, v in exp1_1bp["scale_summary"].items():
        print(f"    {k:38s} | n={v['n_pairs']:2d} km={v['mean_km']:5.0f} | J13={v['jsd13']:.4f} J4={v['jsd4']:.4f} ED13={v['ed13']:.4f} ED4={v['ed4']:.4f} dH_M1={v['xent_excess']:+.3f}b NCD={v['ncd_lz']:.3f}", flush=True)
    print("  [Stage-1b+ PERMANOVA & Mantel]:", flush=True)
    for m, v in exp1_1bp["permanova_mantel"].items():
        print(f"    {m:14s} | 3Prov R2={v['PERMANOVA_3Prov']['R2']:.3f}(p={v['PERMANOVA_3Prov']['p']:.4f}) | CvsE R2={v['PERMANOVA_Cent_vs_EastPac']['R2']:.3f}(p={v['PERMANOVA_Cent_vs_EastPac']['p']:.4f}) | Geo r={v['Mantel_Geo']['r']:+.3f}(p={v['Mantel_Geo']['p']:.4f}) | Partial(ctrl Ch+D) r={v['PartialMantel_Geo_ctrl_ChorusDepth']['r']:+.3f}(p={v['PartialMantel_Geo_ctrl_ChorusDepth']['p']:.4f}) | Ch r={v['Mantel_Chorus']['r']:+.3f}", flush=True)

    # ---------------- EXPERIMENT 2: Causal Acoustic Superposition (Solo vs Chorus Audit!) ----------------
    print("\n=== EXPERIMENT 2: Causal Acoustic Superposition (Solo vs 2-Whale / 3-Whale Chorus Audit) ===", flush=True)
    # Pick 4 cleanest pure-solo real whale recordings (lowest H_chorus with >= 35 Stage-1b+ units)
    solo_cands = [s for s in song_ids if records[s]["n_1bp"] >= 35]
    solo_cands.sort(key=lambda s: records[s]["h_chorus_db"])
    solo_ids = solo_cands[:4]
    print("  Selected 4 pure-solo anchors:", [(s, records[s]["h_chorus_db"], records[s]["n_1bp"]) for s in solo_ids], flush=True)

    def rms_norm(x):
        return x / (np.sqrt(np.mean(x ** 2)) + 1e-12)

    solo_waves = {s: rms_norm(audio_8k[s]) for s in solo_ids}

    def analyze_mix(wave, ref_sid=None):
        u_all, sm = segment_and_extract(wave, max_dur=2.5)
        u_nos, _ = segment_and_extract(wave, max_dur=10.0)
        u1b = [u for u in u_all if u["pass_1b"]]
        u1bp = [u for u in u_all if u["pass_1bp"]]
        u1bp_nos = [u for u in u_nos if u["pass_1bp"]]
        if len(u1bp) < 15:
            return None
        z13 = sc13.transform(np.array([u["feat13_noSNR"] for u in u1bp]))
        z4 = sc4.transform(np.array([u["feat4_noSNR"] for u in u1bp]))
        l13 = km13.predict(z13); l4 = km4.predict(z4)
        p13 = np.bincount(l13, minlength=8).astype(np.float64); p13 /= p13.sum()
        p4 = np.bincount(l4, minlength=8).astype(np.float64); p4 /= p4.sum()
        info_s = seq_entropy_and_lz(l13, 8, n_surr=200, seed=20260730)
        out = {
            "h_chorus_db": round(sm["h_chorus_db"], 2),
            "n_1a": len(u_all), "n_1b": len(u1b), "n_1bp": len(u1bp),
            "ret_1b_pct": round(100.0 * len(u1b) / max(len(u_all), 1), 1),
            "ret_1bp_pct": round(100.0 * len(u1bp) / max(len(u_all), 1), 1),
            "med_flat_1a": round(float(np.median([u["flatness"] for u in u_all])), 3),
            "med_dur_1bp": round(float(np.median([u["dur"] for u in u1bp])), 3),
            "info": info_s,
        }
        if ref_sid is not None:
            out["drift_jsd13"] = round(jsd_bits(p13, P13_real[ref_sid]), 4)
            out["drift_jsd4"] = round(jsd_bits(p4, P4_real[ref_sid]), 4)
            out["drift_ed13"] = round(energy_distance(z13, Z13_real[ref_sid]), 4)
            out["drift_ed4"] = round(energy_distance(z4, Z4_real[ref_sid]), 4)
        return out, u1bp, u1bp_nos

    causal_groups = {
        "1_Solo_Original": [],
        "2_SelfShift_2Whale_0dB": [],
        "3_Cross_2Whale_-6dB": [],
        "4_Cross_2Whale_-3dB": [],
        "5_Cross_2Whale_0dB": [],
        "6_Cross_3Whale_0dB": [],
    }
    causal_u_pooled = {k: {} for k in causal_groups}
    causal_u_nosplit = {k: {} for k in causal_groups}

    # 1. Solo originals
    for s in solo_ids:
        res, u1bp, u1bp_nos = analyze_mix(solo_waves[s], ref_sid=s)
        res["id"] = s
        causal_groups["1_Solo_Original"].append(res)
        causal_u_pooled["1_Solo_Original"][s] = u1bp
        causal_u_nosplit["1_Solo_Original"][s] = u1bp_nos

    # 2. Same-whale self-shifted 2-whale chorus (SAME repertoire, pure chorus overlap -> Trap 7!)
    shift_samp = int(67.3 * FS_TARGET)
    for s in solo_ids:
        w_self = solo_waves[s] + np.roll(solo_waves[s], shift_samp)
        res, u1bp, u1bp_nos = analyze_mix(w_self, ref_sid=s)
        res["id"] = f"{s}_self2x"
        causal_groups["2_SelfShift_2Whale_0dB"].append(res)
        causal_u_pooled["2_SelfShift_2Whale_0dB"][res["id"]] = u1bp
        causal_u_nosplit["2_SelfShift_2Whale_0dB"][res["id"]] = u1bp_nos

    # 3-5. Cross-individual 2-whale mixes at -6 dB (0.5), -3 dB (0.707), 0 dB (1.0)
    for g_lbl, gain in [("3_Cross_2Whale_-6dB", 0.5), ("4_Cross_2Whale_-3dB", 0.7071), ("5_Cross_2Whale_0dB", 1.0)]:
        for s1, s2 in itertools.combinations(solo_ids, 2):
            w_mix = solo_waves[s1] + gain * solo_waves[s2]
            out_m = analyze_mix(w_mix, ref_sid=s1)
            if out_m:
                res, u1bp, u1bp_nos = out_m
                res["id"] = f"{s1}+{s2}"
                causal_groups[g_lbl].append(res)
                causal_u_pooled[g_lbl][res["id"]] = u1bp
                causal_u_nosplit[g_lbl][res["id"]] = u1bp_nos

    # 6. Cross-individual 3-whale equal mixes
    for s1, s2, s3 in itertools.combinations(solo_ids, 3):
        w_mix = solo_waves[s1] + solo_waves[s2] + solo_waves[s3]
        out_m = analyze_mix(w_mix, ref_sid=s1)
        if out_m:
            res, u1bp, u1bp_nos = out_m
            res["id"] = f"{s1}+{s2}+{s3}"
            causal_groups["6_Cross_3Whale_0dB"].append(res)
            causal_u_pooled["6_Cross_3Whale_0dB"][res["id"]] = u1bp
            causal_u_nosplit["6_Cross_3Whale_0dB"][res["id"]] = u1bp_nos

    # 7. Synthetic 2-whale i.i.d. audio superposition negative control
    syn_iid_a = rms_norm(synth_audio_stream("iid", 180.0, seed=20260751))
    syn_iid_b = rms_norm(synth_audio_stream("iid", 180.0, seed=20260752))
    syn_iid_c = rms_norm(synth_audio_stream("iid", 180.0, seed=20260753))
    syn_m1 = rms_norm(synth_audio_stream("markov1", 180.0, seed=20260754))
    syn_hier = rms_norm(synth_audio_stream("hier_song", 180.0, seed=20260755))

    syn_solo_u = {}
    syn_mix2_u = {}
    for idx_s, w in enumerate([syn_iid_a, syn_iid_b, syn_iid_c]):
        u_s, _ = segment_and_extract(w, max_dur=2.5)
        syn_solo_u[f"S{idx_s}"] = [u for u in u_s if u["pass_1bp"]]
    for idx_p, (wa, wb) in enumerate([(syn_iid_a, syn_iid_b), (syn_iid_a, syn_iid_c), (syn_iid_b, syn_iid_c)]):
        u_m, _ = segment_and_extract(wa + wb, max_dur=2.5)
        syn_mix2_u[f"M{idx_p}"] = [u for u in u_m if u["pass_1bp"]]
    syn_iid_solo_ma = eval_menzerath_within_session(syn_solo_u, tau_gap=0.8, n_perm=500, seed=20260740)
    syn_iid_mix2_ma = eval_menzerath_within_session(syn_mix2_u, tau_gap=0.8, n_perm=500, seed=20260741)

    causal_summary = {}
    for gname, rows in causal_groups.items():
        if not rows: continue
        ma_pool = eval_menzerath_within_session(causal_u_pooled[gname], tau_gap=0.8, n_perm=500, seed=20260745)
        ma_dropzg = eval_menzerath_within_session(causal_u_pooled[gname], tau_gap=0.8, drop_zero_gap_bouts=True, n_perm=500, seed=20260746)
        ma_nosplit = eval_menzerath_within_session(causal_u_nosplit[gname], tau_gap=0.8, n_perm=500, seed=20260747)
        causal_summary[gname] = {
            "n_mixes": len(rows),
            "mean_Hch": round(float(np.mean([r["h_chorus_db"] for r in rows])), 2),
            "mean_flat_1a": round(float(np.mean([r["med_flat_1a"] for r in rows])), 3),
            "mean_ret_1b_pct": round(float(np.mean([r["ret_1b_pct"] for r in rows])), 1),
            "mean_ret_1bp_pct": round(float(np.mean([r["ret_1bp_pct"] for r in rows])), 1),
            "mean_drift_jsd13": round(float(np.mean([r["drift_jsd13"] for r in rows])), 4),
            "mean_drift_jsd4": round(float(np.mean([r["drift_jsd4"] for r in rows])), 4),
            "mean_drift_ed13": round(float(np.mean([r["drift_ed13"] for r in rows])), 4),
            "mean_drift_ed4": round(float(np.mean([r["drift_ed4"] for r in rows])), 4),
            "mean_z_dH2": round(float(np.mean([r["info"]["z_dH2_iid"] for r in rows if r["info"]])), 2),
            "mean_lz_gain_iid_pct": round(float(np.mean([r["info"]["lz_gain_iid_pct"] for r in rows if r["info"]])), 2),
            "mean_z_lz_iid": round(float(np.mean([r["info"]["z_lz_iid"] for r in rows if r["info"]])), 2),
            "mean_zipf_alpha": round(float(np.mean([r["info"]["zipf_alpha"] for r in rows if r["info"]])), 3),
            "mean_heaps_beta": round(float(np.mean([r["info"]["heaps_beta"] for r in rows if r["info"]])), 3),
            "ma08_pooled": ma_pool,
            "ma08_drop_zg": ma_dropzg,
            "ma08_nosplit": ma_nosplit,
        }
        cs = causal_summary[gname]
        dz_z = cs["ma08_drop_zg"]["z_ws"] if cs["ma08_drop_zg"] else float("nan")
        ns_z = cs["ma08_nosplit"]["z_ws"] if cs["ma08_nosplit"] else float("nan")
        print(f"  {gname:24s} | Hch={cs['mean_Hch']:+5.2f} flat={cs['mean_flat_1a']:.3f} ret1b={cs['mean_ret_1b_pct']:4.1f}% ret1b+={cs['mean_ret_1bp_pct']:4.1f}% | driftJ13={cs['mean_drift_jsd13']:.4f} | zH2={cs['mean_z_dH2']:+5.2f} LZ%={cs['mean_lz_gain_iid_pct']:+5.2f} | MA08 z={cs['ma08_pooled']['z_ws']:+.2f} -> dropZG={dz_z:+.2f} nospl={ns_z:+.2f}", flush=True)
    print(f"  SYN_iid_audio solo MA08: {syn_iid_solo_ma}", flush=True)
    print(f"  SYN_iid_audio mix2 MA08: {syn_iid_mix2_ma}", flush=True)

    # ---------------- EXPERIMENT 3: Compression Laws, Zipf/Heaps/LZ & Lung-Exhaustion vs Anticipatory ----------------
    print("\n=== EXPERIMENT 3: Cross-Basin Compression Laws & Lung-Exhaustion vs Anticipatory Referee ===", flush=True)
    u1bp_all = {s: [u for u in units_std[s] if u["pass_1bp"]] for s in song_ids}
    u1bp_nosplit = {s: [u for u in units_nosplit[s] if u["pass_1bp"]] for s in song_ids}
    real_durs_pool = [u["dur"] for s in song_ids for u in u1bp_all[s]]

    # 3A. Menzerath-Altmann across thresholds, regimes, basins, and synthetic controls
    syn_trap5 = synth_mechanistic_bouts("trap5_fixed10s", real_durs_pool, seed=20260761)
    syn_null = synth_mechanistic_bouts("iid_null", real_durs_pool, seed=20260762)
    syn_antic = synth_mechanistic_bouts("anticipatory", real_durs_pool, seed=20260763)
    syn_lung = synth_mechanistic_bouts("lung_exhaust", real_durs_pool, seed=20260764)

    # Audit zero-gap (<0.05s) trough-split seams
    zg_split = sum(1 for s in song_ids for a, b in zip(u1bp_all[s][:-1], u1bp_all[s][1:]) if (b["t_start"] - a["t_end"]) < 0.05)
    tot_split = sum(max(0, len(u1bp_all[s]) - 1) for s in song_ids)
    zg_nospl = sum(1 for s in song_ids for a, b in zip(u1bp_nosplit[s][:-1], u1bp_nosplit[s][1:]) if (b["t_start"] - a["t_end"]) < 0.05)
    tot_nospl = sum(max(0, len(u1bp_nosplit[s]) - 1) for s in song_ids)
    zero_gap_audit = {
        "split_zero_gaps": zg_split, "split_total_gaps": tot_split, "split_zero_gap_pct": round(100.0 * zg_split / max(tot_split, 1), 1),
        "nosplit_zero_gaps": zg_nospl, "nosplit_total_gaps": tot_nospl, "nosplit_zero_gap_pct": round(100.0 * zg_nospl / max(tot_nospl, 1), 1),
    }

    ma_table = {
        "SYN_trap5_fixed10s": eval_menzerath_within_session(syn_trap5, mode="fixed_window", win_s=10.0, n_perm=500, seed=101),
        "SYN_pause_iid_null": eval_menzerath_within_session(syn_null, tau_gap=0.8, n_perm=500, seed=102),
        "SYN_anticipatory_pos": eval_menzerath_within_session(syn_antic, tau_gap=0.8, n_perm=500, seed=103),
        "SYN_lung_exhaust_pos": eval_menzerath_within_session(syn_lung, tau_gap=0.8, n_perm=500, seed=104),
        "REAL_all14_fixed10s_trap5": eval_menzerath_within_session(u1bp_all, mode="fixed_window", win_s=10.0, n_perm=500, seed=105),
        "REAL_all14_gap0.5": eval_menzerath_within_session(u1bp_all, tau_gap=0.5, n_perm=500, seed=106),
        "REAL_all14_gap0.5_DROP_ZG": eval_menzerath_within_session(u1bp_all, tau_gap=0.5, drop_zero_gap_bouts=True, n_perm=500, seed=117),
        "REAL_nosplit_gap0.5": eval_menzerath_within_session(u1bp_nosplit, tau_gap=0.5, n_perm=500, seed=118),
        "REAL_all14_gap0.8": eval_menzerath_within_session(u1bp_all, tau_gap=0.8, n_perm=500, seed=107),
        "REAL_all14_gap0.8_DROP_ZG": eval_menzerath_within_session(u1bp_all, tau_gap=0.8, drop_zero_gap_bouts=True, n_perm=500, seed=119),
        "REAL_nosplit_gap0.8": eval_menzerath_within_session(u1bp_nosplit, tau_gap=0.8, n_perm=500, seed=110),
        "REAL_all14_gap1.2": eval_menzerath_within_session(u1bp_all, tau_gap=1.2, n_perm=500, seed=108),
        "REAL_all14_gap1.2_DROP_ZG": eval_menzerath_within_session(u1bp_all, tau_gap=1.2, drop_zero_gap_bouts=True, n_perm=500, seed=120),
        "REAL_nosplit_gap1.2": eval_menzerath_within_session(u1bp_nosplit, tau_gap=1.2, n_perm=500, seed=111),
        "REAL_all14_gap1.6": eval_menzerath_within_session(u1bp_all, tau_gap=1.6, n_perm=500, seed=109),
        "REAL_CentralPac_gap0.5_nospl": eval_menzerath_within_session({s: u1bp_nosplit[s] for s in song_ids if records[s]["province"] == "Central_Pacific"}, tau_gap=0.5, n_perm=500, seed=112),
        "REAL_EasternPac_gap0.5_nospl": eval_menzerath_within_session({s: u1bp_nosplit[s] for s in song_ids if records[s]["province"] == "Eastern_Pacific"}, tau_gap=0.5, n_perm=500, seed=113),
        "REAL_CentralPac_gap0.8": eval_menzerath_within_session({s: u1bp_all[s] for s in song_ids if records[s]["province"] == "Central_Pacific"}, tau_gap=0.8, n_perm=500, seed=121),
        "REAL_EasternPac_gap0.8": eval_menzerath_within_session({s: u1bp_all[s] for s in song_ids if records[s]["province"] == "Eastern_Pacific"}, tau_gap=0.8, n_perm=500, seed=122),
        "REAL_LowChorus_Solo_gap0.8": eval_menzerath_within_session({s: u1bp_all[s] for s in song_ids if records[s]["h_chorus_db"] < 7.5}, tau_gap=0.8, n_perm=500, seed=115),
        "REAL_HighChorus_Breed_gap0.8": eval_menzerath_within_session({s: u1bp_all[s] for s in song_ids if records[s]["h_chorus_db"] >= 7.5}, tau_gap=0.8, n_perm=500, seed=116),
    }
    print("  [3A. Menzerath-Altmann Cross-Basin & Regime Audit]:", flush=True)
    for k, v in ma_table.items():
        if v:
            print(f"    {k:30s} | N={v['N_bouts']:3d} rho={v['rho']:+.4f} b={v['b']:+.4f} z_ws={v['z_ws']:+6.2f} p={v['p_ws']:.4f} neg={v['n_sess_neg']} wilc={v['wilcoxon_p']}", flush=True)

    # 3B. Mechanistic Disentanglement: Lung-Exhaustion vs Anticipatory Compression
    mech_table = {
        "SYN_pause_iid_null": eval_mechanistic_lung_vs_anticipatory(syn_null, tau_gap=0.8, n_perm=500, seed=201),
        "SYN_anticipatory_pos": eval_mechanistic_lung_vs_anticipatory(syn_antic, tau_gap=0.8, n_perm=500, seed=202),
        "SYN_lung_exhaust_pos": eval_mechanistic_lung_vs_anticipatory(syn_lung, tau_gap=0.8, n_perm=500, seed=203),
        "REAL_all14_gap0.5": eval_mechanistic_lung_vs_anticipatory(u1bp_all, tau_gap=0.5, n_perm=500, seed=209),
        "REAL_nosplit_gap0.5": eval_mechanistic_lung_vs_anticipatory(u1bp_nosplit, tau_gap=0.5, n_perm=500, seed=210),
        "REAL_all14_gap0.8": eval_mechanistic_lung_vs_anticipatory(u1bp_all, tau_gap=0.8, n_perm=500, seed=204),
        "REAL_all14_gap1.2": eval_mechanistic_lung_vs_anticipatory(u1bp_all, tau_gap=1.2, n_perm=500, seed=205),
        "REAL_nosplit_gap0.8": eval_mechanistic_lung_vs_anticipatory(u1bp_nosplit, tau_gap=0.8, n_perm=500, seed=206),
        "REAL_LowChorus_Solo_gap0.8": eval_mechanistic_lung_vs_anticipatory({s: u1bp_all[s] for s in song_ids if records[s]["h_chorus_db"] < 7.5}, tau_gap=0.8, n_perm=500, seed=207),
        "REAL_HighChorus_Breed_gap0.8": eval_mechanistic_lung_vs_anticipatory({s: u1bp_all[s] for s in song_ids if records[s]["h_chorus_db"] >= 7.5}, tau_gap=0.8, n_perm=500, seed=208),
    }
    print("  [3B. Mechanistic Lung-Exhaustion vs Anticipatory Compression]:", flush=True)
    for k, v in mech_table.items():
        print(f"    {k:30s} | d1_rho={v['first_unit_rho']:+.4f}(z={v['first_unit_z']:+5.2f},p={v['first_unit_p']:.4f}) | pos_rho={v['pos_decay_rho']:+.4f}(z={v['pos_decay_z']:+5.2f},p={v['pos_decay_p_2s']:.4f}) | post_g={v['post_gap_rho']:+.4f}(z={v['post_gap_z']:+5.2f},p={v['post_gap_p']:.4f}) | pre_g={v['pre_gap_rho']:+.4f}(z={v['pre_gap_z']:+5.2f},p={v['pre_gap_p']:.4f})", flush=True)

    # 3C. Zipf Brevity (duration-blind 12D_noSNR_nodur), Zipf Rank-Frequency, Heaps, & LZ77/Markov-1 Compressibility
    X12_nodur = np.vstack([np.array([u["feat12_noSNR_nodur"] for u in u1bp_all[s]]) for s in song_ids])
    durs_all14 = np.array([u["dur"] for s in song_ids for u in u1bp_all[s]])
    X12_sc = StandardScaler().fit_transform(X12_nodur)
    zipf_brev = {}
    rng_zb = np.random.default_rng(20260770)
    for K in [8, 12, 16]:
        lbls = KMeans(n_clusters=K, n_init=30, random_state=20260770).fit_predict(X12_sc)
        cnts = np.bincount(lbls, minlength=K)
        meds = np.array([np.median(durs_all14[lbls == k]) for k in range(K)])
        rho_c = float(stats.spearmanr(cnts, meds).statistic)
        null_r = []
        for _ in range(1000):
            dp = rng_zb.permutation(durs_all14)
            mp = np.array([np.median(dp[lbls == k]) for k in range(K)])
            null_r.append(float(stats.spearmanr(cnts, mp).statistic))
        p_2s = float((np.sum(np.abs(null_r) >= abs(rho_c)) + 1.0) / 1001.0)
        zipf_brev[f"K{K}"] = {"rho_cluster": round(rho_c, 4), "p_perm_2s": round(p_2s, 4)}
    print("  [3C. Zipf Brevity (12D_noSNR_nodur across 14 new sessions)]:", zipf_brev, flush=True)

    # Multi-K Zipf rank-frequency, Heaps, and LZ77/Markov-1 per session & synthetic audio controls
    X13_pool = np.vstack([np.array([u["feat13_noSNR"] for u in u1bp_all[s]]) for s in song_ids])
    sc13_p = StandardScaler().fit(X13_pool)
    km16 = KMeans(n_clusters=16, n_init=30, random_state=20260780).fit(sc13_p.transform(X13_pool))

    info_rows = []
    for s in song_ids:
        z = sc13_p.transform(np.array([u["feat13_noSNR"] for u in u1bp_all[s]]))
        l8 = km13.predict(sc13.transform(np.array([u["feat13_noSNR"] for u in u1bp_all[s]])))
        l16 = km16.predict(z)
        i8 = seq_entropy_and_lz(l8, 8, n_surr=300, seed=300)
        i16 = seq_entropy_and_lz(l16, 16, n_surr=300, seed=301)
        info_rows.append({
            "id": s, "province": records[s]["province"], "h_chorus_db": records[s]["h_chorus_db"],
            "K8": i8, "K16": i16,
        })
    # Also run synthetic audio streams through the exact same K=8 clustering
    for sname, swave in [("SYN_iid_audio", syn_iid_a), ("SYN_markov1_audio", syn_m1), ("SYN_hier_song_audio", syn_hier)]:
        us, sm = segment_and_extract(swave, max_dur=2.5)
        us1b = [u for u in us if u["pass_1bp"]]
        z_s = StandardScaler().fit_transform(np.array([u["feat13_noSNR"] for u in us1b]))
        l8_s = KMeans(n_clusters=8, n_init=20, random_state=302).fit_predict(z_s)
        i8_s = seq_entropy_and_lz(l8_s, 8, n_surr=300, seed=302)
        info_rows.append({"id": sname, "province": "Synthetic", "h_chorus_db": round(sm["h_chorus_db"], 2), "K8": i8_s, "K16": None})

    print("  [3C. Per-Session Information Compression (K=8)]:", flush=True)
    for r in info_rows:
        i8 = r["K8"]
        if i8:
            print(f"    {r['id']:20s} | Hch={r['h_chorus_db']:+5.2f} n={i8['n']:3d} | H1={i8['H1']:.2f} dH2={i8['dH2']:.2f}(z={i8['z_dH2_iid']:+5.2f}) | LZ={i8['lz_bpu']:.3f} g_iid={i8['lz_gain_iid_pct']:+5.1f}%(z={i8['z_lz_iid']:+5.2f}) g_m1={i8['lz_gain_m1_pct']:+5.1f}%(z={i8['z_lz_m1']:+5.2f}) | alpha={i8['zipf_alpha']:.2f}(R2={i8['zipf_r2']:.2f}) beta={i8['heaps_beta']:.2f}", flush=True)

    # Empirical correlation of H_chorus with LZ gain, dH2, and flatness across the 14 real sessions
    real_info = [r for r in info_rows if r["province"] != "Synthetic" and r["K8"] is not None]
    hchs = [r["h_chorus_db"] for r in real_info]
    emp_chorus_corrs = {
        "Hch_vs_flatness": dict(zip(["r", "p"], [round(float(x), 4) for x in stats.pearsonr(hchs, [records[r["id"]]["med_flat_1a"] for r in real_info])])),
        "Hch_vs_z_dH2": dict(zip(["r", "p"], [round(float(x), 4) for x in stats.pearsonr(hchs, [r["K8"]["z_dH2_iid"] for r in real_info])])),
        "Hch_vs_lz_gain_iid": dict(zip(["r", "p"], [round(float(x), 4) for x in stats.pearsonr(hchs, [r["K8"]["lz_gain_iid_pct"] for r in real_info])])),
        "Hch_vs_zipf_alpha": dict(zip(["r", "p"], [round(float(x), 4) for x in stats.pearsonr(hchs, [r["K8"]["zipf_alpha"] for r in real_info])])),
    }
    print("  [Empirical H_chorus Correlations across 14 Real Sessions]:", emp_chorus_corrs, flush=True)

    # ---------------- Save CSVs & JSON ----------------
    # Clean non-serializable scalers from exp1
    exp1_save = {
        "Stage-1b+": {k: v for k, v in exp1_1bp.items() if k != "scalers_km"},
        "Stage-1a": {k: v for k, v in exp1_1a.items() if k != "scalers_km"},
    }
    results = {
        "total_download_bytes": total_dl,
        "meta_audit": meta_audit,
        "records": records,
        "solo_anchors_exp2": solo_ids,
        "exp1_cross_ocean": exp1_save,
        "exp2_causal_chorus": {
            "summary": causal_summary,
            "syn_iid_solo_ma08": syn_iid_solo_ma,
            "syn_iid_mix2_ma08": syn_iid_mix2_ma,
        },
        "exp3_compression_laws": {
            "zero_gap_audit": zero_gap_audit,
            "menzerath_altmann": ma_table,
            "mechanistic_lung_vs_anticipatory": mech_table,
            "zipf_brevity_12D_nodur": zipf_brev,
            "info_compression_sessions": info_rows,
            "empirical_chorus_correlations": emp_chorus_corrs,
        },
    }
    with open(os.path.join(out_dir, "results_b1.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2, ensure_ascii=False)

    # CSV 1: Sessions & ambient controls
    with open(os.path.join(out_dir, "exp1_sessions_audit.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["id", "site", "province", "basin", "category", "date", "depth_m", "b_start", "bytes", "start_offset_s", "crc_frames", "sha256_16", "h_chorus_db", "n_1a", "n_1b", "n_1bp", "ret_1bp_pct", "med_dur_1bp", "med_fc_1bp", "med_flat_1a"])
        for item in MANIFEST:
            r = records[item["id"]]
            w.writerow([r["id"], r["site"], r["province"], r["basin"], r["category"], r["date"], r["depth_m"], r["b_start"], r["bytes"], r["start_offset_s"], r["crc_verified_frames"], r["sha256"][:16], round(r["h_chorus_db"], 2), r["n_1a"], r["n_1b"], r["n_1bp"], r["ret_1bp_pct"], r["med_dur_1bp"], r["med_fc_1bp"], r["med_flat_1a"]])

    # CSV 2: Cross-ocean scale summary
    with open(os.path.join(out_dir, "exp1_cross_ocean_scales.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["scale", "n_pairs", "mean_km", "jsd13_noSNR", "jsd4_noSNR", "ed13_noSNR", "ed4_noSNR", "bi13_noSNR", "xent_excess_bits", "ncd_lz"])
        for k, v in exp1_1bp["scale_summary"].items():
            w.writerow([k, v["n_pairs"], v["mean_km"], v["jsd13"], v["jsd4"], v["ed13"], v["ed4"], v["bi13"], v["xent_excess"], v["ncd_lz"]])

    # CSV 3: Causal chorus superposition (with Trap 8 dropZG & nosplit MA)
    with open(os.path.join(out_dir, "exp2_causal_chorus.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["condition", "n_mixes", "mean_Hch_dB", "mean_flat_1a", "ret_1b_pct", "ret_1bp_pct", "drift_jsd13", "drift_jsd4", "drift_ed13", "drift_ed4", "z_dH2_iid", "lz_gain_iid_pct", "zipf_alpha", "heaps_beta", "ma08_split_z", "ma08_dropzg_z", "ma08_nosplit_z"])
        for k, v in causal_summary.items():
            m = v["ma08_pooled"]
            mdz = v["ma08_drop_zg"]["z_ws"] if v["ma08_drop_zg"] else ""
            mns = v["ma08_nosplit"]["z_ws"] if v["ma08_nosplit"] else ""
            w.writerow([k, v["n_mixes"], v["mean_Hch"], v["mean_flat_1a"], v["mean_ret_1b_pct"], v["mean_ret_1bp_pct"], v["mean_drift_jsd13"], v["mean_drift_jsd4"], v["mean_drift_ed13"], v["mean_drift_ed4"], v["mean_z_dH2"], v["mean_lz_gain_iid_pct"], v["mean_zipf_alpha"], v["mean_heaps_beta"], m["z_ws"], mdz, mns])

    # CSV 4: Mechanistic Menzerath-Altmann & compression laws
    with open(os.path.join(out_dir, "exp3_mechanistic_laws.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["condition", "N_bouts_ge2", "N_bouts_ge3", "first_unit_rho", "first_unit_z", "first_unit_p", "pos_decay_rho", "pos_decay_z", "pos_decay_p_2s", "post_gap_rho", "post_gap_z", "post_gap_p", "pre_gap_rho", "pre_gap_z", "pre_gap_p"])
        for k, v in mech_table.items():
            w.writerow([k, v["N_bouts_ge2"], v["N_bouts_ge3"], v["first_unit_rho"], v["first_unit_z"], v["first_unit_p"], v["pos_decay_rho"], v["pos_decay_z"], v["pos_decay_p_2s"], v["post_gap_rho"], v["post_gap_z"], v["post_gap_p"], v["pre_gap_rho"], v["pre_gap_z"], v["pre_gap_p"]])

    # ---------------- Generate 3 Publication-Grade Figures ----------------
    plt.rcParams.update({"font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9})

    # Fig 1: Cross-Ocean 14x14 SNR-Free ED Heatmap, Geographic Scale Ladder, & Cross-Compression Transfer
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8), dpi=160)
    ed_mat = np.array(exp1_1bp["matrices"]["ed13"])
    im = axes[0].imshow(ed_mat, cmap="viridis", aspect="auto")
    short_lbls = [s.replace("_2020_", "_20_").replace("_2019_", "_19_") for s in song_ids]
    axes[0].set_xticks(range(len(song_ids))); axes[0].set_xticklabels(short_lbls, rotation=60, ha="right", fontsize=7)
    axes[0].set_yticks(range(len(song_ids))); axes[0].set_yticklabels(short_lbls, fontsize=7)
    axes[0].axhline(6.5, color="white", lw=1.4, ls="--"); axes[0].axvline(6.5, color="white", lw=1.4, ls="--")
    axes[0].axhline(11.5, color="#ff6b6b", lw=1.4, ls="--"); axes[0].axvline(11.5, color="#ff6b6b", lw=1.4, ls="--")
    axes[0].set_title("A. 14-Session 13D_noSNR Energy Distance\n(White: Cent|East Pac; Red: Pac|N.Atl)")
    plt.colorbar(im, ax=axes[0], fraction=0.046, pad=0.04)

    sc_keys = list(exp1_1bp["scale_summary"].keys())
    sc_short = ["Within\n<350km", "Archip.\n900-1230km", "EastPac\n350-1800km", "Trans-Pac\n3.8-4.8Mm", "Pac vs Atl\n7.6-8.8Mm"][:len(sc_keys)]
    x_pos = np.arange(len(sc_keys))
    axes[1].bar(x_pos - 0.18, [exp1_1bp["scale_summary"][k]["jsd13"] for k in sc_keys], width=0.35, label="13D_noSNR JSD (bit)", color="#2b6cb0")
    axes[1].bar(x_pos + 0.18, [exp1_1bp["scale_summary"][k]["jsd4"] for k in sc_keys], width=0.35, label="4D_noSNR Shape JSD", color="#ed8936")
    axes[1].set_xticks(x_pos); axes[1].set_xticklabels(sc_short, fontsize=8)
    axes[1].set_ylabel("Mean Pairwise JSD (bits)")
    axes[1].set_title("B. SNR-Free Acoustic Divergence\nAcross 5 Geographic Scales")
    axes[1].legend(frameon=False, fontsize=8)
    axes[1].grid(axis="y", alpha=0.3)

    axes[2].bar(x_pos - 0.18, [exp1_1bp["scale_summary"][k]["xent_excess"] for k in sc_keys], width=0.35, label="Markov-1 Excess Cost (bits/u)", color="#38a169")
    ax2_r = axes[2].twinx()
    ax2_r.plot(x_pos + 0.15, [exp1_1bp["scale_summary"][k]["ncd_lz"] for k in sc_keys], "o-", color="#c53030", lw=2, label="LZ77 NCD")
    axes[2].set_xticks(x_pos); axes[2].set_xticklabels(sc_short, fontsize=8)
    axes[2].set_ylabel("Excess Cross-Entropy (bits/unit)", color="#2f855a")
    ax2_r.set_ylabel("LZ77 Normalized Compression Dist.", color="#c53030")
    axes[2].set_title("C. Information-Theoretic\nCross-Compression Transfer Penalty")
    axes[2].grid(axis="y", alpha=0.3)
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "fig1_cross_ocean_divergence_transfer.png"), dpi=160)
    plt.close()

    # Fig 2: Causal Chorus Superposition Audit (Trap 7 Fake Divergence, Flatness Inflation, Compression & MA)
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6), dpi=160)
    cg_keys = list(causal_summary.keys())
    cg_lbls = ["1-Whale\nSolo", "Self-Shift\n2-Whale", "Cross 2W\n(-6 dB)", "Cross 2W\n(-3 dB)", "Cross 2W\n(0 dB)", "Cross 3W\n(0 dB)"]
    xp = np.arange(len(cg_keys))

    axes[0].bar(xp - 0.18, [causal_summary[k]["mean_drift_jsd13"] for k in cg_keys], width=0.35, label="13D_noSNR Fake JSD", color="#805ad5")
    axes[0].bar(xp + 0.18, [causal_summary[k]["mean_drift_jsd4"] for k in cg_keys], width=0.35, label="4D_noSNR Shape JSD", color="#d69e2e")
    if "4_TransPacific(3800-4800km)" in exp1_1bp["scale_summary"]:
        axes[0].axhline(exp1_1bp["scale_summary"]["4_TransPacific(3800-4800km)"]["jsd13"], color="#2b6cb0", ls="--", lw=1.3, label="Real Trans-Pacific JSD13")
    if "1_Within_Subregion(<300km)" in exp1_1bp["scale_summary"]:
        axes[0].axhline(exp1_1bp["scale_summary"]["1_Within_Subregion(<300km)"]["jsd13"], color="#718096", ls=":", lw=1.3, label="Real Within-Region JSD13")
    axes[0].set_xticks(xp); axes[0].set_xticklabels(cg_lbls, fontsize=7.5)
    axes[0].set_ylabel("JSD vs Original Solo (bits)")
    axes[0].set_title("A. Causal Chorus Superposition:\nFake Divergence ('Trap 7') vs Real Geography")
    axes[0].legend(frameon=False, fontsize=7)
    axes[0].grid(axis="y", alpha=0.3)

    axes[1].plot(xp, [causal_summary[k]["mean_ret_1b_pct"] for k in cg_keys], "s--", color="#e53e3e", lw=2, label="Fixed Stage-1b (<=0.45) Retention %")
    axes[1].plot(xp, [causal_summary[k]["mean_ret_1bp_pct"] for k in cg_keys], "o-", color="#2b6cb0", lw=2, label="Adaptive Stage-1b+ Retention %")
    ax1r = axes[1].twinx()
    ax1r.plot(xp, [causal_summary[k]["mean_flat_1a"] for k in cg_keys], "^:", color="#dd6b20", lw=1.8, label="Median Flatness (S1a)")
    axes[1].set_xticks(xp); axes[1].set_xticklabels(cg_lbls, fontsize=7.5)
    axes[1].set_ylabel("Unit Retention (%)")
    ax1r.set_ylabel("Median Spectral Flatness", color="#dd6b20")
    axes[1].set_title("B. Causal Reproduction of Chorus\nFlatness Inflation & Stage-1b+ Rescue")
    axes[1].legend(loc="lower left", frameon=False, fontsize=7.5)
    axes[1].grid(axis="y", alpha=0.3)

    axes[2].bar(xp - 0.25, [causal_summary[k]["mean_z_dH2"] for k in cg_keys], width=0.25, label="Markov-1 z(dH2)", color="#319795")
    axes[2].bar(xp, [causal_summary[k]["ma08_pooled"]["z_ws"] for k in cg_keys], width=0.25, label="MA (split 2.5s, Trap 8)", color="#e53e3e")
    axes[2].bar(xp + 0.25, [causal_summary[k]["ma08_nosplit"]["z_ws"] if causal_summary[k]["ma08_nosplit"] else 0 for k in cg_keys], width=0.25, label="MA (nosplit, clean)", color="#2b6cb0")
    axes[2].axhline(0, color="black", lw=0.8)
    axes[2].axhline(-1.96, color="#c53030", ls="--", lw=1.0, alpha=0.7)
    axes[2].axhline(1.96, color="#2f855a", ls="--", lw=1.0, alpha=0.7)
    axes[2].set_xticks(xp); axes[2].set_xticklabels(cg_lbls, fontsize=7.5)
    axes[2].set_ylabel("Standardized Effect (z-score)")
    axes[2].set_title("C. Chorus Sequence Scrambling &\nTrap 8 (Split vs NoSplit MA Inflation)")
    axes[2].legend(frameon=False, fontsize=7)
    axes[2].grid(axis="y", alpha=0.3)
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "fig2_causal_chorus_superposition.png"), dpi=160)
    plt.close()

    # Fig 3: Menzerath-Altmann Trap-8 Audit, Mechanistic Lung vs Anticipatory Referee, & Ambient Controls
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8), dpi=160)
    ma_plot_keys = [
        "SYN_trap5_fixed10s", "SYN_pause_iid_null", "SYN_anticipatory_pos",
        "REAL_all14_gap0.5", "REAL_all14_gap0.5_DROP_ZG", "REAL_nosplit_gap0.5",
        "REAL_all14_gap0.8", "REAL_all14_gap0.8_DROP_ZG", "REAL_nosplit_gap0.8",
        "REAL_all14_gap1.2", "REAL_nosplit_gap1.2",
    ]
    ma_plot_lbls = [
        "SYN Trap5 (10s)", "SYN Pause Null", "SYN Antic. Pos",
        "REAL 0.5s (split)", "REAL 0.5s (dropZG)", "REAL 0.5s (nospl)",
        "REAL 0.8s (split)", "REAL 0.8s (dropZG)", "REAL 0.8s (nospl)",
        "REAL 1.2s (split)", "REAL 1.2s (nospl)",
    ]
    ma_plot_keys = [k for k in ma_plot_keys if ma_table.get(k)]
    y_pos = np.arange(len(ma_plot_keys))
    z_vals = [ma_table[k]["z_ws"] for k in ma_plot_keys]
    colors_ma = ["#e53e3e" if "trap5" in k.lower() else ("#a0aec0" if "null" in k.lower() else ("#38a169" if "pos" in k.lower() else ("#dd6b20" if ("drop_zg" in k.lower() or "nosplit" in k.lower()) else "#2b6cb0"))) for k in ma_plot_keys]
    axes[0].barh(y_pos, z_vals, color=colors_ma)
    axes[0].axvline(-1.96, color="black", ls="--", lw=1.0)
    axes[0].axvline(0, color="black", lw=0.7)
    axes[0].set_yticks(y_pos); axes[0].set_yticklabels(ma_plot_lbls[:len(ma_plot_keys)], fontsize=7.5)
    axes[0].invert_yaxis()
    axes[0].set_xlabel("Within-Session Permutation z_ws")
    axes[0].set_title("A. Trap-8 Audit: Trough-Split vs\nDrop-ZeroGap & NoSplit Menzerath-Altmann")
    axes[0].grid(axis="x", alpha=0.3)

    m_keys = ["SYN_pause_iid_null", "SYN_anticipatory_pos", "SYN_lung_exhaust_pos", "REAL_all14_gap0.8", "REAL_nosplit_gap0.8", "REAL_LowChorus_Solo_gap0.8"]
    m_lbls = ["SYN IID\nNull", "SYN Antic.\nModel", "SYN Lung\nExhaust", "REAL All14\n(0.8s)", "REAL NoSpl\n(0.8s)", "REAL Solo\n(Hch<7.5)"]
    xm = np.arange(len(m_keys))
    axes[1].bar(xm - 0.25, [mech_table[k]["first_unit_z"] for k in m_keys], width=0.25, label="First-Unit z (Anticipatory <0)", color="#2b6cb0")
    axes[1].bar(xm, [mech_table[k]["pos_decay_z"] for k in m_keys], width=0.25, label="Intra-Bout Decay z (Exhaust <0)", color="#dd6b20")
    axes[1].bar(xm + 0.25, [mech_table[k]["post_gap_z"] for k in m_keys], width=0.25, label="Post-Gap Recovery z (Exhaust >0)", color="#38a169")
    axes[1].axhline(0, color="black", lw=0.8)
    axes[1].axhline(-1.96, color="#718096", ls="--", lw=0.9); axes[1].axhline(1.96, color="#718096", ls="--", lw=0.9)
    axes[1].set_xticks(xm); axes[1].set_xticklabels(m_lbls, fontsize=7.5)
    axes[1].set_ylabel("Permutation z-score")
    axes[1].set_title("B. Mechanistic Disentanglement:\nLung-Exhaustion vs Anticipatory Compression")
    axes[1].legend(frameon=False, fontsize=7)
    axes[1].grid(axis="y", alpha=0.3)

    # Panel C: Stage-1b+ Song vs 3-Basin Zero-Whale Ambient Controls + LZ77 Gain
    c_ids = song_ids + amb_ids
    c_rates = [records[s]["rate_1bp_pm"] for s in c_ids]
    c_cols = ["#2b6cb0" if records[s]["province"] == "Central_Pacific" and records[s]["category"] == "song"
              else ("#38a169" if records[s]["province"] == "Eastern_Pacific" and records[s]["category"] == "song"
                    else ("#805ad5" if records[s]["province"] == "North_Atlantic" and records[s]["category"] == "song" else "#e53e3e")) for s in c_ids]
    yc = np.arange(len(c_ids))
    axes[2].barh(yc, c_rates, color=c_cols)
    axes[2].set_yticks(yc); axes[2].set_yticklabels([s.replace("_2020_", "_20_").replace("_2019_", "_19_") for s in c_ids], fontsize=7)
    axes[2].invert_yaxis()
    axes[2].set_xlabel("Stage-1b+ Retained Units / min")
    axes[2].set_title("C. Stage-1b+ Audit Across 14 Songs\n& 3 Basin-Matched Zero-Whale Controls")
    axes[2].grid(axis="x", alpha=0.3)
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "fig3_mechanistic_compression_and_controls.png"), dpi=160)
    plt.close()

    print("\n[DONE] Saved results_b1.json, 4 CSVs, and 3 figures to:", out_dir, flush=True)

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default=".local-data")
    ap.add_argument("--out-dir", default=".local-data/out_b1")
    ap.add_argument("--download", action="store_true")
    args = ap.parse_args()
    run_all(args.data_dir, args.out_dir, args.download)
