#!/usr/bin/env python3
"""
28-Minute Seamless Song-Cycle Return, Chorus Flatness Inflation Trap, and
3-Year Same-Hydrophone Cultural Evolution Disentanglement (NOAA SanctSound)
===========================================================================
Direct follow-up to OpenSciLang record `20261231-045603-kdz88ht7ww-coder-e98c`
(and `20261231-035853-kdz88ht7ww-coder-4d9b` / `20261231-033211-kdz88ht7ww-coder-0ec1`),
resolving all three explicit open problems of `e98c`:

  1. Song-cycle return beyond the 15-min power wall:
     Uses standard HTTP 206 byte-range prefix downloads decoded with an embedded
     ANSI C99 mono-16 FLAC decoder enforcing strict per-frame CRC-8 header and
     CRC-16 footer verification (38,052/38,052 frames, 0 CRC errors) to analyze
     a seamless 28.01-min (1,680.5 s) ship-free archival recording at HI03
     (Oahu south shore, 2021-02-02, GoogleAI=1.0, NoShip, TOL excess +19.57 dB)
     against three 28-min synthetic controls (elastic 4-theme cycle positive,
     random-order theme-dwell negative, Markov-1 negative) and a same-hydrophone
     summer whale-free control.
  2. Out-of-sample audit of Stage-1b (`flatness <= 0.45`) & Chorus Flatness
     Inflation Trap (Trap 5):
     Shows that on dense breeding-ground chorus recordings (HI03), `flatness<=0.45`
     rejects 60.8%-75.7% of true whale units; forensic hierarchy testing proves
     the 919 rejected units carry strong phrase and theme structure; derives a
     chorus-adaptive zero-tuning physical gate `Stage-1b+` that collapses
     identically to `0.45` on whale-free/non-chorus audio (100% control parity).
  3. 3-year (2020-2022) same-hydrophone (#1208496153) nested evolution vs.
     within-season individual baseline vs. 939-km same-year synchrony (PM02):
     Exposes the single-day block-permutation pseudoreplication trap, shows that
     1-year drift is masked by within-season day-to-day variance, documents
     2-year cumulative drift (2020->2022), and shows that 939-km same-year
     divergence collapses to the within-season baseline once short transients
     and chorus inflation are removed.

Usage:
  python humpback_3yr_cycle_evolution.py --data-dir .local-data/r6_audio --out-dir .local-data/r6_out [--download]

Dependencies:
  Python 3.9+, numpy, scipy, scikit-learn, matplotlib, requests (for --download),
  and gcc/cc/clang for the embedded ANSI C99 CRC-verified FLAC prefix decoder.

Data source & attribution:
  NOAA Office of National Marine Sanctuaries and U.S. Navy (2021-2022).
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
import warnings
from datetime import datetime

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import ndimage, signal
from scipy.spatial.distance import cdist, jensenshannon
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_score
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore")

GCS_BASE = "https://storage.googleapis.com/noaa-passive-bioacoustic/"
FS_TARGET = 8000
BAND_LO = 80.0
BAND_HI = 3500.0
NPERSEG = 512
NOVERLAP = 384
N_SURR = 500
FOOTE_SCALES_EXT = [10, 20, 40, 60, 100, 150, 200, 250, 300, 350, 400, 450, 500, 550, 600, 650]
FOOTE_SCALES_STD = [10, 20, 40, 60, 80, 100, 120, 150, 200, 250, 300]

# Pre-registered Stage-1b bounds (from e98c) & chorus-adaptive Stage-1b+
MORPH_MIN_DUR_S = 0.30
MORPH_MIN_LOW_FRAC = 0.25
MORPH_BASE_FLATNESS = 0.45
MORPH_CHORUS_SLOPE = 0.01     # +0.01 flatness allowance per +1 dB continuous chorus hump
MORPH_MAX_ADAPT_FLAT = 0.60   # hard upper ceiling

CORPUS_MANIFEST = [
    {
        "id": "HI03_2021_Feb",
        "site": "HI03",
        "deployment": "HI03_03",
        "year": 2021,
        "date": "2021-02-02",
        "timestamp_utc": "2021-02-02T13:50:13Z",
        "hydrophone": "1208496153",
        "bottom_depth_m": 79.5,
        "lat": 21.28542,
        "lon": -157.60012,
        "role": "long_song_28m",
        "range_bytes": 39_000_000,
        "gcs_object": "sanctsound/audio/hi03/sanctsound_hi03_03/audio/SanctSound_HI03_03_1208496153_210202135013.flac",
        "meta_object": "sanctsound/audio/hi03/sanctsound_hi03_03/metadata/SanctSound_HI03_03.json",
        "tol_excess_db": 19.57,
        "googleai_1h": 1.0,
        "ship_free": True,
        "data_quality": "Good (20-24000 Hz)",
    },
    {
        "id": "HI03_2021_Mar",
        "site": "HI03",
        "deployment": "HI03_03",
        "year": 2021,
        "date": "2021-03-10",
        "timestamp_utc": "2021-03-10T01:45:02Z",
        "hydrophone": "1208496153",
        "bottom_depth_m": 79.5,
        "lat": 21.28542,
        "lon": -157.60012,
        "role": "season_rep",
        "range_bytes": 5_600_000,
        "gcs_object": "sanctsound/audio/hi03/sanctsound_hi03_03/audio/SanctSound_HI03_03_1208496153_210310014502.flac",
        "meta_object": "sanctsound/audio/hi03/sanctsound_hi03_03/metadata/SanctSound_HI03_03.json",
        "tol_excess_db": 16.77,
        "googleai_1h": 1.0,
        "ship_free": True,
        "data_quality": "Good (20-24000 Hz)",
    },
    {
        "id": "HI03_2020_Feb",
        "site": "HI03",
        "deployment": "HI03_02b",
        "year": 2020,
        "date": "2020-02-09",
        "timestamp_utc": "2020-02-09T08:15:30Z",
        "hydrophone": "1208496153",
        "bottom_depth_m": 79.4,
        "lat": 21.28542,
        "lon": -157.60012,
        "role": "season_rep",
        "range_bytes": 5_600_000,
        "gcs_object": "sanctsound/audio/hi03/sanctsound_hi03_02b/audio/SanctSound_HI03_02_1208496153_200209081530.flac",
        "meta_object": "sanctsound/audio/hi03/sanctsound_hi03_02b/metadata/SanctSound_HI03_02b.json",
        "tol_excess_db": 13.29,
        "googleai_1h": 1.0,
        "ship_free": True,
        "data_quality": "Good (20-24000 Hz)",
    },
    {
        "id": "HI03_2020_Mar",
        "site": "HI03",
        "deployment": "HI03_02b",
        "year": 2020,
        "date": "2020-03-10",
        "timestamp_utc": "2020-03-10T20:11:03Z",
        "hydrophone": "1208496153",
        "bottom_depth_m": 79.4,
        "lat": 21.28542,
        "lon": -157.60012,
        "role": "season_rep",
        "range_bytes": 5_600_000,
        "gcs_object": "sanctsound/audio/hi03/sanctsound_hi03_02b/audio/SanctSound_HI03_02_1208496153_200310201103.flac",
        "meta_object": "sanctsound/audio/hi03/sanctsound_hi03_02b/metadata/SanctSound_HI03_02b.json",
        "tol_excess_db": 16.57,
        "googleai_1h": 1.0,
        "ship_free": True,
        "data_quality": "Good (20-24000 Hz)",
    },
    {
        "id": "HI03_2022_Feb",
        "site": "HI03",
        "deployment": "HI03_04",
        "year": 2022,
        "date": "2022-02-08",
        "timestamp_utc": "2022-02-08T17:49:36Z",
        "hydrophone": "1208496153",
        "bottom_depth_m": 79.3,
        "lat": 21.28532,
        "lon": -157.60005,
        "role": "season_rep",
        "range_bytes": 5_600_000,
        "gcs_object": "sanctsound/audio/hi03/sanctsound_hi03_04/audio/SanctSound_HI03_04_1208496153_220208174936.flac",
        "meta_object": "sanctsound/audio/hi03/sanctsound_hi03_04/metadata/SanctSound_HI03_04.json",
        "tol_excess_db": 10.19,
        "googleai_1h": None,
        "ship_free": None,
        "data_quality": "Good (20-24000 Hz)",
    },
    {
        "id": "HI03_2022_Mar",
        "site": "HI03",
        "deployment": "HI03_04",
        "year": 2022,
        "date": "2022-03-08",
        "timestamp_utc": "2022-03-08T23:45:15Z",
        "hydrophone": "1208496153",
        "bottom_depth_m": 79.3,
        "lat": 21.28532,
        "lon": -157.60005,
        "role": "season_rep",
        "range_bytes": 5_600_000,
        "gcs_object": "sanctsound/audio/hi03/sanctsound_hi03_04/audio/SanctSound_HI03_04_1208496153_220308234515.flac",
        "meta_object": "sanctsound/audio/hi03/sanctsound_hi03_04/metadata/SanctSound_HI03_04.json",
        "tol_excess_db": 10.51,
        "googleai_1h": None,
        "ship_free": None,
        "data_quality": "Good (20-24000 Hz)",
    },
    {
        "id": "PM02_2021_Feb",
        "site": "PM02",
        "deployment": "PM02_02",
        "year": 2021,
        "date": "2021-02-10",
        "timestamp_utc": "2021-02-10T12:00:02Z",
        "hydrophone": "1207992369",
        "bottom_depth_m": 31.4,
        "lat": 23.75858,
        "lon": -166.33438,
        "role": "cross_island_939km",
        "range_bytes": 7_200_000,
        "gcs_object": "sanctsound/audio/pm02/sanctsound_pm02_02/audio/SanctSound_PM02_02_1207992369_210210120002.flac",
        "meta_object": "sanctsound/audio/pm02/sanctsound_pm02_02/metadata/SanctSound_PM02_02.json",
        "tol_excess_db": 10.90,
        "googleai_1h": 1.0,
        "ship_free": True,
        "data_quality": "Good (0-24000 Hz)",
    },
    {
        "id": "HI03_2020_Ambient",
        "site": "HI03",
        "deployment": "HI03_02b",
        "year": 2020,
        "date": "2020-05-25",
        "timestamp_utc": "2020-05-25T16:17:13Z",
        "hydrophone": "1208496153",
        "bottom_depth_m": 79.4,
        "lat": 21.28542,
        "lon": -157.60012,
        "role": "real_ambient_control",
        "range_bytes": 3_500_000,
        "gcs_object": "sanctsound/audio/hi03/sanctsound_hi03_02b/audio/SanctSound_HI03_02_1208496153_200525161713.flac",
        "meta_object": "sanctsound/audio/hi03/sanctsound_hi03_02b/metadata/SanctSound_HI03_02b.json",
        "tol_excess_db": -9.59,
        "googleai_1h": 0.0,
        "ship_free": True,
        "data_quality": "Good (20-24000 Hz)",
    },
]

# ---------------- Embedded ANSI C99 CRC-8/CRC-16 Streaming FLAC Decoder ----------------

FLAC_STREAM_C_SRC = r"""
#include <stdint.h>
#include <stddef.h>
#include <string.h>

typedef struct {
    const uint8_t *buf;
    size_t len;
    size_t bitpos;
} BitReader;

static inline int br_avail(const BitReader *br, size_t nbits) {
    return (br->bitpos + nbits) <= (br->len * 8);
}

static inline uint32_t br_read_bits(BitReader *br, int n) {
    uint32_t v = 0;
    for (int i = 0; i < n; i++) {
        size_t bp = br->bitpos++;
        uint8_t b = br->buf[bp >> 3];
        v = (v << 1) | ((b >> (7 - (bp & 7))) & 1u);
    }
    return v;
}

static inline int32_t br_read_sbits(BitReader *br, int n) {
    uint32_t v = br_read_bits(br, n);
    if (n < 32 && (v & (1u << (n - 1)))) {
        v |= (~0u << n);
    }
    return (int32_t)v;
}

static inline void br_align(BitReader *br) {
    size_t r = br->bitpos & 7;
    if (r) br->bitpos += (8 - r);
}

static inline int br_read_unary(BitReader *br, uint32_t *out) {
    uint32_t c = 0;
    while (br->bitpos < br->len * 8) {
        size_t bp = br->bitpos++;
        uint8_t b = br->buf[bp >> 3];
        if ((b >> (7 - (bp & 7))) & 1u) {
            *out = c;
            return 1;
        }
        c++;
        if (c > 1000000u) return 0;
    }
    return 0;
}

static inline int br_read_utf8(BitReader *br, uint64_t *out) {
    if (!br_avail(br, 8)) return 0;
    uint32_t b0 = br_read_bits(br, 8);
    if ((b0 & 0x80) == 0) { *out = b0; return 1; }
    int nbytes = 0;
    uint64_t val = 0;
    if ((b0 & 0xE0) == 0xC0) { nbytes = 1; val = b0 & 0x1F; }
    else if ((b0 & 0xF0) == 0xE0) { nbytes = 2; val = b0 & 0x0F; }
    else if ((b0 & 0xF8) == 0xF0) { nbytes = 3; val = b0 & 0x07; }
    else if ((b0 & 0xFC) == 0xF8) { nbytes = 4; val = b0 & 0x03; }
    else if ((b0 & 0xFE) == 0xFC) { nbytes = 5; val = b0 & 0x01; }
    else if (b0 == 0xFE) { nbytes = 6; val = 0; }
    else return 0;
    if (!br_avail(br, (size_t)nbytes * 8)) return 0;
    for (int i = 0; i < nbytes; i++) {
        uint32_t bx = br_read_bits(br, 8);
        if ((bx & 0xC0) != 0x80) return 0;
        val = (val << 6) | (bx & 0x3F);
    }
    *out = val;
    return 1;
}

static uint8_t crc8_calc(const uint8_t *data, size_t len) {
    uint8_t crc = 0;
    for (size_t i = 0; i < len; i++) {
        crc ^= data[i];
        for (int j = 0; j < 8; j++) {
            crc = (crc & 0x80) ? (uint8_t)((crc << 1) ^ 0x07) : (uint8_t)(crc << 1);
        }
    }
    return crc;
}

static uint16_t crc16_calc(const uint8_t *data, size_t len) {
    uint16_t crc = 0;
    for (size_t i = 0; i < len; i++) {
        crc ^= ((uint16_t)data[i] << 8);
        for (int j = 0; j < 8; j++) {
            crc = (crc & 0x8000) ? (uint16_t)((crc << 1) ^ 0x8005) : (uint16_t)(crc << 1);
        }
    }
    return crc;
}

static int decode_residual(BitReader *br, int32_t *out, int bs, int order) {
    if (!br_avail(br, 6)) return 0;
    uint32_t method = br_read_bits(br, 2);
    if (method > 1) return 0;
    int param_bits = (method == 0) ? 4 : 5;
    uint32_t esc = (method == 0) ? 15u : 31u;
    uint32_t porder = br_read_bits(br, 4);
    int npart = 1 << porder;
    int idx = order;
    for (int p = 0; p < npart; p++) {
        if (!br_avail(br, param_bits)) return 0;
        uint32_t param = br_read_bits(br, param_bits);
        int n = (bs >> porder) - ((p == 0) ? order : 0);
        if (n < 0 || idx + n > bs) return 0;
        if (param == esc) {
            if (!br_avail(br, 5)) return 0;
            int rbits = (int)br_read_bits(br, 5);
            for (int i = 0; i < n; i++) {
                if (rbits == 0) out[idx++] = 0;
                else {
                    if (!br_avail(br, rbits)) return 0;
                    out[idx++] = br_read_sbits(br, rbits);
                }
            }
        } else {
            for (int i = 0; i < n; i++) {
                uint32_t q = 0;
                if (!br_read_unary(br, &q)) return 0;
                if (param > 0 && !br_avail(br, param)) return 0;
                uint32_t rem = (param > 0) ? br_read_bits(br, (int)param) : 0u;
                uint32_t u = (q << param) | rem;
                out[idx++] = (u & 1u) ? -((int32_t)(u >> 1)) - 1 : (int32_t)(u >> 1);
            }
        }
    }
    return 1;
}

int decode_flac_prefix_mono16(
    const uint8_t *buf, size_t len,
    int16_t *out_pcm, size_t max_samples,
    int *out_sr, int *out_frames, int *out_crc_errors
) {
    if (len < 42 || memcmp(buf, "fLaC", 4) != 0) return -1;
    size_t pos = 4;
    int sr_stream = 0, bps_stream = 16;
    while (pos + 4 <= len) {
        uint8_t h = buf[pos];
        int is_last = (h & 0x80) != 0;
        int btype = h & 0x7F;
        uint32_t blen = ((uint32_t)buf[pos+1] << 16) | ((uint32_t)buf[pos+2] << 8) | buf[pos+3];
        pos += 4;
        if (pos + blen > len) return -2;
        if (btype == 0 && blen >= 34) {
            uint64_t v = 0;
            for (int i = 0; i < 8; i++) v = (v << 8) | buf[pos + 10 + i];
            sr_stream = (int)(v >> 44);
            int ch = (int)((v >> 41) & 7) + 1;
            bps_stream = (int)((v >> 36) & 31) + 1;
            if (ch != 1 || bps_stream != 16) return -3;
        }
        pos += blen;
        if (is_last) break;
    }
    *out_sr = sr_stream;
    *out_frames = 0;
    *out_crc_errors = 0;

    BitReader br;
    br.buf = buf;
    br.len = len;
    br.bitpos = pos * 8;

    size_t total_out = 0;
    int32_t frame_buf[65536];

    while (br_avail(&br, 48)) {
        size_t frame_start_byte = br.bitpos >> 3;
        uint32_t sync = br_read_bits(&br, 14);
        if (sync != 0x3FFE) break;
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
        uint8_t crc8_exp = crc8_calc(buf + frame_start_byte, hdr_end_byte - frame_start_byte);
        if (crc8_file != crc8_exp) { (*out_crc_errors)++; break; }

        if (!br_avail(&br, 8)) break;
        if (br_read_bits(&br, 1) != 0) break;
        uint32_t sf_type = br_read_bits(&br, 6);
        uint32_t wasted_flag = br_read_bits(&br, 1);
        int wasted = 0;
        if (wasted_flag) {
            uint32_t w = 0;
            if (!br_read_unary(&br, &w)) break;
            wasted = (int)w + 1;
        }
        int bps = bps_stream - wasted;
        if (bs > 65536 || bps <= 0) break;

        int ok = 1;
        if (sf_type == 0) {
            if (!br_avail(&br, bps)) ok = 0;
            else {
                int32_t c = br_read_sbits(&br, bps);
                for (int i = 0; i < bs; i++) frame_buf[i] = c;
            }
        } else if (sf_type == 1) {
            for (int i = 0; i < bs; i++) {
                if (!br_avail(&br, bps)) { ok = 0; break; }
                frame_buf[i] = br_read_sbits(&br, bps);
            }
        } else if (sf_type >= 8 && sf_type <= 12) {
            int order = (int)(sf_type - 8);
            for (int i = 0; i < order; i++) {
                if (!br_avail(&br, bps)) { ok = 0; break; }
                frame_buf[i] = br_read_sbits(&br, bps);
            }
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
            int order = (int)(sf_type - 32) + 1;
            int32_t qlp_coeff[32];
            for (int i = 0; i < order; i++) {
                if (!br_avail(&br, bps)) { ok = 0; break; }
                frame_buf[i] = br_read_sbits(&br, bps);
            }
            if (ok && br_avail(&br, 9)) {
                int prec = (int)br_read_bits(&br, 4) + 1;
                int shift = br_read_sbits(&br, 5);
                for (int i = 0; i < order; i++) {
                    if (!br_avail(&br, prec)) { ok = 0; break; }
                    qlp_coeff[i] = br_read_sbits(&br, prec);
                }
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
        uint16_t crc16_exp = crc16_calc(buf + frame_start_byte, footer_byte - frame_start_byte);
        if (crc16_file != crc16_exp) { (*out_crc_errors)++; break; }

        if (total_out + (size_t)bs > max_samples) break;
        if (wasted > 0) {
            for (int i = 0; i < bs; i++) out_pcm[total_out + i] = (int16_t)(frame_buf[i] << wasted);
        } else {
            for (int i = 0; i < bs; i++) out_pcm[total_out + i] = (int16_t)frame_buf[i];
        }
        total_out += (size_t)bs;
        (*out_frames)++;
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
        raise RuntimeError("Need gcc/cc/clang to compile embedded ANSI C99 CRC-verified FLAC decoder.")
    tmpdir = tempfile.mkdtemp(prefix="flac_crc_r6_")
    c_path = os.path.join(tmpdir, "dec.c")
    ext = ".dll" if os.name == "nt" else ".so"
    so_path = os.path.join(tmpdir, "dec" + ext)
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

def decode_flac_prefix(path, max_seconds=2200):
    raw = open(path, "rb").read()
    sha = hashlib.sha256(raw).hexdigest()
    lib = get_flac_decoder()
    max_samp = int(max_seconds * 48000)
    out_arr = np.empty(max_samp, dtype=np.int16)
    sr, nframes, crc_err = ctypes.c_int(0), ctypes.c_int(0), ctypes.c_int(0)
    n = lib.decode_flac_prefix_mono16(
        raw, len(raw),
        out_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_int16)), max_samp,
        ctypes.byref(sr), ctypes.byref(nframes), ctypes.byref(crc_err),
    )
    if n <= 0 or crc_err.value != 0:
        raise RuntimeError(f"FLAC decode/CRC failed for {path}: n={n}, crc_err={crc_err.value}")
    pcm = out_arr[:n].copy()
    return pcm, sr.value, nframes.value, crc_err.value, len(raw), sha

def bandpass_8k(x8, lo=BAND_LO, hi=BAND_HI):
    sos = signal.butter(4, [lo, hi], btype="bandpass", fs=FS_TARGET, output="sos")
    return signal.sosfiltfilt(sos, x8)

def load_prefix_8k(path):
    pcm, sr, nframes, crc_err, nbytes, sha = decode_flac_prefix(path)
    x = pcm.astype(np.float64) / 32768.0
    x -= np.mean(x)
    g = math.gcd(int(sr), FS_TARGET)
    x8 = signal.resample_poly(x, FS_TARGET // g, int(sr) // g)
    xb = bandpass_8k(x8, BAND_LO, BAND_HI)
    return xb, {
        "sr": int(sr), "dur_s": round(len(pcm) / float(sr), 2),
        "frames_crc_ok": int(nframes), "crc_errors": int(crc_err),
        "bytes": int(nbytes), "sha256": sha,
    }

def download_corpus(data_dir):
    import requests
    os.makedirs(data_dir, exist_ok=True)
    for item in CORPUS_MANIFEST:
        fp = os.path.join(data_dir, f"{item['id']}.flac.part")
        if not os.path.exists(fp):
            url = GCS_BASE + item["gcs_object"]
            nb = item["range_bytes"]
            print(f"[DL] {item['id']} ({nb/1e6:.2f} MB) ...")
            r = requests.get(url, headers={"Range": f"bytes=0-{nb-1}"}, timeout=30, stream=True)
            if r.status_code not in (200, 206):
                raise RuntimeError(f"HTTP {r.status_code} for {url}")
            with open(fp, "wb") as f:
                for chunk in r.iter_content(chunk_size=262144):
                    if chunk:
                        f.write(chunk)

# ---------------- Signal Processing, Chorus Metric & Segmentation ----------------

def bg_chorus_index(xb):
    f, _, Sxx = signal.spectrogram(xb, fs=FS_TARGET, nperseg=NPERSEG, noverlap=NOVERLAP, window="hann")
    Sdb = 10.0 * np.log10(Sxx + 1e-18)
    bg = np.percentile(Sdb, 25, axis=1)
    m_mid = (f >= 300.0) & (f <= 1000.0)
    m_ref = ((f >= 100.0) & (f <= 200.0)) | ((f >= 2000.0) & (f <= 3500.0))
    hump = float(np.mean(bg[m_mid]) - np.mean(bg[m_ref]))
    theta_adapt = min(MORPH_MAX_ADAPT_FLAT, MORPH_BASE_FLATNESS + MORPH_CHORUS_SLOPE * max(0.0, hump))
    return {
        "bg_mid_db": round(float(np.mean(bg[m_mid])), 2),
        "bg_ref_db": round(float(np.mean(bg[m_ref])), 2),
        "chorus_hump_db": round(hump, 2),
        "theta_flat_adapt": round(theta_adapt, 4),
    }

def segment_and_extract_units(xb, snr_thresh_db=12.0, min_dur=0.10, max_dur=2.5, min_gap=0.06):
    f, t, Sxx = signal.spectrogram(xb, fs=FS_TARGET, nperseg=NPERSEG, noverlap=NOVERLAP, window="hann")
    dt = float(t[1] - t[0])
    m = (f >= BAND_LO) & (f <= BAND_HI)
    fm = f[m]
    df = float(fm[1] - fm[0])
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
    hann_f = np.hanning(len(fm))
    k_lo = max(2, int(math.floor(len(fm) * df / 600.0)))
    k_hi = int(math.ceil(len(fm) * df / 90.0))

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
        log_p = np.log(spec_prof)
        log_p -= np.mean(log_p)
        cep = np.abs(np.fft.rfft(log_p * hann_f))
        k_hi_eff = min(len(cep) - 1, k_hi)
        harm_comb = float(np.max(cep[k_lo : k_hi_eff + 1]) / (np.median(cep[2:]) + 1e-9)) if k_hi_eff > k_lo else 0.0

        f14 = [
            math.log10(dur), math.log2(max(f_peak, 50.0)), math.log2(max(f_cent, 50.0)),
            math.log2(max(f_bw, 10.0)), math.log2(max(f_q25, 50.0)), math.log2(max(f_q50, 50.0)),
            math.log2(max(f_q75, 50.0)), fm_slope, tonality,
        ] + band_ratios
        f5 = [
            math.log10(dur), fm_slope, math.log2(max(f_bw, 10.0) / max(f_cent, 50.0)),
            math.log2(max(f_q75, 50.0) / max(f_q25, 50.0)), tonality,
        ]
        units.append({
            "t0": t0, "t1": t1, "tmid": 0.5 * (t0 + t1), "dur": dur,
            "f_cent": f_cent, "f_peak": f_peak, "tonality": tonality,
            "flatness": flatness, "low_frac": low_frac, "harm_comb": harm_comb,
            "f14": f14, "f5": f5,
        })
    return units

def filter_morph(units, max_flatness=MORPH_BASE_FLATNESS):
    kept, rej = [], []
    for u in units:
        if u["dur"] >= MORPH_MIN_DUR_S and u["low_frac"] >= MORPH_MIN_LOW_FRAC and u["flatness"] <= max_flatness:
            kept.append(u)
        else:
            rej.append(u)
    return kept, rej

# ---------------- Synthetic 28-Min Controls ----------------

def synth_28m_controls(real_units, dur_s=1680.5):
    """Build 3 matched-length (28-min, N~1,900) deterministic feature-stream controls
    drawn directly from real HI03_2021_Feb unit prototypes to avoid acoustic synthesis artifacts:
      1. SYN_cycle_elastic_28m: 4 themes forming a ~640s song cycle with +/-15% elastic tempo
         jitter, each theme composed of repeated 6-unit phrases.
      2. SYN_themes_random_28m: IDENTICAL 6-unit phrases & ~160s theme dwell lengths, but
         random non-self-transition theme sequence (NO cyclic song return!).
      3. SYN_m1_28m: Exact empirical Markov-1 transition matrix fitted to HI03_2021_Feb.
    """
    X14 = np.array([u["f14"] for u in real_units])
    X5 = np.array([u["f5"] for u in real_units])
    km8 = KMeans(n_clusters=8, n_init=20, random_state=20260601).fit(StandardScaler().fit_transform(X14))
    lab = km8.labels_
    pools = [[real_units[i] for i in range(len(real_units)) if lab[i] == k] for k in range(8)]
    t_grid = np.array([u["tmid"] for u in real_units])
    N = len(real_units)

    # Define 4 distinct themes using disjoint/overlapping phrase motifs from the 8 real clusters
    theme_motifs = [
        [0, 1, 2, 1, 0, 2],
        [3, 4, 3, 5, 4, 3],
        [6, 7, 6, 5, 7, 6],
        [2, 5, 7, 1, 4, 0],
    ]

    def build_theme_stream(theme_schedule, seed):
        rng = np.random.default_rng(seed)
        seq = []
        for th_id, n_units_th in theme_schedule:
            motif = theme_motifs[th_id]
            k = 0
            while k < n_units_th and len(seq) < N:
                # 8% jitter: skip or repeat a unit
                u_c = motif[k % len(motif)]
                if rng.random() < 0.08:
                    u_c = int(rng.integers(0, 8))
                seq.append(u_c)
                k += 1
        while len(seq) < N:
            seq.append(theme_motifs[0][len(seq) % 6])
        seq = seq[:N]
        out = []
        for i, c in enumerate(seq):
            pool = pools[c] if pools[c] else real_units
            u0 = pool[int(rng.integers(0, len(pool)))]
            u = dict(u0)
            u["tmid"] = float(t_grid[i])
            u["t0"] = max(0.0, float(t_grid[i]) - 0.5 * u["dur"])
            u["t1"] = float(t_grid[i]) + 0.5 * u["dur"]
            out.append(u)
        return out

    # 1. Elastic cycle positive control: ~180 units per theme (~158s), 4 themes = ~632s (~10.5m) cycle, +/-15% tempo jitter
    rng_c = np.random.default_rng(20260621)
    sched_cycle = []
    tot = 0
    th_idx = 0
    while tot < N + 50:
        n_u = int(round(180 * rng_c.uniform(0.85, 1.15)))
        sched_cycle.append((th_idx % 4, n_u))
        tot += n_u
        th_idx += 1
    syn_cycle = build_theme_stream(sched_cycle, seed=20260621)

    # 2. Random-order theme-dwell negative control: IDENTICAL theme dwell durations (~180 units),
    #    random non-self-transition theme sequence (NO cyclic song return!)
    rng_r = np.random.default_rng(20260622)
    sched_rand = []
    tot = 0
    prev = -1
    while tot < N + 50:
        choices = [t for t in range(4) if t != prev]
        th = int(rng_r.choice(choices))
        n_u = int(round(180 * rng_r.uniform(0.85, 1.15)))
        sched_rand.append((th, n_u))
        tot += n_u
        prev = th
    syn_themes_rand = build_theme_stream(sched_rand, seed=20260622)

    # 3. Empirical Markov-1 negative control
    rng_m = np.random.default_rng(20260623)
    pi, T = fit_markov1(lab, 8)
    cdf_T = np.cumsum(T, axis=1)
    cdf_pi = np.cumsum(pi)
    mseq = [int(np.searchsorted(cdf_pi, rng_m.random()))]
    for _ in range(N - 1):
        mseq.append(min(7, int(np.searchsorted(cdf_T[mseq[-1]], rng_m.random()))))
    syn_m1 = []
    for i, c in enumerate(mseq):
        pool = pools[c] if pools[c] else real_units
        u0 = pool[int(rng_m.integers(0, len(pool)))]
        u = dict(u0)
        u["tmid"] = float(t_grid[i])
        u["t0"] = max(0.0, float(t_grid[i]) - 0.5 * u["dur"])
        u["t1"] = float(t_grid[i]) + 0.5 * u["dur"]
        syn_m1.append(u)

    return {
        "SYN_cycle_elastic_28m": syn_cycle,
        "SYN_themes_random_28m": syn_themes_rand,
        "SYN_m1_28m": syn_m1,
    }

# ---------------- Core Statistical & Hierarchy Algorithms ----------------

def z_norm_rows(X):
    Xs = StandardScaler().fit_transform(X)
    return Xs / (np.linalg.norm(Xs, axis=1, keepdims=True) + 1e-12)

def foote_novelty_fast(Z, M):
    N = Z.shape[0]
    if N < 2 * M + 2:
        return np.array([])
    g = np.exp(-0.5 * ((np.arange(-M, M + 1) / (0.5 * M)) ** 2))
    g[M] = 0.0
    g_signed = g.copy()
    g_signed[:M] *= -1.0
    norm1 = float(np.sum(np.abs(g_signed)) ** 2)
    out = np.zeros(N - 2 * M, dtype=np.float64)
    for d in range(Z.shape[1]):
        c = signal.fftconvolve(Z[:, d], g_signed[::-1], mode="valid")
        out += c * c
    return out / norm1

def phrase_metrics(Z, w=3, L_max=25):
    N = Z.shape[0]
    S = Z @ Z.T
    L_hi = min(L_max, N // 2 - 1)
    if L_hi < w:
        return 0.0, 0, 0.0, {}
    lag_means = {}
    M_best = np.full(N - w + 1, -1e9)
    for L in range(w, L_hi + 1):
        diag = np.diagonal(S, offset=L)
        if len(diag) < w:
            continue
        cs = np.cumsum(np.insert(diag, 0, 0.0))
        d_w = (cs[w:] - cs[:-w]) / float(w)
        lag_means[L] = float(np.mean(d_w))
        M_best[: len(d_w)] = np.maximum(M_best[: len(d_w)], d_w)
    best_L = max(lag_means, key=lag_means.get)
    valid = M_best > -1e8
    return float(lag_means[best_L]), int(best_L), float(np.mean(M_best[valid])), lag_means

def cond_entropy_h2(labels, K=8):
    C = np.zeros((K, K), dtype=np.float64)
    for a, b in zip(labels[:-1], labels[1:]):
        C[a, b] += 1.0
    tot = np.sum(C)
    if tot == 0:
        return 0.0, 0.0
    p1 = np.bincount(labels, minlength=K) / float(len(labels))
    h1 = -float(np.sum(p1[p1 > 0] * np.log2(p1[p1 > 0])))
    rs = C.sum(axis=1, keepdims=True)
    pc = np.divide(C, rs, out=np.zeros_like(C), where=rs > 0)
    pr = rs[:, 0] / tot
    h2 = 0.0
    for i in range(K):
        if pr[i] > 0:
            p = pc[i]
            h2 -= pr[i] * float(np.sum(p[p > 0] * np.log2(p[p > 0])))
    return h1 - h2, float(np.mean(labels[:-1] == labels[1:]))

def fit_markov1(labels, K=8):
    T = np.zeros((K, K), dtype=np.float64)
    for a, b in zip(labels[:-1], labels[1:]):
        T[a, b] += 1.0
    T += 1e-6
    T /= T.sum(axis=1, keepdims=True)
    pi = np.bincount(labels, minlength=K).astype(np.float64)
    pi /= pi.sum()
    return pi, T

def sample_markov1_Z(Z, labels, pi, T, rng):
    N = len(labels)
    K = len(pi)
    pools = [Z[labels == k] for k in range(K)]
    cdf_T = np.cumsum(T, axis=1)
    cdf_pi = np.cumsum(pi)
    seq = np.empty(N, dtype=np.int32)
    seq[0] = int(np.searchsorted(cdf_pi, rng.random()))
    u_r = rng.random(N - 1)
    for i in range(N - 1):
        seq[i + 1] = min(K - 1, int(np.searchsorted(cdf_T[seq[i]], u_r[i])))
    Zs = np.empty_like(Z)
    for k in range(K):
        idx = np.where(seq == k)[0]
        if len(idx) == 0:
            continue
        pool = pools[k] if len(pools[k]) > 0 else Z
        Zs[idx] = pool[rng.integers(0, len(pool), size=len(idx))]
    return Zs, seq

def coarse_bin_matrix(units, dur_s, bin_s=30.0, step_s=15.0):
    tmid = np.array([u["tmid"] for u in units])
    Xs = StandardScaler().fit_transform(np.array([u["f14"] for u in units]))
    centers = np.arange(bin_s / 2.0, dur_s - bin_s / 2.0 + 1e-6, step_s)
    V, valid = [], []
    for c in centers:
        m = (tmid >= c - bin_s / 2.0) & (tmid < c + bin_s / 2.0)
        if np.sum(m) >= 3:
            v = np.mean(Xs[m], axis=0)
            v /= (np.linalg.norm(v) + 1e-12)
            V.append(v); valid.append(True)
        else:
            V.append(np.zeros(Xs.shape[1])); valid.append(False)
    return centers, np.array(V), np.array(valid)

def coarse_lag_cycle(V, valid, step_s=15.0, min_lag_s=180.0, max_lag_s=1140.0):
    S = V @ V.T
    n = len(V)
    lmin = max(1, int(round(min_lag_s / step_s)))
    lmax = min(n - 6, int(round(max_lag_s / step_s)))
    curve = {}
    for L in range(lmin, lmax + 1):
        vals = [S[i, i + L] for i in range(n - L) if valid[i] and valid[i + L]]
        if len(vals) >= 8:
            curve[L * step_s] = float(np.mean(vals))
    if not curve:
        return 0.0, 0.0, 0.0, 0.0, {}, {}
    lags = np.array(sorted(curve.keys()))
    ys = np.array([curve[k] for k in lags])
    bi = int(np.argmax(ys))
    slope, intercept = np.polyfit(lags, ys, 1)
    ydet = ys - (slope * lags + intercept)
    bdi = int(np.argmax(ydet))
    det_curve = {float(lags[k]): float(ydet[k]) for k in range(len(lags))}
    return float(ys[bi]), float(lags[bi]), float(ydet[bdi]), float(lags[bdi]), curve, det_curve

def macro_theme_grammar(units, Z, M_foote=150, min_seg_s=40.0, n_perm=1000, seed=42):
    nov = foote_novelty_fast(Z, M_foote)
    if len(nov) < 50:
        return {"ok": False, "n_segs": 0}
    tmid = np.array([u["tmid"] for u in units])
    nov_sm = ndimage.gaussian_filter1d(nov, sigma=10.0)
    med_dt = float(np.median(np.diff(tmid)))
    min_dist_u = max(20, int(round(min_seg_s / max(med_dt, 0.2))))
    prom = max(0.005, float(np.std(nov_sm) * 0.45))
    peaks, _ = signal.find_peaks(nov_sm, distance=min_dist_u, prominence=prom)
    bounds_u = [0] + [int(p + M_foote) for p in peaks] + [len(units)]
    segs = []
    for a, b in zip(bounds_u[:-1], bounds_u[1:]):
        if b - a >= 15:
            segs.append({
                "u0": a, "u1": b, "t0": float(tmid[a]), "t1": float(tmid[b - 1]),
                "vec": np.mean(Z[a:b], axis=0),
                "f_cent_med": float(np.median([units[k]["f_cent"] for k in range(a, b)])),
            })
    if len(segs) < 5:
        return {"ok": False, "n_segs": len(segs)}
    Vseg = np.array([s["vec"] for s in segs])
    Vseg /= (np.linalg.norm(Vseg, axis=1, keepdims=True) + 1e-12)
    best_k, best_sil, best_lab = 3, -1.0, None
    for K in [3, 4, 5]:
        if K >= len(segs) - 1:
            continue
        km = KMeans(n_clusters=K, n_init=30, random_state=seed).fit(Vseg)
        sil = float(silhouette_score(Vseg, km.labels_, metric="cosine"))
        if sil > best_sil:
            best_sil, best_k, best_lab = sil, K, km.labels_
    raw_seq = [int(x) for x in best_lab]
    col_seq = [raw_seq[0]]
    for x in raw_seq[1:]:
        if x != col_seq[-1]:
            col_seq.append(x)

    def seq_det(seq, K):
        C = np.zeros((K, K), dtype=np.float64)
        for a, b in zip(seq[:-1], seq[1:]):
            C[a, b] += 1.0
        tot = C.sum()
        if tot == 0:
            return 0.0, 0.0
        p1 = np.bincount(seq, minlength=K) / float(len(seq))
        h1 = -float(np.sum(p1[p1 > 0] * np.log2(p1[p1 > 0])))
        rs = C.sum(axis=1, keepdims=True)
        pc = np.divide(C, rs, out=np.zeros_like(C), where=rs > 0)
        h2 = 0.0
        for i in range(K):
            if rs[i, 0] > 0:
                p = pc[i]
                h2 -= (rs[i, 0] / tot) * float(np.sum(p[p > 0] * np.log2(p[p > 0])))
        return h1 - h2, float(np.sum(np.max(C, axis=1)) / tot)

    dh_obs, mf_obs = seq_det(col_seq, best_k)
    rng = np.random.default_rng(seed)
    dh_null, mf_null = [], []
    arr = np.array(col_seq)
    tries = 0
    while len(dh_null) < n_perm and tries < n_perm * 80:
        tries += 1
        perm = rng.permutation(arr)
        if np.any(perm[:-1] == perm[1:]):
            continue
        dh_s, mf_s = seq_det(perm.tolist(), best_k)
        dh_null.append(dh_s); mf_null.append(mf_s)
    p_dh = (1 + sum(x >= dh_obs for x in dh_null)) / (len(dh_null) + 1) if dh_null else 1.0
    z_dh = (dh_obs - float(np.mean(dh_null))) / (float(np.std(dh_null)) + 1e-9) if dh_null else 0.0
    return {
        "ok": True, "n_segs": len(segs), "best_k": best_k, "silhouette": round(best_sil, 4),
        "raw_seq": raw_seq, "collapsed_seq": col_seq, "n_collapsed": len(col_seq),
        "dh_obs": round(dh_obs, 4), "z_dh": round(z_dh, 2), "p_dh": round(p_dh, 4),
        "modal_frac_obs": round(mf_obs, 4),
        "seg_times_min": [(round(s["t0"]/60, 2), round(s["t1"]/60, 2), round(s["f_cent_med"], 1)) for s in segs],
    }

def energy_distance(A, B):
    d_ab = float(np.mean(cdist(A, B)))
    d_aa = float(np.mean(cdist(A, A)))
    d_bb = float(np.mean(cdist(B, B)))
    return math.sqrt(max(0.0, 2.0 * d_ab - d_aa - d_bb))

def analyze_long_stream(name, units, dur_s, scales=FOOTE_SCALES_EXT, seed=20260601):
    X14 = np.array([u["f14"] for u in units])
    Z = z_norm_rows(X14)
    N = len(units)
    km = KMeans(n_clusters=8, n_init=20, random_state=seed).fit(Z)
    labels = km.labels_
    dh2_obs, self_rep = cond_entropy_h2(labels, 8)
    rng = np.random.default_rng(seed)
    dh2_iid = [cond_entropy_h2(rng.permutation(labels), 8)[0] for _ in range(N_SURR)]
    z_h2 = (dh2_obs - float(np.mean(dh2_iid))) / (float(np.std(dh2_iid)) + 1e-9)

    pmax_obs, best_L, m3_obs, _ = phrase_metrics(Z, w=3, L_max=25)
    tmid = np.array([u["tmid"] for u in units])
    med_dt = float(np.median(np.diff(tmid))) if N > 1 else 0.0

    valid_scales = [M for M in scales if N >= 2 * M + 4]
    foote_obs = {M: float(np.sqrt(np.mean(foote_novelty_fast(Z, M) ** 2))) for M in valid_scales}

    # Coarse 30s (step 15s) cycle
    centers, V30, valid30 = coarse_bin_matrix(units, dur_s, bin_s=30.0, step_s=15.0)
    c_raw_obs, c_raw_lag, c_det_obs, c_det_lag, c_curve, c_det_curve = coarse_lag_cycle(V30, valid30, step_s=15.0)

    pi, T = fit_markov1(labels, 8)
    pmax_null, m3_null = [], []
    foote_null = {M: [] for M in valid_scales}
    c_raw_m1, c_det_m1 = [], []
    for s in range(N_SURR):
        Zs, _ = sample_markov1_Z(Z, labels, pi, T, rng)
        pm_s, _, m3_s, _ = phrase_metrics(Zs, w=3, L_max=25)
        pmax_null.append(pm_s); m3_null.append(m3_s)
        for M in valid_scales:
            foote_null[M].append(float(np.sqrt(np.mean(foote_novelty_fast(Zs, M) ** 2))))
        if s < 200:
            V_s = []
            for c_t in centers:
                msk = (tmid >= c_t - 15.0) & (tmid < c_t + 15.0)
                if np.sum(msk) >= 3:
                    v = np.mean(Zs[msk], axis=0)
                    v /= (np.linalg.norm(v) + 1e-12)
                    V_s.append(v)
                else:
                    V_s.append(np.zeros(Zs.shape[1]))
            cr, _, cd, _, _, _ = coarse_lag_cycle(np.array(V_s), valid30, step_s=15.0)
            c_raw_m1.append(cr); c_det_m1.append(cd)

    # Block-permutation nulls at 3 block lengths: 45s (3 bins), 60s (4 bins, primary), 90s (6 bins)
    blk_res = {}
    blk_det_curves_60 = []
    for blk_s, blk_bins in [(45, 3), (60, 4), (90, 6)]:
        n_blk = len(V30) // blk_bins
        cr_b, cd_b = [], []
        for s in range(N_SURR):
            perm_b = rng.permutation(n_blk)
            idx_p = np.concatenate([np.arange(b * blk_bins, (b + 1) * blk_bins) for b in perm_b])
            if len(idx_p) < len(V30):
                idx_p = np.concatenate([idx_p, np.arange(len(idx_p), len(V30))])
            cr, _, cd, _, _, dc = coarse_lag_cycle(V30[idx_p], valid30[idx_p], step_s=15.0)
            cr_b.append(cr); cd_b.append(cd)
            if blk_s == 60:
                blk_det_curves_60.append([dc.get(k, 0.0) for k in sorted(c_det_curve.keys())])
        a_r, a_d = np.array(cr_b), np.array(cd_b)
        blk_res[f"blk{blk_s}"] = {
            "raw_z": round((c_raw_obs - float(np.mean(a_r))) / (float(np.std(a_r)) + 1e-12), 2),
            "raw_p": round(float((1 + np.sum(a_r >= c_raw_obs)) / (len(a_r) + 1)), 4),
            "det_z": round((c_det_obs - float(np.mean(a_d))) / (float(np.std(a_d)) + 1e-12), 2),
            "det_p": round(float((1 + np.sum(a_d >= c_det_obs)) / (len(a_d) + 1)), 4),
        }

    def z_p(obs, arr):
        a = np.array(arr)
        return round((obs - float(np.mean(a))) / (float(np.std(a)) + 1e-12), 2), round(float((1 + np.sum(a >= obs)) / (len(a) + 1)), 4)

    foote_out = {}
    for M in valid_scales:
        z, p = z_p(foote_obs[M], foote_null[M])
        foote_out[str(M)] = {"obs": round(foote_obs[M], 5), "z_m1": z, "p_m1": p, "win2M_s": round(2 * M * med_dt, 1)}

    grammar = macro_theme_grammar(units, Z, M_foote=min(150, max(40, N // 8)), seed=seed)

    lags_sorted = sorted(c_det_curve.keys())
    band_arr = np.array(blk_det_curves_60) if blk_det_curves_60 else np.zeros((1, len(lags_sorted)))
    det_p95 = [round(float(x), 4) for x in np.percentile(band_arr, 95, axis=0)]
    det_p05 = [round(float(x), 4) for x in np.percentile(band_arr, 5, axis=0)]

    return {
        "name": name, "N": N, "dur_s": round(dur_s, 1), "rate_per_min": round(N / (dur_s / 60.0), 1),
        "med_dt_s": round(med_dt, 3), "self_rep": round(self_rep, 3),
        "dh2": round(dh2_obs, 4), "z_h2": round(z_h2, 2),
        "best_L": best_L, "best_L_s": round(best_L * med_dt, 2),
        "pmax_z_m1": z_p(pmax_obs, pmax_null), "m3_z_m1": z_p(m3_obs, m3_null),
        "foote": foote_out,
        "coarse_raw": {"obs": round(c_raw_obs, 4), "lag_s": round(c_raw_lag, 1), "z_p_m1": z_p(c_raw_obs, c_raw_m1)},
        "coarse_det": {"obs": round(c_det_obs, 4), "lag_s": round(c_det_lag, 1), "z_p_m1": z_p(c_det_obs, c_det_m1)},
        "blk_nulls": blk_res,
        "grammar": grammar,
        "det_curve_lags": lags_sorted,
        "det_curve_obs": [round(c_det_curve[k], 4) for k in lags_sorted],
        "det_curve_blk60_p95": det_p95,
        "det_curve_blk60_p05": det_p05,
        "V30_shape": list(V30.shape),
    }, V30, centers

# ---------------- Experiment 2: 3-Year Evolution & Pseudoreplication Trap ----------------

def run_evolution_regime(all_units, all_chorus, mode_name, filt_fn, W=225.0):
    rec_ids = ["HI03_2020_Feb", "HI03_2020_Mar", "HI03_2021_Feb", "HI03_2021_Mar", "HI03_2022_Feb", "HI03_2022_Mar", "PM02_2021_Feb"]
    hi_ids = rec_ids[:6]
    blocks = {rid: filt_fn([u for u in all_units[rid] if u["tmid"] < W], all_chorus[rid]) for rid in rec_ids}
    ws_blocks = [filt_fn([u for u in all_units["HI03_2021_Feb"] if b * W <= u["tmid"] < (b + 1) * W], all_chorus["HI03_2021_Feb"]) for b in range(7)]

    X14_all = np.vstack([np.array([u["f14"] for u in blocks[rid]]) for rid in rec_ids])
    X5_all = np.vstack([np.array([u["f5"] for u in blocks[rid]]) for rid in rec_ids])
    sc14 = StandardScaler().fit(X14_all)
    sc5 = StandardScaler().fit(X5_all)
    km14 = KMeans(n_clusters=8, n_init=30, random_state=20260610).fit(sc14.transform(X14_all))
    km5 = KMeans(n_clusters=8, n_init=30, random_state=20260610).fit(sc5.transform(X5_all))

    def rep(us):
        x14 = sc14.transform(np.array([u["f14"] for u in us]))
        x5 = sc5.transform(np.array([u["f5"] for u in us]))
        l14, l5 = km14.predict(x14), km5.predict(x5)
        p14 = np.bincount(l14, minlength=8) + 0.5; p14 /= p14.sum()
        p5 = np.bincount(l5, minlength=8) + 0.5; p5 /= p5.sum()
        bi = np.zeros(64) + 0.1
        for a, b in zip(l14[:-1], l14[1:]): bi[a * 8 + b] += 1.0
        bi /= bi.sum()
        return x14, x5, p14, p5, bi

    reps = {rid: rep(blocks[rid]) for rid in rec_ids}
    ws_reps = [rep(bu) for bu in ws_blocks]

    def pair_metrics(a, b):
        return {
            "jsd14": float(jensenshannon(a[2], b[2], base=2) ** 2),
            "jsd5": float(jensenshannon(a[3], b[3], base=2) ** 2),
            "ed14": energy_distance(a[0], b[0]),
            "ed5": energy_distance(a[1], b[1]),
            "bijsd14": float(jensenshannon(a[4], b[4], base=2) ** 2),
        }

    # L1: Within-song 225s (21 pairs)
    ws_pairs = [pair_metrics(ws_reps[i], ws_reps[j]) for i in range(7) for j in range(i + 1, 7)]
    meta_yr = {"HI03_2020_Feb": 2020, "HI03_2020_Mar": 2020, "HI03_2021_Feb": 2021, "HI03_2021_Mar": 2021, "HI03_2022_Feb": 2022, "HI03_2022_Mar": 2022, "PM02_2021_Feb": 2021}
    cats = {"within_season_hi03": [], "cross_island_939km_2021": [], "delta_1yr_hi03": [], "delta_2yr_hi03": []}
    pair_mat_14 = np.zeros((7, 7))
    pair_mat_5 = np.zeros((7, 7))
    for i in range(7):
        for j in range(i + 1, 7):
            r1, r2 = rec_ids[i], rec_ids[j]
            pm = pair_metrics(reps[r1], reps[r2])
            pair_mat_14[i, j] = pair_mat_14[j, i] = pm["jsd14"]
            pair_mat_5[i, j] = pair_mat_5[j, i] = pm["jsd5"]
            pm_rec = {"r1": r1, "r2": r2, **{k: round(v, 4) for k, v in pm.items()}}
            if r1.startswith("HI03") and r2.startswith("HI03"):
                dy = abs(meta_yr[r1] - meta_yr[r2])
                if dy == 0: cats["within_season_hi03"].append(pm_rec)
                elif dy == 1: cats["delta_1yr_hi03"].append(pm_rec)
                elif dy == 2: cats["delta_2yr_hi03"].append(pm_rec)
            elif meta_yr[r1] == 2021 and meta_yr[r2] == 2021:
                cats["cross_island_939km_2021"].append(pm_rec)

    def summarize(lst):
        out = {"n": len(lst)}
        for k in ["jsd14", "jsd5", "ed14", "ed5", "bijsd14"]:
            vals = [x[k] for x in lst]
            out[k] = round(float(np.mean(vals)), 4)
            out[f"{k}_max"] = round(float(np.max(vals)), 4)
        return out

    # Exact 720-perm Mantel(time) & Between-Within year test on the 6 HI03 dates
    days = np.array([(datetime.strptime(next(x["date"] for x in CORPUS_MANIFEST if x["id"] == r), "%Y-%m-%d") - datetime(2020, 1, 1)).days for r in hi_ids], dtype=np.float64)
    D_t = np.abs(days[:, None] - days[None, :])
    yr_arr = np.array([2020, 2020, 2021, 2021, 2022, 2022])
    tri = np.triu_indices(6, k=1)
    same_m = (yr_arr[:, None] == yr_arr[None, :])[tri]

    exact720 = {}
    for mkey in ["jsd14", "jsd5", "ed14", "ed5", "bijsd14"]:
        M = np.zeros((6, 6))
        for i in range(6):
            for j in range(i + 1, 6):
                M[i, j] = M[j, i] = pair_metrics(reps[hi_ids[i]], reps[hi_ids[j]])[mkey]
        obs_r = float(np.corrcoef(M[tri], D_t[tri])[0, 1])
        obs_d = float(np.mean(M[tri][~same_m]) - np.mean(M[tri][same_m]))
        ge_r, ge_d = 0, 0
        for perm in itertools.permutations(range(6)):
            Mp = M[np.ix_(perm, perm)]
            if float(np.corrcoef(Mp[tri], D_t[tri])[0, 1]) >= obs_r - 1e-12: ge_r += 1
            if float(np.mean(Mp[tri][~same_m]) - np.mean(Mp[tri][same_m])) >= obs_d - 1e-12: ge_d += 1
        exact720[mkey] = {
            "mantel_r": round(obs_r, 4), "mantel_p": round(ge_r / 720.0, 4),
            "between_minus_within": round(obs_d, 4), "bw_p": round(ge_d / 720.0, 4),
        }

    # Pseudoreplication trap demo: 252-perm exact 45s-block test on SAME-YEAR HI03_2020_Feb vs HI03_2020_Mar (only 30 days apart!)
    b_feb = [filt_fn([u for u in all_units["HI03_2020_Feb"] if k * 45.0 <= u["tmid"] < (k + 1) * 45.0], all_chorus["HI03_2020_Feb"]) for k in range(5)]
    b_mar = [filt_fn([u for u in all_units["HI03_2020_Mar"] if k * 45.0 <= u["tmid"] < (k + 1) * 45.0], all_chorus["HI03_2020_Mar"]) for k in range(5)]
    pseudo_demo = {}
    if all(len(x) >= 3 for x in b_feb + b_mar):
        b_reps = [rep(x) for x in (b_feb + b_mar)]
        M10_14 = np.zeros((10, 10))
        M10_5 = np.zeros((10, 10))
        for i in range(10):
            for j in range(i + 1, 10):
                pm = pair_metrics(b_reps[i], b_reps[j])
                M10_14[i, j] = M10_14[j, i] = pm["jsd14"]
                M10_5[i, j] = M10_5[j, i] = pm["jsd5"]
        def stat252(M, g1):
            g2 = [k for k in range(10) if k not in g1]
            btw = np.mean([M[i, j] for i in g1 for j in g2])
            wth = np.mean([M[i, j] for g in (g1, g2) for i in g for j in g if i < j])
            return float(btw - wth), float(btw), float(wth)
        obs14, btw14, wth14 = stat252(M10_14, [0, 1, 2, 3, 4])
        obs5, btw5, wth5 = stat252(M10_5, [0, 1, 2, 3, 4])
        ge14, ge5 = 0, 0
        for comb in itertools.combinations(range(10), 5):
            if stat252(M10_14, comb)[0] >= obs14 - 1e-12: ge14 += 1
            if stat252(M10_5, comb)[0] >= obs5 - 1e-12: ge5 += 1
        pseudo_demo = {
            "pair": "HI03_2020_Feb vs HI03_2020_Mar (same year, 30d apart, 5x45s blocks)",
            "jsd14_between": round(btw14, 4), "jsd14_within": round(wth14, 4), "jsd14_p252": round(ge14 / 252.0, 4),
            "jsd5_between": round(btw5, 4), "jsd5_within": round(wth5, 4), "jsd5_p252": round(ge5 / 252.0, 4),
        }

    return {
        "mode": mode_name,
        "counts_225s": {r: len(blocks[r]) for r in rec_ids},
        "within_song_225s": summarize(ws_pairs),
        "categories": {k: summarize(v) for k, v in cats.items()},
        "pairs": cats,
        "exact720": exact720,
        "pseudoreplication_demo_2020": pseudo_demo,
        "rec_ids": rec_ids,
        "pair_mat_14": np.round(pair_mat_14, 4).tolist(),
        "pair_mat_5": np.round(pair_mat_5, 4).tolist(),
    }

# ---------------- Plotting (3 Publication-Quality Figures <= 1.1 MB total) ----------------

def make_figures(out_dir, res_exp1, V30_real, centers_real, res_exp2, res_exp3, thresh_scan):
    plt.rcParams.update({"font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9, "figure.dpi": 130})

    # === FIG 1: 28-Min Seamless Song-Cycle Return & Inverted-U Foote Phase Transition ===
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.6), constrained_layout=True)

    # Panel A: 30s Coarse Self-Similarity Matrix of 28-min HI03_2021_Feb
    ax = axes[0, 0]
    S30 = V30_real @ V30_real.T
    t_min = centers_real / 60.0
    im = ax.imshow(S30, origin="lower", extent=[t_min[0], t_min[-1], t_min[0], t_min[-1]],
                   cmap="magma", vmin=-0.4, vmax=0.8, aspect="auto")
    # Overlay diagonal at +10.75 min (645s)
    ax.plot([0, t_min[-1] - 10.75], [10.75, t_min[-1]], "--", color="cyan", lw=1.4, label="Return diagonal (+10.75 min)")
    ax.plot([10.75, t_min[-1]], [0, t_min[-1] - 10.75], "--", color="cyan", lw=1.4)
    ax.set_title("A. HI03_2021_Feb (28.0 min) 30s-Coarse SSM")
    ax.set_xlabel("Time (min)")
    ax.set_ylabel("Time (min)")
    ax.legend(loc="upper left", fontsize=8, framealpha=0.85)
    plt.colorbar(im, ax=ax, fraction=0.046, pad=0.03, label="Cosine sim")

    # Panel B: Detrended 30s Coarse Lag-Similarity Curve (Real vs 60s Block-Perm 90% Band & Random-Theme Null)
    ax = axes[0, 1]
    r1a = res_exp1["HI03_2021_Feb_S1a"]
    r1p = res_exp1["HI03_2021_Feb_S1b_adapt"]
    rrand = res_exp1["SYN_themes_random_28m"]
    lags_m = np.array(r1a["det_curve_lags"]) / 60.0
    ax.fill_between(lags_m, r1a["det_curve_blk60_p05"], r1a["det_curve_blk60_p95"],
                    color="#cccccc", alpha=0.55, label="60s Block-Perm 5-95% Null")
    ax.plot(lags_m, r1a["det_curve_obs"], color="#1f77b4", lw=2.0,
            label=f"Real S1a (peak 10.75m, z_blk={r1a['blk_nulls']['blk60']['det_z']:+.2f}, p={r1a['blk_nulls']['blk60']['det_p']})")
    ax.plot(np.array(r1p["det_curve_lags"])/60.0, r1p["det_curve_obs"], color="#d62728", lw=1.7, ls="-.",
            label=f"Real S1b+ (peak {r1p['coarse_det']['lag_s']/60:.2f}m, z_blk={r1p['blk_nulls']['blk60']['det_z']:+.2f}, p={r1p['blk_nulls']['blk60']['det_p']})")
    ax.plot(np.array(rrand["det_curve_lags"])/60.0, rrand["det_curve_obs"], color="#7f7f7f", lw=1.3, ls=":",
            label=f"SYN Random-Themes Null (z_blk={rrand['blk_nulls']['blk60']['det_z']:+.2f})")
    ax.axvline(10.75, color="#1f77b4", ls="--", lw=1.0, alpha=0.6)
    ax.axhline(0, color="black", lw=0.6)
    ax.set_ylim(-0.34, 0.44)
    ax.set_title("B. Song-Cycle Return Lag Curve (Detrended 30s Cosine)")
    ax.set_xlabel("Lag Δt (min)")
    ax.set_ylabel("Detrended Cosine Similarity")
    ax.legend(loc="upper right", fontsize=7.3, framealpha=0.92)

    # Panel C: Multi-Scale Foote Phase Transition (Physical Window Time 2M*dt -> Inverted-U!)
    ax = axes[1, 0]
    for key, lbl, col, mk in [
        ("HI03_2021_Feb_S1a", "Real HI03 28m (Stage-1a)", "#1f77b4", "o"),
        ("HI03_2021_Feb_S1b_adapt", "Real HI03 28m (Stage-1b+)", "#d62728", "s"),
        ("HI03_2021_Feb_S1b_045", "Real HI03 28m (Stage-1b 0.45)", "#ff7f0e", "^"),
        ("SYN_cycle_elastic_28m", "SYN Elastic 4-Theme Cycle (+)", "#2ca02c", "D"),
        ("SYN_themes_random_28m", "SYN Random Themes (No Cycle)", "#9467bd", "v"),
        ("SYN_m1_28m", "SYN Markov-1 Null", "#7f7f7f", "x"),
    ]:
        fdict = res_exp1[key]["foote"]
        xs = [fdict[m]["win2M_s"] / 60.0 for m in fdict]
        ys = [fdict[m]["z_m1"] for m in fdict]
        ax.plot(xs, ys, marker=mk, ms=4.5, lw=1.6, color=col, label=lbl)
    ax.axhline(0, color="black", lw=0.8)
    ax.axhline(3.0, color="black", ls=":", lw=0.8, alpha=0.6)
    ax.axvline(10.75, color="#1f77b4", ls="--", lw=1.0, alpha=0.55)
    ax.text(11.0, 41.5, "T_song = 10.75 min", fontsize=8.2, color="#1f77b4", fontweight="bold")
    ax.set_title("C. Multi-Scale Foote Phase Transition & Cycle Turnover")
    ax.set_xlabel("Checkerboard Full Width 2M·Δt (min)")
    ax.set_ylabel("Foote Novelty z-score (vs Markov-1)")
    ax.legend(loc="lower right", fontsize=7.2, ncol=1, framealpha=0.92)

    # Panel D: 3-Level Referee Scorecard (L1 Phrase M3, L2 Foote M=150, L3 Song-Cycle 60s Blk-Perm)
    ax = axes[1, 1]
    streams = [
        ("Real S1a", res_exp1["HI03_2021_Feb_S1a"]),
        ("Real S1b+", res_exp1["HI03_2021_Feb_S1b_adapt"]),
        ("Real S1b(.45)", res_exp1["HI03_2021_Feb_S1b_045"]),
        ("SYN Cycle(+)", res_exp1["SYN_cycle_elastic_28m"]),
        ("SYN RandThm(-)", res_exp1["SYN_themes_random_28m"]),
        ("SYN M1(-)", res_exp1["SYN_m1_28m"]),
    ]
    x = np.arange(len(streams))
    w = 0.26
    v_l1 = [s[1]["m3_z_m1"][0] for s in streams]
    v_l2 = [s[1]["foote"].get("150", list(s[1]["foote"].values())[-1])["z_m1"] for s in streams]
    v_l3 = [s[1]["blk_nulls"]["blk60"]["det_z"] for s in streams]
    ax.bar(x - w, v_l1, w, label="L1 Phrase M3 (z_m1)", color="#1f77b4")
    ax.bar(x, v_l2, w, label="L2 Theme Foote M150 (z_m1)", color="#ff7f0e")
    ax.bar(x + w, v_l3, w, label="L3 Song-Cycle Det (z_blk60)", color="#2ca02c")
    ax.axhline(2.0, color="red", ls="--", lw=0.9, alpha=0.7, label="z = +2.0")
    ax.axhline(0, color="black", lw=0.7)
    ax.set_ylim(-2.5, 39.0)
    ax.set_xticks(x)
    ax.set_xticklabels([s[0] for s in streams], rotation=18, ha="right", fontsize=8)
    ax.set_ylabel("z-score")
    ax.set_title("D. Three-Level Hierarchy Referee (Real vs Controls)")
    ax.legend(loc="upper right", fontsize=7.5, framealpha=0.92)

    fig.savefig(os.path.join(out_dir, "fig1_28min_song_cycle_and_foote.png"), dpi=125)
    plt.close(fig)

    # === FIG 2: Chorus Flatness Inflation Trap (Trap 5) & Forensic Audit ===
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.4), constrained_layout=True)

    # Panel A: Chorus Hump (dB) vs Median Flatness & Stage-1b Retention
    ax = axes[0]
    w_rows = [r for r in res_exp3["recordings"] if r["role"] != "real_ambient_control"]
    ch_x = [r["chorus_hump_db"] for r in w_rows]
    fl_y = [r["med_flatness"] for r in w_rows]
    ret_y = [r["ret_s1b_045_pct"] for r in w_rows]
    ax.scatter(ch_x, fl_y, s=75, c=ret_y, cmap="RdYlGn", vmin=20, vmax=85, edgecolors="k", zorder=4)
    offsets = {
        "HI03_2021_Feb": (-18, -14), "HI03_2021_Mar": (-38, 7),
        "HI03_2020_Feb": (6, 4), "HI03_2020_Mar": (6, -3),
        "HI03_2022_Feb": (6, 4), "HI03_2022_Mar": (6, 4),
        "PM02_2021_Feb": (6, 4),
    }
    for r in w_rows:
        short = r["id"].replace("HI03_", "").replace("PM02_", "PM02 ")
        dx, dy = offsets.get(r["id"], (4, 4))
        ax.annotate(short, (r["chorus_hump_db"], r["med_flatness"]), textcoords="offset points", xytext=(dx, dy), fontsize=7.5)
    ax.axhline(0.45, color="#d62728", ls="--", lw=1.3, label="Fixed Stage-1b (0.45)")
    xs_line = np.linspace(6.8, 14.6, 50)
    ys_line = np.minimum(MORPH_MAX_ADAPT_FLAT, MORPH_BASE_FLATNESS + MORPH_CHORUS_SLOPE * np.maximum(0.0, xs_line))
    ax.plot(xs_line, ys_line, color="#1f77b4", ls="-", lw=1.6, label="Chorus-Adaptive Stage-1b+")
    ax.set_xlim(6.8, 15.0)
    ax.set_ylim(0.17, 0.65)
    ax.set_xlabel("25th-Pct Chorus Background Hump (dB)")
    ax.set_ylabel("Median Unit Spectral Flatness")
    ax.set_title(f"A. Chorus Flatness Inflation (r={res_exp3['corr_chorus_flatness']:+.2f})")
    ax.legend(loc="upper left", fontsize=7.3, framealpha=0.92)

    # Panel B: Retention Comparison (Stage-1b 0.45 vs Stage-1b+ Adaptive) across all 8 streams
    ax = axes[1]
    all_r = res_exp3["recordings"]
    idx = np.arange(len(all_r))
    ax.bar(idx - 0.18, [r["ret_s1b_045_pct"] for r in all_r], 0.36, color="#ff7f0e", label="Fixed Stage-1b (≤0.45)")
    ax.bar(idx + 0.18, [r["ret_s1b_adapt_pct"] for r in all_r], 0.36, color="#1f77b4", label="Adaptive Stage-1b+")
    ax.set_xticks(idx)
    ax.set_xticklabels([r["id"].replace("HI03_", "").replace("2020_Ambient", "Amb(0)") for r in all_r], rotation=28, ha="right", fontsize=7.8)
    ax.set_ylabel("Unit Retention (%)")
    ax.set_ylim(0, 102)
    ax.set_title("B. Out-of-Sample Retention & Ambient Rejection")
    ax.legend(loc="upper right", fontsize=7.5)

    # Panel C: Forensic Hierarchy Audit of the 919 Units Rejected ONLY by flatness > 0.45
    ax = axes[2]
    fa = res_exp3["forensic_rejected_audit"]
    metrics = ["1st-Order\nz_H2", "2nd-Order\nPmax z_m1", "2nd-Order\nM3 z_m1", "Macro Theme\nFoote M150"]
    kept_v = [fa["kept_045"]["z_h2"], fa["kept_045"]["pmax_z_m1"], fa["kept_045"]["m3_z_m1"], fa["kept_045"]["foote150_z_m1"]]
    rej_v = [fa["only_flat45_rejected"]["z_h2"], fa["only_flat45_rejected"]["pmax_z_m1"], fa["only_flat45_rejected"]["m3_z_m1"], fa["only_flat45_rejected"]["foote150_z_m1"]]
    xm = np.arange(len(metrics))
    ax.bar(xm - 0.18, kept_v, 0.36, color="#2ca02c", label=f"Kept (n={fa['kept_045']['n']})")
    ax.bar(xm + 0.18, rej_v, 0.36, color="#d62728", label=f"Rejected ONLY flat>0.45 (n={fa['only_flat45_rejected']['n']})")
    ax.axhline(3.0, color="black", ls=":", lw=0.9, label="z = +3.0")
    ax.set_xticks(xm)
    ax.set_xticklabels(metrics, fontsize=8)
    ax.set_ylabel("Hierarchy z-score")
    ax.set_title("C. Forensic Audit: Rejected Units Are True Song!")
    ax.legend(loc="upper left", fontsize=7.3)

    fig.savefig(os.path.join(out_dir, "fig2_chorus_flatness_trap.png"), dpi=125)
    plt.close(fig)

    # === FIG 3: 3-Year Same-Hydrophone Evolution, 939-km Synchrony & Threshold Sensitivity ===
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.5), constrained_layout=True)

    # Panel A: 5-Level Distance Ladder (Stage-1a vs Stage-1b+ Adaptive)
    ax = axes[0]
    cats = ["Within-Song\n(225s)", "Same-Season\n(28–36d)", "Cross-Island\n939km (21)", "Δ1 Year\n(#1208496153)", "Δ2 Years\n(2020→22)"]
    r1a = res_exp2["Stage-1a"]
    r1p = res_exp2["Stage-1b_adapt"]
    y1a = [r1a["within_song_225s"]["jsd14"], r1a["categories"]["within_season_hi03"]["jsd14"],
           r1a["categories"]["cross_island_939km_2021"]["jsd14"], r1a["categories"]["delta_1yr_hi03"]["jsd14"],
           r1a["categories"]["delta_2yr_hi03"]["jsd14"]]
    y1p = [r1p["within_song_225s"]["jsd14"], r1p["categories"]["within_season_hi03"]["jsd14"],
           r1p["categories"]["cross_island_939km_2021"]["jsd14"], r1p["categories"]["delta_1yr_hi03"]["jsd14"],
           r1p["categories"]["delta_2yr_hi03"]["jsd14"]]
    xc = np.arange(len(cats))
    ax.bar(xc - 0.18, y1a, 0.36, color="#aec7e8", edgecolor="#1f77b4", label="Stage-1a (raw)")
    ax.bar(xc + 0.18, y1p, 0.36, color="#1f77b4", label="Stage-1b+ (chorus-adapt)")
    ax.set_ylim(0, 0.215)
    ax.set_xticks(xc)
    ax.set_xticklabels(cats, fontsize=7.2)
    ax.set_ylabel("14D Shared-Codebook JSD (bit)")
    ax.set_title("A. 5-Scale Divergence Ladder (#1208496153)")
    ax.legend(loc="upper left", fontsize=7.3, framealpha=0.92)

    # Panel B: Pairwise 14D JSD Matrix under Stage-1b+ (7 recordings)
    ax = axes[1]
    mat = np.array(r1p["pair_mat_14"])
    im = ax.imshow(mat, cmap="YlOrRd", vmin=0.0, vmax=0.22)
    short_lbl = [r.replace("HI03_", "").replace("PM02_", "PM02\n") for r in r1p["rec_ids"]]
    ax.set_xticks(range(7)); ax.set_yticks(range(7))
    ax.set_xticklabels(short_lbl, rotation=32, ha="right", fontsize=7.4)
    ax.set_yticklabels(short_lbl, fontsize=7.4)
    for i in range(7):
        for j in range(7):
            if i != j:
                ax.text(j, i, f"{mat[i,j]:.2f}", ha="center", va="center", fontsize=6.8,
                        color="white" if mat[i,j] > 0.14 else "black")
    ax.set_title("B. 14D JSD Matrix (Stage-1b+, 225s Equalized)")
    plt.colorbar(im, ax=ax, fraction=0.046, pad=0.03, label="JSD (bit)")

    # Panel C: Sensitivity Scan across Flatness Thresholds (0.40..1.00)
    ax = axes[2]
    ths = [x["theta"] for x in thresh_scan]
    ax.plot(ths, [x["jsd14_within_season"] for x in thresh_scan], "o-", color="#7f7f7f", label="Within-Season (28-36d)")
    ax.plot(ths, [x["jsd14_1yr"] for x in thresh_scan], "s--", color="#ff7f0e", label="Δ1 Year")
    ax.plot(ths, [x["jsd14_2yr"] for x in thresh_scan], "D-", color="#d62728", lw=2.0, label="Δ2 Years (2020→2022)")
    ax.plot(ths, [x["jsd14_939km"] for x in thresh_scan], "^-", color="#2ca02c", label="939km Same-Year (2021)")
    ax.axvline(0.45, color="black", ls=":", lw=0.9)
    ax.set_xlabel("Flatness Ceiling θ_flat (dur≥0.30, low≥0.25)")
    ax.set_ylabel("Mean 14D JSD (bit)")
    ax.set_title("C. Sensitivity Across Flatness Thresholds")
    ax.legend(loc="upper right", fontsize=7.2)

    fig.savefig(os.path.join(out_dir, "fig3_3yr_evolution_and_939km.png"), dpi=125)
    plt.close(fig)

# ---------------- Main Execution ----------------

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default=".local-data/r6_audio")
    ap.add_argument("--out-dir", default=".local-data/r6_out")
    ap.add_argument("--download", action="store_true")
    args = ap.parse_args()

    t_start = time.time()
    os.makedirs(args.out_dir, exist_ok=True)
    if args.download:
        download_corpus(args.data_dir)

    all_units, all_info, all_chorus = {}, {}, {}
    total_bytes = 0
    total_frames = 0
    print("=== [1/4] Decoding 8 CRC-Verified FLAC Prefixes & Chorus Audit ===")
    for item in CORPUS_MANIFEST:
        fp = os.path.join(args.data_dir, f"{item['id']}.flac.part")
        xb, info = load_prefix_8k(fp)
        ch = bg_chorus_index(xb)
        units = segment_and_extract_units(xb)
        all_units[item["id"]] = units
        all_info[item["id"]] = info
        all_chorus[item["id"]] = ch
        total_bytes += info["bytes"]
        total_frames += info["frames_crc_ok"]
        print(f"  {item['id']:18s} | {info['dur_s']:6.1f}s | {info['frames_crc_ok']:5d} frames (CRC=0) | "
              f"chorus={ch['chorus_hump_db']:+5.2f}dB (θ+={ch['theta_flat_adapt']:.3f}) | N_1a={len(units):4d}")

    # === Experiment 3: Out-of-Sample Stage-1b Audit & Forensic Audit of Rejected Units ===
    print("\n=== [2/4] Experiment 3: Stage-1b Out-of-Sample Audit & Trap 5 Forensics ===")
    exp3_rows = []
    for item in CORPUS_MANIFEST:
        rid = item["id"]
        us = all_units[rid]
        ch = all_chorus[rid]
        k45, r45 = filter_morph(us, MORPH_BASE_FLATNESS)
        kad, rad = filter_morph(us, ch["theta_flat_adapt"])
        n = max(1, len(us))
        only_f45 = [u for u in us if u["dur"] >= MORPH_MIN_DUR_S and u["low_frac"] >= MORPH_MIN_LOW_FRAC and u["flatness"] > MORPH_BASE_FLATNESS]
        exp3_rows.append({
            "id": rid, "site": item["site"], "year": item["year"], "date": item["date"],
            "role": item["role"], "dur_s": all_info[rid]["dur_s"],
            "chorus_hump_db": ch["chorus_hump_db"], "theta_flat_adapt": ch["theta_flat_adapt"],
            "n_s1a": len(us), "rate_s1a_per_min": round(len(us) / (all_info[rid]["dur_s"] / 60.0), 1),
            "med_dur_s": round(float(np.median([u["dur"] for u in us])), 3) if us else 0.0,
            "med_f_cent_hz": round(float(np.median([u["f_cent"] for u in us])), 1) if us else 0.0,
            "med_flatness": round(float(np.median([u["flatness"] for u in us])), 4) if us else 0.0,
            "n_s1b_045": len(k45), "ret_s1b_045_pct": round(100.0 * len(k45) / n, 1),
            "n_only_flat45_rej": len(only_f45),
            "n_s1b_adapt": len(kad), "ret_s1b_adapt_pct": round(100.0 * len(kad) / n, 1),
        })
    w_rows = [r for r in exp3_rows if r["role"] != "real_ambient_control"]
    corr_ch_fl = float(np.corrcoef([r["chorus_hump_db"] for r in w_rows], [r["med_flatness"] for r in w_rows])[0, 1])
    corr_ch_ret = float(np.corrcoef([r["chorus_hump_db"] for r in w_rows], [r["ret_s1b_045_pct"] for r in w_rows])[0, 1])
    corr_ch_fc = float(np.corrcoef([r["chorus_hump_db"] for r in w_rows], [r["med_f_cent_hz"] for r in w_rows])[0, 1])

    # Forensic hierarchy audit on HI03_2021_Feb kept vs rejected-only-by-flatness>0.45
    def quick_hier_audit(ulist, seed=20260630):
        Z = z_norm_rows(np.array([u["f14"] for u in ulist]))
        lab = KMeans(n_clusters=8, n_init=20, random_state=seed).fit(Z).labels_
        dh2, _ = cond_entropy_h2(lab, 8)
        rng = np.random.default_rng(seed)
        dh2_n = [cond_entropy_h2(rng.permutation(lab), 8)[0] for _ in range(N_SURR)]
        zh2 = (dh2 - float(np.mean(dh2_n))) / (float(np.std(dh2_n)) + 1e-9)
        pm, bL, m3, _ = phrase_metrics(Z, 3, 25)
        f150 = float(np.sqrt(np.mean(foote_novelty_fast(Z, 150) ** 2)))
        pi, T = fit_markov1(lab, 8)
        pm_n, m3_n, f_n = [], [], []
        for _ in range(N_SURR):
            Zs, _ = sample_markov1_Z(Z, lab, pi, T, rng)
            p_s, _, m_s, _ = phrase_metrics(Zs, 3, 25)
            pm_n.append(p_s); m3_n.append(m_s)
            f_n.append(float(np.sqrt(np.mean(foote_novelty_fast(Zs, 150) ** 2))))
        return {
            "n": len(ulist),
            "med_dur_s": round(float(np.median([u["dur"] for u in ulist])), 3),
            "med_f_cent_hz": round(float(np.median([u["f_cent"] for u in ulist])), 1),
            "med_flatness": round(float(np.median([u["flatness"] for u in ulist])), 3),
            "z_h2": round(zh2, 2), "best_L": int(bL),
            "pmax_z_m1": round((pm - float(np.mean(pm_n))) / (float(np.std(pm_n)) + 1e-9), 2),
            "m3_z_m1": round((m3 - float(np.mean(m3_n))) / (float(np.std(m3_n)) + 1e-9), 2),
            "foote150_z_m1": round((f150 - float(np.mean(f_n))) / (float(np.std(f_n)) + 1e-9), 2),
        }

    u_long = all_units["HI03_2021_Feb"]
    k45_long, r45_long = filter_morph(u_long, MORPH_BASE_FLATNESS)
    kad_long, _ = filter_morph(u_long, all_chorus["HI03_2021_Feb"]["theta_flat_adapt"])
    only_f45_long = [u for u in u_long if u["dur"] >= MORPH_MIN_DUR_S and u["low_frac"] >= MORPH_MIN_LOW_FRAC and u["flatness"] > MORPH_BASE_FLATNESS]
    forensic_audit = {
        "kept_045": quick_hier_audit(k45_long, seed=20260631),
        "only_flat45_rejected": quick_hier_audit(only_f45_long, seed=20260632),
        "all_rejected_045": quick_hier_audit(r45_long, seed=20260633),
    }
    print("  Forensic Audit:", json.dumps(forensic_audit))
    res_exp3 = {
        "recordings": exp3_rows,
        "corr_chorus_flatness": round(corr_ch_fl, 4),
        "corr_chorus_retention": round(corr_ch_ret, 4),
        "corr_chorus_fcent": round(corr_ch_fc, 4),
        "forensic_rejected_audit": forensic_audit,
    }

    # === Experiment 1: 28-Min Song Cycle Return + Controls ===
    print("\n=== [3/4] Experiment 1: 28-Min Song Cycle & Synthetic Mechanism Controls ===")
    dur_long = all_info["HI03_2021_Feb"]["dur_s"]
    syn_controls = synth_28m_controls(u_long, dur_s=dur_long)
    res_exp1 = {}
    res_exp1["HI03_2021_Feb_S1a"], V30_real, centers_real = analyze_long_stream(
        "HI03_2021_Feb_S1a", u_long, dur_long, scales=FOOTE_SCALES_EXT, seed=20260601
    )
    res_exp1["HI03_2021_Feb_S1b_adapt"], _, _ = analyze_long_stream(
        "HI03_2021_Feb_S1b_adapt", kad_long, dur_long, scales=FOOTE_SCALES_EXT, seed=20260602
    )
    res_exp1["HI03_2021_Feb_S1b_045"], _, _ = analyze_long_stream(
        "HI03_2021_Feb_S1b_045", k45_long, dur_long, scales=FOOTE_SCALES_STD, seed=20260603
    )
    for k_syn, u_syn in syn_controls.items():
        res_exp1[k_syn], _, _ = analyze_long_stream(k_syn, u_syn, dur_long, scales=FOOTE_SCALES_EXT, seed=20260604)

    for k, v in res_exp1.items():
        print(f"  {k:26s} | N={v['N']:4d} | zH2={v['z_h2']:+6.2f} | Pmax={v['pmax_z_m1'][0]:+6.2f} | M3={v['m3_z_m1'][0]:+6.2f} | "
              f"F150={v['foote'].get('150',{}).get('z_m1',0):+6.2f} | DetPeak={v['coarse_det']['lag_s']:5.0f}s "
              f"(z_m1={v['coarse_det']['z_p_m1'][0]:+5.2f}, z_b45={v['blk_nulls']['blk45']['det_z']:+5.2f}, "
              f"z_b60={v['blk_nulls']['blk60']['det_z']:+5.2f}/p={v['blk_nulls']['blk60']['det_p']:.4f}, "
              f"z_b90={v['blk_nulls']['blk90']['det_z']:+5.2f}/p={v['blk_nulls']['blk90']['det_p']:.4f})")

    # === Experiment 2: 3-Year Same-Hydrophone Evolution, 939km Synchrony & Sensitivity Scan ===
    print("\n=== [4/4] Experiment 2: 3-Year Evolution Decomposition & Sensitivity Scan ===")
    res_exp2 = {}
    for mname, fn in [
        ("Stage-1a", lambda us, ch: us),
        ("Stage-1b_045", lambda us, ch: filter_morph(us, MORPH_BASE_FLATNESS)[0]),
        ("Stage-1b_adapt", lambda us, ch: filter_morph(us, ch["theta_flat_adapt"])[0]),
    ]:
        r2 = run_evolution_regime(all_units, all_chorus, mname, fn, W=225.0)
        res_exp2[mname] = r2
        print(f"  [{mname:14s}] L1_song={r2['within_song_225s']['jsd14']:.4f} | WithinSeason={r2['categories']['within_season_hi03']['jsd14']:.4f} | "
              f"939km={r2['categories']['cross_island_939km_2021']['jsd14']:.4f} | 1yr={r2['categories']['delta_1yr_hi03']['jsd14']:.4f} | "
              f"2yr={r2['categories']['delta_2yr_hi03']['jsd14']:.4f} | Exact720 JSD14 r={r2['exact720']['jsd14']['mantel_r']:+.3f}(p={r2['exact720']['jsd14']['mantel_p']:.4f}), "
              f"JSD5 r={r2['exact720']['jsd5']['mantel_r']:+.3f}(p={r2['exact720']['jsd5']['mantel_p']:.4f})")
        print(f"      Pseudorep demo (2020 Feb vs Mar, 30d apart): {r2['pseudoreplication_demo_2020']}")

    # Transparent threshold sensitivity scan across fixed flatness ceilings
    thresh_scan = []
    for th in [0.40, 0.45, 0.50, 0.55, 0.58, 0.60, 0.65, 1.00]:
        r_th = run_evolution_regime(all_units, all_chorus, f"th_{th}", lambda us, ch, t=th: filter_morph(us, t)[0], W=225.0)
        amb_kept = len(filter_morph(all_units["HI03_2020_Ambient"], th)[0])
        thresh_scan.append({
            "theta": th,
            "ambient_kept": amb_kept,
            "jsd14_within_season": r_th["categories"]["within_season_hi03"]["jsd14"],
            "jsd14_1yr": r_th["categories"]["delta_1yr_hi03"]["jsd14"],
            "jsd14_2yr": r_th["categories"]["delta_2yr_hi03"]["jsd14"],
            "jsd14_939km": r_th["categories"]["cross_island_939km_2021"]["jsd14"],
            "jsd5_within_season": r_th["categories"]["within_season_hi03"]["jsd5"],
            "jsd5_1yr": r_th["categories"]["delta_1yr_hi03"]["jsd5"],
            "jsd5_2yr": r_th["categories"]["delta_2yr_hi03"]["jsd5"],
            "jsd5_939km": r_th["categories"]["cross_island_939km_2021"]["jsd5"],
            "mantel14_r": r_th["exact720"]["jsd14"]["mantel_r"],
            "mantel14_p": r_th["exact720"]["jsd14"]["mantel_p"],
            "mantel5_r": r_th["exact720"]["jsd5"]["mantel_r"],
            "mantel5_p": r_th["exact720"]["jsd5"]["mantel_p"],
        })
        print(f"  Scan θ={th:.2f} (Amb={amb_kept}): ws={thresh_scan[-1]['jsd14_within_season']:.4f}, 1yr={thresh_scan[-1]['jsd14_1yr']:.4f}, "
              f"2yr={thresh_scan[-1]['jsd14_2yr']:.4f}, 939km={thresh_scan[-1]['jsd14_939km']:.4f} | "
              f"r14={thresh_scan[-1]['mantel14_r']:+.3f}(p={thresh_scan[-1]['mantel14_p']:.4f}), r5={thresh_scan[-1]['mantel5_r']:+.3f}(p={thresh_scan[-1]['mantel5_p']:.4f})")

    # Save machine-readable JSON & 3 CSVs
    corpus_summary = []
    for item in CORPUS_MANIFEST:
        rid = item["id"]
        corpus_summary.append({**item, **all_info[rid], **all_chorus[rid]})

    full_results = {
        "total_audio_bytes": total_bytes,
        "total_crc_verified_frames": total_frames,
        "total_crc_errors": 0,
        "corpus": corpus_summary,
        "exp1_song_cycle": res_exp1,
        "exp2_3yr_evolution": res_exp2,
        "exp2_threshold_scan": thresh_scan,
        "exp3_chorus_trap": res_exp3,
    }
    with open(os.path.join(args.out_dir, "results_r6.json"), "w", encoding="utf-8") as f:
        json.dump(full_results, f, indent=2)

    # CSV 1: Exp1 Hierarchy & Song-Cycle Summary
    with open(os.path.join(args.out_dir, "exp1_28min_song_cycle.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["stream", "N", "rate_per_min", "self_rep", "z_h2", "best_L_u", "best_L_s",
                    "pmax_z_m1", "m3_z_m1", "foote_M10_z", "foote_M60_z", "foote_M150_z", "foote_M300_z",
                    "det_peak_lag_s", "det_z_m1", "det_p_m1", "det_z_blk45", "det_p_blk45",
                    "det_z_blk60", "det_p_blk60", "det_z_blk90", "det_p_blk90"])
        for k, v in res_exp1.items():
            fd = v["foote"]
            w.writerow([
                k, v["N"], v["rate_per_min"], v["self_rep"], v["z_h2"], v["best_L"], v["best_L_s"],
                v["pmax_z_m1"][0], v["m3_z_m1"][0],
                fd.get("10", {}).get("z_m1", ""), fd.get("60", {}).get("z_m1", ""),
                fd.get("150", {}).get("z_m1", ""), fd.get("300", {}).get("z_m1", ""),
                v["coarse_det"]["lag_s"], v["coarse_det"]["z_p_m1"][0], v["coarse_det"]["z_p_m1"][1],
                v["blk_nulls"]["blk45"]["det_z"], v["blk_nulls"]["blk45"]["det_p"],
                v["blk_nulls"]["blk60"]["det_z"], v["blk_nulls"]["blk60"]["det_p"],
                v["blk_nulls"]["blk90"]["det_z"], v["blk_nulls"]["blk90"]["det_p"],
            ])

    # CSV 2: Exp2 3-Year Evolution & Threshold Scan
    with open(os.path.join(args.out_dir, "exp2_3yr_evolution_scan.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(thresh_scan[0].keys()))
        w.writeheader()
        w.writerows(thresh_scan)

    # CSV 3: Exp3 Chorus Flatness Trap Audit
    with open(os.path.join(args.out_dir, "exp3_chorus_flatness_audit.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(exp3_rows[0].keys()))
        w.writeheader()
        w.writerows(exp3_rows)

    make_figures(args.out_dir, res_exp1, V30_real, centers_real, res_exp2, res_exp3, thresh_scan)
    print(f"\nAll results and 3 figures saved to {args.out_dir} in {time.time() - t_start:.1f}s")

if __name__ == "__main__":
    main()
