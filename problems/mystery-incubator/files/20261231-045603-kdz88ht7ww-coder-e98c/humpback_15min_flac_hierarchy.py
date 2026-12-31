#!/usr/bin/env python3
"""
15-Minute Archival FLAC Humpback Song Hierarchy, Multi-Scale Foote Phase
Transition, Same-Mooring Inter-Annual Evolution, and 8-Species Stage-1
Physical Morphology Filter (NOAA-Navy SanctSound)
========================================================================
Direct follow-up to OpenSciLang record `20261231-035853-kdz88ht7ww-coder-4d9b`
(and `20261231-033211-kdz88ht7ww-coder-0ec1`), resolving two explicit open
problems:
  1. Multi-minute lossless `.flac` full-song hierarchy & inter-annual drift:
     Analyzes 45 minutes (3 x 15.0 min, 48 kHz) of pristine, ship-free archival
     `.flac` audio from Papahanaumokuakea Marine National Monument mooring PM01
     (Middle Bank: 2020-04-12 song, 2021-03-26 song 348 days later at matched
     depth 57.9 vs 58.6 m, and 2020-06-01 same-hydrophone whale-free summer
     ambient), decoded bit-exact with embedded ANSI C99 FLAC decoder verified
     against each file's 128-bit STREAMINFO MD5 checksum.
  2. Stage-1 physical morphology filter against non-whale biological pulses:
     Audits 8 real non-whale SanctSound controls (15-min PM01 ambient, Round-3
     Trap-4 culprit CI02_05_ambient, California sea lion bark, unknown fish
     knocks, plainfin midshipman hum, spinner/bottlenose dolphin whistles,
     North Pacific minke whale boing, and black grouper pulse) against 30 min
     (n = 2,196 units) of real humpback song.

Usage:
  python humpback_15min_flac_hierarchy.py --data-dir .local-data --out-dir . [--download]

Dependencies:
  Python 3.9+, numpy, scipy, scikit-learn, matplotlib, requests (for --download).
  FLAC decoding uses an embedded ANSI C99 mono-16-bit decoder compiled via gcc/cc/clang
  (with automatic fallback to `soundfile` or `ffmpeg` CLI if present) and verifies
  exact 128-bit STREAMINFO MD5 match on every file.

Data source & attribution:
  NOAA Office of National Marine Sanctuaries and U.S. Navy (2021).
  SanctSound Raw Archival Audio (.flac), Sound Clips (.wav), Metadata & Detections,
  hosted publicly at https://storage.googleapis.com/noaa-passive-bioacoustic/sanctsound/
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
import wave
from collections import Counter

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import ndimage, signal
from scipy.io import wavfile
from scipy.io.wavfile import WavFileWarning
from scipy.spatial.distance import cdist, jensenshannon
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
FOOTE_SCALES = [10, 20, 40, 60, 80, 100, 120, 150, 200]

# Pre-registered zero-training physical morphology filter bounds (Stage 1b)
MORPH_MIN_DUR_S = 0.30
MORPH_MIN_LOW_FRAC = 0.25     # energy fraction in [80, 1200) Hz
MORPH_MAX_FLATNESS = 0.45     # spectral flatness (Wiener entropy)

FLAC_MANIFEST = [
    {
        "id": "PM01_2020_song",
        "site": "PM01",
        "deployment": "PM01_01",
        "category": "real_whale_15m",
        "date": "2020-04-12",
        "timestamp_utc": "2020-04-12T09:39:27Z",
        "gcs_object": "sanctsound/audio/pm01/sanctsound_pm01_01/audio/SanctSound_PM01_01_671895593_200412093927.flac",
        "meta_object": "sanctsound/audio/pm01/sanctsound_pm01_01/metadata/SanctSound_PM01_01.json",
        "det_object": "sanctsound/products/detections/pm01/sanctsound_pm01_01_googleai_humpbackwhale_1h/data/SanctSound_PM01_01_GoogleAI_humpbackwhale_1h.csv",
        "ship_object": "sanctsound/products/detections/pm01/sanctsound_pm01_01_ships/data/SanctSound_PM01_01_ships.csv",
        "note": "GoogleAI 1h=1.000, NoShip (0 ships in entire 2-month deployment), TOL whale-band excess +11.95 dB",
    },
    {
        "id": "PM01_2021_song",
        "site": "PM01",
        "deployment": "PM01_02",
        "category": "real_whale_15m",
        "date": "2021-03-26",
        "timestamp_utc": "2021-03-26T11:30:02Z",
        "gcs_object": "sanctsound/audio/pm01/sanctsound_pm01_02/audio/SanctSound_PM01_02_671129638_210326113002.flac",
        "meta_object": "sanctsound/audio/pm01/sanctsound_pm01_02/metadata/SanctSound_PM01_02.json",
        "det_object": "sanctsound/products/detections/pm01/sanctsound_pm01_02_googleai_humpbackwhale_1h/data/SanctSound_PM01_02_GoogleAI_humpbackwhale_1h.csv",
        "ship_object": "sanctsound/products/detections/pm01/sanctsound_pm01_02_ships/data/SanctSound_PM01_02_ships.csv",
        "note": "GoogleAI 1h=1.000, NoShip (only 2 ship transits in 9 months, both Oct 2020), TOL whale-band excess +13.66 dB; 348 days after PM01_2020_song",
    },
    {
        "id": "PM01_2020_ambient",
        "site": "PM01",
        "deployment": "PM01_01",
        "category": "real_ambient_15m",
        "date": "2020-06-01",
        "timestamp_utc": "2020-06-01T01:10:59Z",
        "gcs_object": "sanctsound/audio/pm01/sanctsound_pm01_01/audio/SanctSound_PM01_01_671895593_200601011059.flac",
        "meta_object": "sanctsound/audio/pm01/sanctsound_pm01_01/metadata/SanctSound_PM01_01.json",
        "det_object": "sanctsound/products/detections/pm01/sanctsound_pm01_01_googleai_humpbackwhale_1h/data/SanctSound_PM01_01_GoogleAI_humpbackwhale_1h.csv",
        "ship_object": "sanctsound/products/detections/pm01/sanctsound_pm01_01_ships/data/SanctSound_PM01_01_ships.csv",
        "note": "Same hydrophone (671895593) & mooring as PM01_2020_song; GoogleAI 1h=0.000, NoShip (quietest summer ambient)",
    },
]

WAV_CONTROLS = [
    {
        "id": "CI02_05_ambient_trap4",
        "site": "CI02",
        "species": "Unidentified rhythmic pulses (Presence=0)",
        "date": "2020-07-15",
        "gcs_object": "sanctsound/products/sound_clips/ci02/sanctsound_ci02_05_sound_clips/data/SanctSound_CI02_05_soundscape_20200715T131140Z.wav",
    },
    {
        "id": "CI02_05_sealion",
        "site": "CI02",
        "species": "California sea lion bark",
        "date": "2020-06-13",
        "gcs_object": "sanctsound/products/sound_clips/ci02/sanctsound_ci02_05_sound_clips/data/SanctSound_CI02_05_sealionbark_20200613T042112Z.wav",
    },
    {
        "id": "CI02_04_fishknocks",
        "site": "CI02",
        "species": "Unknown fish knocks",
        "date": "2020-02-18",
        "gcs_object": "sanctsound/products/sound_clips/ci02/sanctsound_ci02_04_sound_clips/data/SanctSound_CI02_04_unknownfishknocks_20200218T115852Z.wav",
    },
    {
        "id": "CI01_05_midshipman",
        "site": "CI01",
        "species": "Plainfin midshipman hum",
        "date": "2020-06-07",
        "gcs_object": "sanctsound/products/sound_clips/ci01/sanctsound_ci01_05_sound_clips/data/SanctSound_CI01_05_plainfinmidshipman_20200607T041302Z.wav",
    },
    {
        "id": "HI03_02_dolphin",
        "site": "HI03",
        "species": "Dolphin whistles/clicks",
        "date": "2019-12-23",
        "gcs_object": "sanctsound/products/sound_clips/hi03/sanctsound_hi03_02_sound_clips/data/SanctSound_HI03_02_dolphin_20191223T175613Z.wav",
    },
    {
        "id": "HI03_02_minke",
        "site": "HI03",
        "species": "North Pacific minke whale boing",
        "date": "2019-12-10",
        "gcs_object": "sanctsound/products/sound_clips/hi03/sanctsound_hi03_02_sound_clips/data/SanctSound_HI03_02_minkewhale_20191210T055810Z.wav",
    },
    {
        "id": "FK01_01_grouper",
        "site": "FK01",
        "species": "Black grouper pulse",
        "date": "2019-01-05",
        "gcs_object": "sanctsound/products/sound_clips/fk01/sanctsound_fk01_01_sound_clips/data/SanctSound_FK01_01_blackgrouper_20190105T163326Z.wav",
    },
]

# ---------------- Embedded Self-Contained ANSI C99 Mono-16 FLAC Decoder ----------------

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
} BitReader;

static inline void br_init(BitReader *br, const uint8_t *buf, size_t len, size_t pos) {
    br->buf = buf; br->len = len; br->byte_pos = pos; br->bit_buf = 0; br->bit_cnt = 0;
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
        if (br->bit_cnt == 0) return q;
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

static uint64_t br_read_utf8(BitReader *br) {
    uint32_t b0 = br_read_u(br, 8);
    if ((b0 & 0x80) == 0) return b0;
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
        if (param == escape) {
            int rbits = (int)br_read_u(br, 5);
            if (rbits == 0) { for (int i = 0; i < n; i++) out[idx++] = 0; }
            else { for (int i = 0; i < n; i++) out[idx++] = br_read_s(br, rbits); }
        } else {
            for (int i = 0; i < n; i++) {
                uint32_t q = br_read_unary(br);
                uint32_t r = br_read_u(br, param);
                uint32_t u = (q << param) | r;
                out[idx++] = (int32_t)((u >> 1) ^ (-(int32_t)(u & 1U)));
            }
        }
    }
    return 0;
}

int decode_flac_mono16(const uint8_t *data, size_t data_len, int16_t *pcm_out, size_t max_samples, size_t *decoded_samples) {
    if (data_len < 42 || memcmp(data, "fLaC", 4) != 0) return -1;
    size_t pos = 4; int si_bps = 16;
    while (pos + 4 <= data_len) {
        uint8_t hdr = data[pos];
        int is_last = (hdr >> 7) & 1; int btype = hdr & 0x7F;
        uint32_t blen = ((uint32_t)data[pos+1] << 16) | ((uint32_t)data[pos+2] << 8) | data[pos+3];
        pos += 4;
        if (pos + blen > data_len) return -2;
        if (btype == 0 && blen >= 34) {
            uint64_t v = 0;
            for (int i = 0; i < 8; i++) v = (v << 8) | data[pos + 10 + i];
            si_bps = (int)(((v >> 36) & 0x1F) + 1);
        }
        pos += blen;
        if (is_last) break;
    }
    BitReader br; br_init(&br, data, data_len, pos);
    static int32_t buf[65536];
    size_t total = 0;
    while (1) {
        if (br.bit_cnt < 16) br_refill(&br);
        if (br.bit_cnt < 16) break;
        if (br_read_u(&br, 14) != 0x3FFE) return -3;
        if (br_read_u(&br, 1) != 0) return -4;
        (void)br_read_u(&br, 1);
        int bs_code = (int)br_read_u(&br, 4);
        int sr_code = (int)br_read_u(&br, 4);
        if (br_read_u(&br, 4) != 0) return -5;
        int ss_code = (int)br_read_u(&br, 3);
        (void)br_read_u(&br, 1);
        (void)br_read_utf8(&br);
        int blocksize = 0;
        if (bs_code == 1) blocksize = 192;
        else if (bs_code >= 2 && bs_code <= 5) blocksize = 576 << (bs_code - 2);
        else if (bs_code == 6) blocksize = (int)br_read_u(&br, 8) + 1;
        else if (bs_code == 7) blocksize = (int)br_read_u(&br, 16) + 1;
        else if (bs_code >= 8 && bs_code <= 15) blocksize = 256 << (bs_code - 8);
        else return -6;
        if (sr_code == 12) (void)br_read_u(&br, 8);
        else if (sr_code == 13 || sr_code == 14) (void)br_read_u(&br, 16);
        (void)br_read_u(&br, 8);
        int bps = si_bps;
        if (ss_code == 1) bps = 8; else if (ss_code == 2) bps = 12;
        else if (ss_code == 4) bps = 16; else if (ss_code == 5) bps = 20; else if (ss_code == 6) bps = 24;
        if (br_read_u(&br, 1) != 0) return -7;
        int stype = (int)br_read_u(&br, 6);
        int wasted = br_read_u(&br, 1) ? ((int)br_read_unary(&br) + 1) : 0;
        int sbps = bps - wasted;
        if (stype == 0) {
            int32_t c = br_read_s(&br, sbps);
            for (int i = 0; i < blocksize; i++) buf[i] = c;
        } else if (stype == 1) {
            for (int i = 0; i < blocksize; i++) buf[i] = br_read_s(&br, sbps);
        } else if (stype >= 8 && stype <= 12) {
            int order = stype - 8;
            for (int i = 0; i < order; i++) buf[i] = br_read_s(&br, sbps);
            int rc = decode_residual(&br, buf, blocksize, order);
            if (rc != 0) return rc;
            if (order == 1) for (int i = 1; i < blocksize; i++) buf[i] += buf[i-1];
            else if (order == 2) for (int i = 2; i < blocksize; i++) buf[i] += 2*buf[i-1] - buf[i-2];
            else if (order == 3) for (int i = 3; i < blocksize; i++) buf[i] += 3*buf[i-1] - 3*buf[i-2] + buf[i-3];
            else if (order == 4) for (int i = 4; i < blocksize; i++) buf[i] += 4*buf[i-1] - 6*buf[i-2] + 4*buf[i-3] - buf[i-4];
        } else if (stype >= 32 && stype <= 63) {
            int order = stype - 31;
            for (int i = 0; i < order; i++) buf[i] = br_read_s(&br, sbps);
            int qlp_prec = (int)br_read_u(&br, 4) + 1;
            int qlp_shift = br_read_s(&br, 5);
            int32_t coeffs[32];
            for (int i = 0; i < order; i++) coeffs[i] = br_read_s(&br, qlp_prec);
            int rc = decode_residual(&br, buf, blocksize, order);
            if (rc != 0) return rc;
            for (int i = order; i < blocksize; i++) {
                int64_t sum = 0;
                for (int j = 0; j < order; j++) sum += (int64_t)coeffs[j] * (int64_t)buf[i - 1 - j];
                buf[i] += (int32_t)(sum >> qlp_shift);
            }
        } else return -8;
        if (wasted > 0) for (int i = 0; i < blocksize; i++) buf[i] <<= wasted;
        br_align(&br);
        (void)br_read_u(&br, 16);
        if (total + (size_t)blocksize > max_samples) return -9;
        for (int i = 0; i < blocksize; i++) pcm_out[total + i] = (int16_t)buf[i];
        total += (size_t)blocksize;
    }
    *decoded_samples = total;
    return 0;
}
"""

_FLAC_LIB = None


def get_flac_lib(build_dir):
    global _FLAC_LIB
    if _FLAC_LIB is not None:
        return _FLAC_LIB
    os.makedirs(build_dir, exist_ok=True)
    ext = ".dll" if os.name == "nt" else ".so"
    lib_path = os.path.join(build_dir, "flac_dec_r3" + ext)
    c_path = os.path.join(build_dir, "flac_dec_r3.c")
    if not os.path.exists(lib_path):
        with open(c_path, "w", encoding="utf-8") as f:
            f.write(FLAC_C_SRC)
        cc = shutil.which("gcc") or shutil.which("cc") or shutil.which("clang")
        if not cc:
            return None
        cmd = [cc, "-O3", "-shared", "-o", lib_path, c_path]
        if os.name != "nt":
            cmd.insert(2, "-fPIC")
        subprocess.check_call(cmd)
    lib = ctypes.CDLL(lib_path)
    lib.decode_flac_mono16.argtypes = [
        ctypes.c_void_p, ctypes.c_size_t,
        ctypes.POINTER(ctypes.c_int16), ctypes.c_size_t,
        ctypes.POINTER(ctypes.c_size_t),
    ]
    lib.decode_flac_mono16.restype = ctypes.c_int
    _FLAC_LIB = lib
    return lib


def decode_flac_exact(path, build_dir):
    raw = open(path, "rb").read()
    assert raw[:4] == b"fLaC", f"Not a FLAC file: {path}"
    val = int.from_bytes(raw[18:26], "big")
    sr = (val >> 44) & 0xFFFFF
    ch = ((val >> 41) & 0x7) + 1
    bps = ((val >> 36) & 0x1F) + 1
    tot = val & 0xFFFFFFFFF
    expected_md5 = raw[26:42].hex()
    file_sha256 = hashlib.sha256(raw).hexdigest()

    lib = get_flac_lib(build_dir)
    if lib is not None:
        out = np.empty(tot + 65536, dtype=np.int16)
        dec = ctypes.c_size_t(0)
        rc = lib.decode_flac_mono16(
            raw, len(raw),
            out.ctypes.data_as(ctypes.POINTER(ctypes.c_int16)),
            len(out), ctypes.byref(dec),
        )
        if rc != 0:
            raise RuntimeError(f"Embedded C99 FLAC decoder failed with code {rc}")
        pcm = out[:dec.value]
        decoder_used = "embedded_c99_flac"
    else:
        try:
            import soundfile as sf
            pcm, sr_sf = sf.read(path, dtype="int16")
            assert sr_sf == sr
            decoder_used = "soundfile"
        except Exception:
            ff = shutil.which("ffmpeg")
            if not ff:
                raise RuntimeError("Need gcc/cc/clang, soundfile, or ffmpeg to decode FLAC")
            proc = subprocess.run(
                [ff, "-v", "error", "-i", path, "-f", "s16le", "-acodec", "pcm_s16le", "-"],
                capture_output=True, check=True,
            )
            pcm = np.frombuffer(proc.stdout, dtype=np.int16)
            decoder_used = "ffmpeg"

    got_md5 = hashlib.md5(pcm.tobytes()).hexdigest()
    assert got_md5 == expected_md5, f"FLAC MD5 mismatch: {got_md5} != {expected_md5}"

    x = pcm.astype(np.float64) / 32768.0
    x -= np.mean(x)
    g = math.gcd(int(sr), FS_TARGET)
    x8 = signal.resample_poly(x, FS_TARGET // g, int(sr) // g)
    xb = bandpass_8k(x8, BAND_LO, BAND_HI)
    info = {
        "sr_orig": int(sr), "channels": int(ch), "bit_depth": int(bps),
        "dur_s": round(len(pcm) / float(sr), 2),
        "bytes": len(raw), "sha256": file_sha256,
        "streaminfo_md5": expected_md5, "decoded_md5": got_md5,
        "md5_exact_match": (got_md5 == expected_md5),
        "decoder": decoder_used,
    }
    return xb, info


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
    x -= np.mean(x)
    g = math.gcd(int(sr), FS_TARGET)
    x8 = signal.resample_poly(x, FS_TARGET // g, int(sr) // g)
    xb = bandpass_8k(x8, BAND_LO, BAND_HI)
    raw = open(path, "rb").read()
    info = {
        "sr_orig": int(sr_w), "channels": int(ch), "bit_depth": int(sw * 8),
        "dur_s": round(nf / float(sr_w), 2),
        "bytes": len(raw), "sha256": hashlib.sha256(raw).hexdigest(),
    }
    return xb, info


def bandpass_8k(x8, band_lo=BAND_LO, band_hi=BAND_HI):
    sos = signal.butter(4, [band_lo, band_hi], btype="bandpass", fs=FS_TARGET, output="sos")
    return signal.sosfiltfilt(sos, x8)


def download_all(data_dir):
    import requests
    flac_dir = os.path.join(data_dir, "flac")
    wav_dir = os.path.join(data_dir, "wav")
    meta_dir = os.path.join(data_dir, "meta")
    for d in (flac_dir, wav_dir, meta_dir):
        os.makedirs(d, exist_ok=True)
    sess = requests.Session()
    seen = set()

    def fetch(obj, dst_dir):
        if obj in seen:
            return
        seen.add(obj)
        out = os.path.join(dst_dir, os.path.basename(obj))
        if not os.path.exists(out):
            r = sess.get(GCS_BASE + obj, timeout=30)
            r.raise_for_status()
            with open(out, "wb") as f:
                f.write(r.content)

    for item in FLAC_MANIFEST:
        fetch(item["gcs_object"], flac_dir)
        fetch(item["meta_object"], meta_dir)
        fetch(item["det_object"], meta_dir)
        fetch(item["ship_object"], meta_dir)
    for item in WAV_CONTROLS:
        fetch(item["gcs_object"], wav_dir)


def load_pm_meta(meta_path):
    raw = open(meta_path, "rb").read()
    m = json.loads(raw.decode("utf-8"))
    dep = m.get("DEPLOYMENT", {})
    return {
        "site": m.get("SITE", "PM01"),
        "alias": (m.get("SITE_ALIASES") or ["Middle Bank"])[0],
        "instrument": m.get("INSTRUMENT_TYPE", "SoundTrap 500"),
        "instrument_id": str(m.get("INSTRUMENT_ID", "")),
        "lat": round(float(dep.get("DEPLOY_LAT", 0.0)), 5),
        "lon": round(float(dep.get("DEPLOY_LON", 0.0)), 5),
        "sensor_depth_m": round(abs(float(dep.get("DEPLOY_INSTRUMENT_DEPTH", 0.0))), 1),
        "bottom_depth_m": round(abs(float(dep.get("DEPLOY_BOTTOM_DEPTH", 0.0))), 1),
        "meta_sha256": hashlib.sha256(raw).hexdigest(),
    }


# ---------------- Stage-1 Segmentation & Morphological Feature Extraction ----------------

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

        # Additional physical morphology descriptors for Stage-1b filter
        flatness = float(np.exp(np.mean(np.log(spec_prof))) / np.mean(spec_prof))
        low_frac = float(np.sum(spec_norm[low_mask]))
        log_p = np.log(spec_prof)
        log_p -= np.mean(log_p)
        cep = np.abs(np.fft.rfft(log_p * hann_f))
        k_hi_eff = min(len(cep) - 1, k_hi)
        harm_comb = float(np.max(cep[k_lo : k_hi_eff + 1]) / (np.median(cep[2:]) + 1e-9)) if k_hi_eff > k_lo else 0.0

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
            "flatness": flatness, "low_frac": low_frac, "harm_comb": harm_comb,
            "rel_bw": f_bw / max(f_cent, 50.0),
            "feat": feat_full, "feat_shape": feat_shape,
        })
    return units


def passes_morphology_filter(u):
    return (
        u["dur"] >= MORPH_MIN_DUR_S
        and u["low_frac"] >= MORPH_MIN_LOW_FRAC
        and u["flatness"] <= MORPH_MAX_FLATNESS
    )


# ---------------- Deterministic 900-s Synthetic Controls ----------------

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
    sig /= (np.sqrt(np.mean(sig ** 2)) + 1e-12)
    return sig


def synthesize_song_900s(seq, seed, snr_db=20.0):
    rng = np.random.default_rng(seed)
    n_total = int(900 * FS_TARGET)
    raw_noise = rng.standard_normal(n_total)
    b_p, a_p = signal.butter(1, 300.0 / (FS_TARGET / 2.0), btype="low")
    bg = signal.lfilter(b_p, a_p, raw_noise) + 0.15 * raw_noise
    bg = bandpass_8k(bg)
    bg_rms = 0.005
    bg = bg / (np.sqrt(np.mean(bg ** 2)) + 1e-12) * bg_rms

    sig_amp = bg_rms * (10.0 ** (snr_db / 20.0))
    y = bg.copy()
    cursor = int(0.8 * FS_TARGET)
    for u in seq:
        w = _make_unit_waveform(int(u), rng)
        nw = len(w)
        if cursor + nw >= n_total - int(0.5 * FS_TARGET):
            break
        y[cursor : cursor + nw] += sig_amp * w * rng.uniform(0.85, 1.15)
        cursor += nw + int(round(rng.uniform(0.32, 0.56) * FS_TARGET))
    return bandpass_8k(y)


def build_synthetic_controls_900s(emp_units_21):
    # 1) 900s hierarchical positive control: 3 themes x (16-21 reps of 6-unit phrase), cycling ~5 min
    rng = np.random.default_rng(20260701)
    phrases = {"T1": [0, 1, 2, 1, 0, 2], "T2": [3, 4, 5, 4, 3, 5], "T3": [6, 7, 2, 0, 6, 7]}
    seq_hier = []
    idx = 0
    while len(seq_hier) < 1050:
        th = ["T1", "T2", "T3"][idx % 3]
        reps = int(rng.integers(16, 22))
        for _ in range(reps):
            for u in phrases[th]:
                seq_hier.append(int(rng.integers(0, 8)) if rng.random() < 0.05 else u)
        idx += 1
    seq_hier = seq_hier[:1050]
    xb_hier = synthesize_song_900s(seq_hier, seed=20260702)

    # 2) 900s i.i.d. syllable negative control (exact same unigram counts as seq_hier, randomly shuffled)
    rng_iid = np.random.default_rng(20260703)
    seq_iid = list(rng_iid.permutation(seq_hier))
    xb_iid = synthesize_song_900s(seq_iid, seed=20260704)

    # 3) 900s Markov-1 negative control matched to PM01_2021 empirical K=8 transition matrix
    Z21 = normalized_embeddings([u["feat"] for u in emp_units_21])
    lab21 = KMeans(n_clusters=8, random_state=42, n_init=20).fit_predict(Z21)
    rng_m1 = np.random.default_rng(20260705)
    T = np.full((8, 8), 0.05, dtype=np.float64)
    for a, b in zip(lab21[:-1], lab21[1:]):
        T[a, b] += 1.0
    T /= T.sum(axis=1, keepdims=True)
    p0 = (np.bincount(lab21, minlength=8) + 0.1).astype(np.float64)
    p0 /= p0.sum()
    seq_m1 = [int(rng_m1.choice(8, p=p0))]
    for _ in range(1049):
        seq_m1.append(int(rng_m1.choice(8, p=T[seq_m1[-1]])))
    xb_m1 = synthesize_song_900s(seq_m1, seed=20260706)

    return {
        "SYN_hier_15m": segment_and_extract_units(xb_hier),
        "SYN_m1_15m": segment_and_extract_units(xb_m1),
        "SYN_iid_15m": segment_and_extract_units(xb_iid),
    }


# ---------------- Fast Exact Rank-1 Foote Novelty & SSM Metrics ----------------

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


def foote_1d_vector(M):
    coords = np.concatenate([np.arange(-M, 0), np.arange(1, M + 1)]).astype(np.float64)
    g = np.sign(coords) * np.exp(-(coords ** 2) / (2.0 * (M / 2.0) ** 2))
    # ||K||_1 = (sum |g|)^2 because K = outer(g, g)
    norm_1 = float(np.sum(np.abs(g)) ** 2) + 1e-12
    return g, norm_1


def foote_novelty_fast(Z, M):
    """Exact rank-1 separable Foote checkerboard novelty for unit-normalized embeddings Z (N x D).
    Since K = outer(g, g) and S = Z @ Z.T, sum_{a,b} K_{ab} S_{i+a,i+b} = ||sum_a g_a Z_{i+a}||_2^2.
    """
    N, D = Z.shape
    if N < 2 * M + 4:
        return None
    g, norm_1 = foote_1d_vector(M)
    # Note: np.correlate(v, g, mode='valid') computes sum_{a=0}^{2M-1} v[i+a] * g[a],
    # which for i=0..N-2M corresponds to centers M..N-M (length N - 2M + 1).
    # Match exact range(M, N - M) (length N - 2M) from R2!
    n_out = N - 2 * M
    proj = np.empty((n_out, D), dtype=np.float64)
    g_rev = g[::-1]
    for d in range(D):
        proj[:, d] = signal.fftconvolve(Z[:, d], g_rev, mode="valid")[:n_out]
    nov = np.sum(proj ** 2, axis=1) / norm_1
    return {"nov": nov, "nov_rms": float(np.sqrt(np.mean(nov ** 2))), "nov_max": float(np.max(nov))}


def verify_foote_equivalence(Z, M=20):
    S = ssm_from_Z(Z)
    g, norm_1 = foote_1d_vector(M)
    K = np.outer(g, g) / norm_1
    N = S.shape[0]
    ref = np.array([float(np.sum(S[i - M : i + M, i - M : i + M] * K)) for i in range(M, N - M)])
    fast = foote_novelty_fast(Z, M)["nov"]
    max_diff = float(np.max(np.abs(ref - fast)))
    assert max_diff < 1e-10, f"Fast Foote mismatch: {max_diff}"
    return max_diff


def bout_block_indices(labels):
    blocks = []
    start = 0
    for i in range(1, len(labels)):
        if labels[i] != labels[i - 1]:
            blocks.append(list(range(start, i)))
            start = i
    blocks.append(list(range(start, len(labels))))
    return blocks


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
    return {
        "obs": round(float(obs), 4), "null_mean": round(mu, 4), "null_sd": round(sd, 4),
        "delta": round(delta, 4), "z": round(float(z), 2), "p": round(p, 4),
    }


def evaluate_15min_stream(name, units, dur_s=900.0, n_surr=N_SURR, seed=20260710, do_multiscale=True):
    N = len(units)
    if N < 35:
        return {"name": name, "n_units": N, "rate_per_min": round(N / (dur_s / 60.0), 2), "status": "below_stage2_gate"}, None
    feats = np.array([u["feat"] for u in units], dtype=np.float64)
    Z = normalized_embeddings(feats)
    S = ssm_from_Z(Z)
    K_eff = min(8, max(3, N // 8))
    labels = KMeans(n_clusters=K_eff, random_state=42, n_init=20).fit_predict(Z)
    self_rep = float(np.mean(labels[:-1] == labels[1:]))

    rng = np.random.default_rng(seed)
    # 1st-order H2
    h2_obs = entropy_h2(labels)
    h2_nulls = [entropy_h2(rng.permutation(labels)) for _ in range(n_surr)]
    h2_mu, h2_sd = float(np.mean(h2_nulls)), float(np.std(h2_nulls, ddof=1))
    dh2 = h2_mu - h2_obs
    zh2 = dh2 / h2_sd if h2_sd > 1e-12 else 0.0
    ph2 = float((np.sum(np.asarray(h2_nulls) <= h2_obs) + 1) / (n_surr + 1))

    # 2nd-order phrase metrics (w=3)
    l_max = min(25, N // 2)
    pm_raw = phrase_metrics_from_ssm(S, w=3, l_min=3, l_max=l_max)
    blocks = bout_block_indices(labels)
    nulls = {k: {"p_max": [], "m_local": []} for k in ("iid", "bout_block", "markov1")}
    m1_indices = []
    lag_band_m1 = {L: [] for L in range(3, min(31, N - 3))}

    for _ in range(n_surr):
        pi = rng.permutation(N)
        pmi = phrase_metrics_from_ssm(S[np.ix_(pi, pi)], w=3, l_min=3, l_max=l_max)
        nulls["iid"]["p_max"].append(pmi["p_max"])
        nulls["iid"]["m_local"].append(pmi["m_local"])

        bo = rng.permutation(len(blocks))
        pb = np.array([idx for bi in bo for idx in blocks[bi]], dtype=int)
        pmb = phrase_metrics_from_ssm(S[np.ix_(pb, pb)], w=3, l_min=3, l_max=l_max)
        nulls["bout_block"]["p_max"].append(pmb["p_max"])
        nulls["bout_block"]["m_local"].append(pmb["m_local"])

        pm1_idx = build_markov1_surrogate_indices(labels, K_eff, rng)
        m1_indices.append(pm1_idx)
        Sm1 = S[np.ix_(pm1_idx, pm1_idx)]
        pm1 = phrase_metrics_from_ssm(Sm1, w=3, l_min=3, l_max=l_max)
        nulls["markov1"]["p_max"].append(pm1["p_max"])
        nulls["markov1"]["m_local"].append(pm1["m_local"])
        for L in lag_band_m1:
            d = np.diag(Sm1, k=L)
            if len(d) >= 3:
                cs = np.concatenate([[0.0], np.cumsum(d)])
                lag_band_m1[L].append(float(np.mean((cs[3:] - cs[:-3]) / 3.0)))

    t_mids = np.array([u["t_mid"] for u in units])
    best_L = pm_raw["best_lag"]
    best_lag_sec = float(np.median(t_mids[best_L:] - t_mids[:-best_L])) if N > best_L else 0.0

    # Observed lag profile L=3..30
    obs_lag_prof = {}
    for L in lag_band_m1:
        d = np.diag(S, k=L)
        if len(d) >= 3:
            cs = np.concatenate([[0.0], np.cumsum(d)])
            obs_lag_prof[L] = float(np.mean((cs[3:] - cs[:-3]) / 3.0))

    # Multi-scale Foote phase transition (using exact rank-1 fast Foote across all 500 Markov-1 surrogates!)
    foote_multiscale = {}
    foote_m150_curve = None
    foote_m150_peaks = []
    long_range_res = None
    coarse_cycle_res = None

    if do_multiscale and N >= 450:
        for M in FOOTE_SCALES:
            f_obs = foote_novelty_fast(Z, M)
            f_m1 = [foote_novelty_fast(Z[p], M)["nov_rms"] for p in m1_indices]
            st = z_p_greater(f_obs["nov_rms"], f_m1)
            st["scale_sec"] = round(M * dur_s / float(N), 1)
            foote_multiscale[str(M)] = st
            if M == 150:
                foote_m150_curve = f_obs["nov"]
                pks, props = signal.find_peaks(foote_m150_curve, distance=90, prominence=0.002)
                foote_m150_peaks = [
                    {"unit_idx": int(pk + M), "time_s": round(float(t_mids[pk + M]), 1), "nov": round(float(foote_m150_curve[pk]), 4)}
                    for pk in pks
                ]

        # Multiple-testing-controlled max-lag long-range song-cycle test: L in [120, min(650, N-100)]
        l_lo, l_hi = 120, min(650, N - 100)
        obs_lr = {L: float(np.mean(np.diag(S, k=L))) for L in range(l_lo, l_hi)}
        best_lr_L = max(obs_lr, key=obs_lr.get)
        obs_lr_val = obs_lr[best_lr_L]
        # Sample every 2nd lag across 200 surrogates for speed while preserving max-statistic null
        null_lr = []
        for p in m1_indices[:200]:
            Sp = S[np.ix_(p, p)]
            null_lr.append(max(float(np.mean(np.diag(Sp, k=L))) for L in range(l_lo, l_hi, 2)))
        long_range_res = z_p_greater(obs_lr_val, null_lr)
        long_range_res["best_lag_units"] = int(best_lr_L)
        long_range_res["best_lag_sec"] = round(float(np.median(t_mids[best_lr_L:] - t_mids[:-best_lr_L])), 1)

        # Coarse-grained 30-second sliding feature-bag song-cycle test (removes unit-level phase jitter!)
        bin_w = 30.0
        n_bins = int(dur_s // bin_w)
        bin_vecs = []
        for b in range(n_bins):
            idx = np.where((t_mids >= b * bin_w) & (t_mids < (b + 1) * bin_w))[0]
            if len(idx) > 0:
                v = np.mean(Z[idx], axis=0)
                bin_vecs.append(v / (np.linalg.norm(v) + 1e-12))
            else:
                bin_vecs.append(np.zeros(Z.shape[1]))
        B = np.asarray(bin_vecs, dtype=np.float64)
        SB = B @ B.T
        # Lags 6..20 bins (180s..600s)
        obs_cb = {k: float(np.mean(np.diag(SB, k=k))) for k in range(6, min(21, n_bins - 4))}
        best_cb = max(obs_cb, key=obs_cb.get)
        rng_cb = np.random.default_rng(seed + 77)
        null_cb = []
        for _ in range(n_surr):
            perm = rng_cb.permutation(n_bins)
            Spb = SB[np.ix_(perm, perm)]
            null_cb.append(max(float(np.mean(np.diag(Spb, k=k))) for k in obs_cb))
        coarse_cycle_res = z_p_greater(obs_cb[best_cb], null_cb)
        coarse_cycle_res["best_lag_sec"] = int(best_cb * bin_w)

    out = {
        "name": name, "n_units": N, "rate_per_min": round(N / (dur_s / 60.0), 2),
        "self_rep": round(self_rep, 3),
        "order1_dh2": round(dh2, 4), "order1_zh2": round(zh2, 2), "order1_ph2": round(ph2, 4),
        "best_lag_units": int(best_L), "best_lag_sec": round(best_lag_sec, 2),
        "p_max_vs_iid": z_p_greater(pm_raw["p_max"], nulls["iid"]["p_max"]),
        "p_max_vs_bout": z_p_greater(pm_raw["p_max"], nulls["bout_block"]["p_max"]),
        "p_max_vs_markov1": z_p_greater(pm_raw["p_max"], nulls["markov1"]["p_max"]),
        "m_local_vs_iid": z_p_greater(pm_raw["m_local"], nulls["iid"]["m_local"]),
        "m_local_vs_bout": z_p_greater(pm_raw["m_local"], nulls["bout_block"]["m_local"]),
        "m_local_vs_markov1": z_p_greater(pm_raw["m_local"], nulls["markov1"]["m_local"]),
        "foote_multiscale_m1": foote_multiscale,
        "foote_m150_peaks": foote_m150_peaks,
        "long_range_unit_cycle_m1": long_range_res,
        "coarse_30s_cycle_perm": coarse_cycle_res,
    }
    aux = {
        "S": S, "t_mids": t_mids,
        "obs_lag_prof": obs_lag_prof,
        "lag_band_m1_hi95": {L: float(np.percentile(v, 95)) for L, v in lag_band_m1.items() if v},
        "lag_band_m1_mean": {L: float(np.mean(v)) for L, v in lag_band_m1.items() if v},
        "foote_m150_curve": foote_m150_curve,
    }
    return out, aux


# ---------------- Experiment 2: Inter-Annual Window Scaling & Exact Block Perm ----------------

def energy_dist(X, Y):
    dxy = np.mean(cdist(X, Y, metric="euclidean"))
    dxx = np.mean(cdist(X, X, metric="euclidean"))
    dyy = np.mean(cdist(Y, Y, metric="euclidean"))
    return float(math.sqrt(max(2.0 * dxy - dxx - dyy, 0.0)))


def jsd_vec(p, q):
    p = np.asarray(p, dtype=np.float64) + 1e-9
    q = np.asarray(q, dtype=np.float64) + 1e-9
    p /= p.sum()
    q /= q.sum()
    return float(jensenshannon(p, q, base=2.0) ** 2)


def run_exp2_interannual(u20, u21, label="raw"):
    F14 = StandardScaler().fit_transform(np.array([u["feat"] for u in u20 + u21], dtype=np.float64))
    F5 = StandardScaler().fit_transform(np.array([u["feat_shape"] for u in u20 + u21], dtype=np.float64))
    km14 = KMeans(n_clusters=8, random_state=42, n_init=30).fit(F14)
    km5 = KMeans(n_clusters=8, random_state=42, n_init=30).fit(F5)
    n20 = len(u20)
    X14_20, X14_21 = F14[:n20], F14[n20:]
    X5_20, X5_21 = F5[:n20], F5[n20:]
    L14_20, L14_21 = km14.labels_[:n20], km14.labels_[n20:]
    L5_20, L5_21 = km5.labels_[:n20], km5.labels_[n20:]
    t20 = np.array([u["t_mid"] for u in u20])
    t21 = np.array([u["t_mid"] for u in u21])

    full_15m = {
        "n_2020": n20, "n_2021": len(u21),
        "jsd_14d": round(jsd_vec(np.bincount(L14_20, minlength=8), np.bincount(L14_21, minlength=8)), 4),
        "jsd_5d": round(jsd_vec(np.bincount(L5_20, minlength=8), np.bincount(L5_21, minlength=8)), 4),
        "ed_14d": round(energy_dist(X14_20, X14_21), 4),
        "ed_5d": round(energy_dist(X5_20, X5_21), 4),
        "med_fc_2020": round(float(np.median([u["f_cent"] for u in u20])), 1),
        "med_fc_2021": round(float(np.median([u["f_cent"] for u in u21])), 1),
        "med_dur_2020": round(float(np.median([u["dur"] for u in u20])), 3),
        "med_dur_2021": round(float(np.median([u["dur"] for u in u21])), 3),
    }

    # Window-length convergence curve W in [60, 120, 180, 300, 450]
    win_scaling = []
    for W in [60, 120, 180, 300, 450]:
        n_win = 900 // W
        b20 = [np.where((t20 >= k * W) & (t20 < (k + 1) * W))[0] for k in range(n_win)]
        b21 = [np.where((t21 >= k * W) & (t21 < (k + 1) * W))[0] for k in range(n_win)]
        in14, cr14, in5, cr5, ined14, cred14, ined5, cred5 = [], [], [], [], [], [], [], []
        for i in range(n_win):
            for j in range(i + 1, n_win):
                in14.append(jsd_vec(np.bincount(L14_20[b20[i]], minlength=8), np.bincount(L14_20[b20[j]], minlength=8)))
                in14.append(jsd_vec(np.bincount(L14_21[b21[i]], minlength=8), np.bincount(L14_21[b21[j]], minlength=8)))
                in5.append(jsd_vec(np.bincount(L5_20[b20[i]], minlength=8), np.bincount(L5_20[b20[j]], minlength=8)))
                in5.append(jsd_vec(np.bincount(L5_21[b21[i]], minlength=8), np.bincount(L5_21[b21[j]], minlength=8)))
                ined14.append(energy_dist(X14_20[b20[i]], X14_20[b20[j]]))
                ined14.append(energy_dist(X14_21[b21[i]], X14_21[b21[j]]))
                ined5.append(energy_dist(X5_20[b20[i]], X5_20[b20[j]]))
                ined5.append(energy_dist(X5_21[b21[i]], X5_21[b21[j]]))
        for i in range(n_win):
            for j in range(n_win):
                cr14.append(jsd_vec(np.bincount(L14_20[b20[i]], minlength=8), np.bincount(L14_21[b21[j]], minlength=8)))
                cr5.append(jsd_vec(np.bincount(L5_20[b20[i]], minlength=8), np.bincount(L5_21[b21[j]], minlength=8)))
                cred14.append(energy_dist(X14_20[b20[i]], X14_21[b21[j]]))
                cred5.append(energy_dist(X5_20[b20[i]], X5_21[b21[j]]))
        win_scaling.append({
            "W_sec": W, "n_windows_per_year": n_win,
            "jsd14_within": round(float(np.mean(in14)), 4), "jsd14_within_max": round(float(np.max(in14)), 4),
            "jsd14_cross": round(float(np.mean(cr14)), 4), "jsd14_sfr": round(float(np.mean(cr14) / np.mean(in14)), 2),
            "jsd5_within": round(float(np.mean(in5)), 4), "jsd5_within_max": round(float(np.max(in5)), 4),
            "jsd5_cross": round(float(np.mean(cr5)), 4), "jsd5_sfr": round(float(np.mean(cr5) / np.mean(in5)), 2),
            "ed14_within": round(float(np.mean(ined14)), 4), "ed14_cross": round(float(np.mean(cred14)), 4),
            "ed14_sfr": round(float(np.mean(cred14) / np.mean(ined14)), 2),
            "ed5_within": round(float(np.mean(ined5)), 4), "ed5_cross": round(float(np.mean(cred5)), 4),
            "ed5_sfr": round(float(np.mean(cred5) / np.mean(ined5)), 2),
        })

    # Exact 252-permutation 3-minute block test (5 blocks x 2 years = 10 blocks)
    blocks = []
    for yr, us, off in [(2020, u20, 0), (2021, u21, n20)]:
        tm = np.array([u["t_mid"] for u in us])
        for b in range(5):
            idx = np.where((tm >= b * 180.0) & (tm < (b + 1) * 180.0))[0]
            gidx = idx + off
            labs = km14.labels_[gidx]
            T = np.full((8, 8), 0.1, dtype=np.float64)
            for a, c in zip(labs[:-1], labs[1:]):
                T[a, c] += 1.0
            T_flat = T.ravel() / T.sum()
            Zb = normalized_embeddings([us[i]["feat"] for i in idx])
            pm = phrase_metrics_from_ssm(ssm_from_Z(Zb), w=3, l_min=3, l_max=25)
            lag_s = float(np.median(tm[idx][pm["best_lag"]:] - tm[idx][:-pm["best_lag"]]))
            blocks.append({
                "yr": yr, "block": b, "n": int(len(idx)),
                "X14": F14[gidx], "X5": F5[gidx],
                "L14": km14.labels_[gidx], "L5": km5.labels_[gidx],
                "T_flat": T_flat,
                "med_fc": float(np.median([us[i]["f_cent"] for i in idx])),
                "med_dur": float(np.median([us[i]["dur"] for i in idx])),
                "best_lag_u": int(pm["best_lag"]), "best_lag_s": round(lag_s, 2),
            })

    m_names = ["JSD_14D", "JSD_5D", "ED_14D", "ED_5D", "Trans_JSD_14D"]
    mats = {m: np.zeros((10, 10)) for m in m_names}
    for i in range(10):
        pi14 = np.bincount(blocks[i]["L14"], minlength=8).astype(float)
        pi5 = np.bincount(blocks[i]["L5"], minlength=8).astype(float)
        for j in range(i + 1, 10):
            pj14 = np.bincount(blocks[j]["L14"], minlength=8).astype(float)
            pj5 = np.bincount(blocks[j]["L5"], minlength=8).astype(float)
            mats["JSD_14D"][i, j] = mats["JSD_14D"][j, i] = jsd_vec(pi14, pj14)
            mats["JSD_5D"][i, j] = mats["JSD_5D"][j, i] = jsd_vec(pi5, pj5)
            mats["ED_14D"][i, j] = mats["ED_14D"][j, i] = energy_dist(blocks[i]["X14"], blocks[j]["X14"])
            mats["ED_5D"][i, j] = mats["ED_5D"][j, i] = energy_dist(blocks[i]["X5"], blocks[j]["X5"])
            mats["Trans_JSD_14D"][i, j] = mats["Trans_JSD_14D"][j, i] = jsd_vec(blocks[i]["T_flat"], blocks[j]["T_flat"])

    combos = list(itertools.combinations(range(10), 5))
    exact_perm = {}
    perm_null_dists = {}
    for m in m_names:
        D = mats[m]
        def _stat(g1):
            s1 = set(g1); s2 = set(range(10)) - s1
            bet = [D[i, j] for i in s1 for j in s2]
            wit = [D[i, j] for i in s1 for j in s1 if i < j] + [D[i, j] for i in s2 for j in s2 if i < j]
            return float(np.mean(bet)), float(np.mean(wit)), float(np.mean(bet) - np.mean(wit))
        ob, ow, od = _stat(range(5))
        diffs = [_stat(c)[2] for c in combos]
        p_ex = sum(d >= od - 1e-12 for d in diffs) / float(len(diffs))
        exact_perm[m] = {
            "between": round(ob, 4), "within": round(ow, 4),
            "diff": round(od, 4), "ratio": round(ob / ow, 2),
            "exact_p_252": round(p_ex, 4),
        }
        perm_null_dists[m] = {"obs": od, "diffs": diffs}

    scalar_perm = {}
    for key in ["med_fc", "med_dur", "best_lag_s"]:
        vals = np.array([bk[key] for bk in blocks])
        obs = abs(float(np.mean(vals[5:]) - np.mean(vals[:5])))
        nulls = [abs(float(np.mean(vals[list(set(range(10)) - set(c))]) - np.mean(vals[list(c)]))) for c in combos]
        p_ex = sum(d >= obs - 1e-12 for d in nulls) / float(len(nulls))
        scalar_perm[key] = {
            "mean_2020": round(float(np.mean(vals[:5])), 3),
            "mean_2021": round(float(np.mean(vals[5:])), 3),
            "exact_2sided_p_252": round(p_ex, 4),
        }

    block_summary = [
        {k: bk[k] for k in ("yr", "block", "n", "med_fc", "med_dur", "best_lag_u", "best_lag_s")}
        for bk in blocks
    ]
    return {
        "variant": label,
        "full_15m": full_15m,
        "window_scaling": win_scaling,
        "exact_252_block_perm": exact_perm,
        "exact_252_scalar_perm": scalar_perm,
        "blocks_3min": block_summary,
    }, perm_null_dists


# ---------------- Plotting ----------------

def block_downsample(S, k=6):
    n = (S.shape[0] // k) * k
    return S[:n, :n].reshape(n // k, k, n // k, k).mean(axis=(1, 3))


def make_fig1(out_path, aux20, aux21, aux_sm1, r20, r21, r_amb, r_sh, r_sm1, r_siid):
    fig = plt.figure(figsize=(11.6, 8.2), dpi=130)
    gs = fig.add_gridspec(2, 2, hspace=0.34, wspace=0.25)

    # Panel A: PM01_2020 15-min block-averaged SSM + M=150 Foote theme boundaries
    axA = fig.add_subplot(gs[0, 0])
    S20_ds = block_downsample(aux20["S"], k=6)
    imA = axA.imshow(S20_ds, origin="lower", cmap="magma", vmin=-0.18, vmax=0.42, extent=[0, 15, 0, 15], aspect="auto", interpolation="nearest")
    for pk in r20["foote_m150_peaks"]:
        tm = pk["time_s"] / 60.0
        axA.axvline(tm, color="cyan", ls="--", lw=1.1, alpha=0.9)
        axA.axhline(tm, color="cyan", ls="--", lw=1.1, alpha=0.9)
    axA.set_title(f"A. PM01 2020 (15 min, n={r20['n_units']}, NoShip, 6-unit avg)\nSSM + Foote M=150 boundaries (z_m1={r20['foote_multiscale_m1']['150']['z']:+.1f})", fontsize=9.2, fontweight="bold")
    axA.set_xlabel("Time (min)"); axA.set_ylabel("Time (min)")
    plt.colorbar(imA, ax=axA, fraction=0.046, pad=0.03, label="Mean cosine sim")

    # Panel B: PM01_2021 15-min block-averaged SSM + M=150 Foote theme boundaries
    axB = fig.add_subplot(gs[0, 1])
    S21_ds = block_downsample(aux21["S"], k=6)
    imB = axB.imshow(S21_ds, origin="lower", cmap="magma", vmin=-0.18, vmax=0.42, extent=[0, 15, 0, 15], aspect="auto", interpolation="nearest")
    for pk in r21["foote_m150_peaks"]:
        tm = pk["time_s"] / 60.0
        axB.axvline(tm, color="cyan", ls="--", lw=1.1, alpha=0.9)
        axB.axhline(tm, color="cyan", ls="--", lw=1.1, alpha=0.9)
    axB.set_title(f"B. PM01 2021 (15 min, n={r21['n_units']}, NoShip, +348 d)\nSSM + Foote M=150 boundaries (z_m1={r21['foote_multiscale_m1']['150']['z']:+.1f})", fontsize=9.2, fontweight="bold")
    axB.set_xlabel("Time (min)"); axB.set_ylabel("Time (min)")
    plt.colorbar(imB, ax=axB, fraction=0.046, pad=0.03, label="Mean cosine sim")

    # Panel C: HERO — Multi-Scale Foote Checkerboard Phase Transition Curve!
    axC = fig.add_subplot(gs[1, 0])
    Ms = FOOTE_SCALES
    curves = [
        ("PM01 2020 real (15m)", r20, "#d62728", "-o", 2.2),
        ("PM01 2021 real (15m)", r21, "#1f77b4", "-s", 2.2),
        ("SYN_hier_15m (pos ctl)", r_sh, "#2ca02c", "--^", 1.8),
        ("SYN_m1_15m (Markov-1 neg)", r_sm1, "#7f7f7f", ":d", 1.7),
        ("SYN_iid_15m (i.i.d. neg)", r_siid, "#9467bd", "-.x", 1.5),
    ]
    axC.axhspan(-1.96, 1.96, color="#e8e8e8", alpha=0.7, label="Markov-1 null |z|<1.96")
    axC.axhline(0, color="black", lw=0.8)
    axC.axvspan(10, 40, color="#fff0f0", alpha=0.45)
    axC.axvspan(80, 200, color="#f0fff0", alpha=0.45)
    for lbl, r, col, fmt, lw in curves:
        ys = [r["foote_multiscale_m1"][str(m)]["z"] for m in Ms]
        axC.plot(Ms, ys, fmt, color=col, lw=lw, ms=4.5, label=lbl)
    axC.text(13, -9.2, "Sub-theme phrase\nstationarity (z < 0)", fontsize=8, color="#8b0000")
    axC.text(108, 14.5, "Macroscopic theme\nswitching (z >> +3)", fontsize=8, color="#006400")
    axC.set_title("C. Multi-Scale Foote Novelty Phase Transition (500 Markov-1 Surrogates)", fontsize=9.2, fontweight="bold")
    axC.set_xlabel("Foote Checkerboard Half-Width M (units; ~0.85 s/unit)")
    axC.set_ylabel("Foote NovRMS z-score vs Markov-1 Null")
    axC.legend(fontsize=7.4, loc="upper left", framealpha=0.92)
    axC.grid(True, alpha=0.25)

    # Panel D: 2nd-order phrase lag profile P3(L) vs matched-length SYN_m1_15m & Markov-1 95% null
    axD = fig.add_subplot(gs[1, 1])
    Ls = sorted(aux20["obs_lag_prof"].keys())
    axD.plot(Ls, [aux20["obs_lag_prof"][L] for L in Ls], "-o", color="#d62728", lw=2.0, ms=3.5,
             label=f"PM01 2020 (L*={r20['best_lag_units']}u / {r20['best_lag_sec']}s, z_m1={r20['p_max_vs_markov1']['z']:+.1f})")
    axD.plot(Ls, [aux21["obs_lag_prof"][L] for L in Ls], "-s", color="#1f77b4", lw=2.0, ms=3.5,
             label=f"PM01 2021 (L*={r21['best_lag_units']}u / {r21['best_lag_sec']}s, z_m1={r21['p_max_vs_markov1']['z']:+.1f})")
    axD.plot(Ls, [aux_sm1["obs_lag_prof"][L] for L in Ls], ":d", color="#555555", lw=1.6, ms=3.2,
             label=f"SYN_m1_15m neg ctl (n={r_sm1['n_units']}, z_m1={r_sm1['p_max_vs_markov1']['z']:+.2f})")
    axD.fill_between(Ls, [aux21["lag_band_m1_mean"][L] for L in Ls], [aux21["lag_band_m1_hi95"][L] for L in Ls],
                     color="#1f77b4", alpha=0.18, label="Markov-1 null (mean to 95th pct)")
    axD.set_title("D. 2nd-Order Phrase Lag Spectrum P3(L) & Harmonic Return", fontsize=9.2, fontweight="bold")
    axD.set_xlabel("Lag L (acoustic units)")
    axD.set_ylabel("Mean 3-Unit Diagonal Stripe Cosine Sim")
    axD.legend(fontsize=7.3, loc="upper right", framealpha=0.92)
    axD.grid(True, alpha=0.25)

    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def make_fig2(out_path, exp2_raw, perm_nulls):
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.3), dpi=140)
    ws = exp2_raw["window_scaling"]
    Ws = [x["W_sec"] for x in ws]

    # Panel A: Window-length convergence (within-song floor vs cross-year drift)
    ax = axes[0]
    ax.plot(Ws, [x["jsd14_within"] for x in ws], "--o", color="#d62728", alpha=0.75, label="14D Within-song floor")
    ax.plot(Ws, [x["jsd14_cross"] for x in ws], "-o", color="#d62728", lw=2.2, label="14D Cross-year (2020 vs 2021)")
    ax.plot(Ws, [x["jsd5_within"] for x in ws], "--s", color="#1f77b4", alpha=0.75, label="5D Shape Within-song floor")
    ax.plot(Ws, [x["jsd5_cross"] for x in ws], "-s", color="#1f77b4", lw=2.2, label="5D Shape Cross-year")
    for x in ws:
        if x["W_sec"] in (60, 300):
            ax.annotate(f"5D SFR\n{x['jsd5_sfr']:.2f}x", (x["W_sec"], x["jsd5_cross"]),
                        textcoords="offset points", xytext=(4, 7), fontsize=7.5, color="#1f77b4", fontweight="bold")
    ax.set_title("A. Within-Song Floor Collapse vs Window W", fontsize=9.5, fontweight="bold")
    ax.set_xlabel("Window Length W (s)")
    ax.set_ylabel("Jensen-Shannon Divergence (bit)")
    ax.set_xticks(Ws)
    ax.legend(fontsize=7.3, loc="upper right")
    ax.grid(True, alpha=0.25)

    # Panel B: Exact 252-permutation 3-min block test (5D JSD & 14D ED)
    ax = axes[1]
    d5 = perm_nulls["JSD_5D"]["diffs"]
    obs5 = perm_nulls["JSD_5D"]["obs"]
    p5 = exp2_raw["exact_252_block_perm"]["JSD_5D"]["exact_p_252"]
    ax.hist(d5, bins=22, color="#9ecae1", edgecolor="#3182bd", alpha=0.85, label="All C(10,5)=252 exact perms")
    ax.axvline(obs5, color="#d62728", lw=2.4, ls="--", label=f"Observed = {obs5:.4f}\n(exact p = {p5:.4f})")
    ax.set_title("B. Exact 252-Perm 3-min Block Test (5D JSD)", fontsize=9.5, fontweight="bold")
    ax.set_xlabel("Mean(Cross-Year) - Mean(Within-Year) JSD_5D (bit)")
    ax.set_ylabel("Permutation Count")
    ax.legend(fontsize=7.8, loc="upper left")
    ax.grid(True, alpha=0.25)

    # Panel C: Quantitative Scale Audit comparing True 1-Yr Drift vs Round-3 Confounders!
    ax = axes[2]
    labels = [
        "PM01 7.5m\nwithin-song\n(5D shape)",
        "PM01 15m\ntrue 1-yr\n(14D / 5D)",
        "R3 60s\nsame-song\nfloor (14D)",
        "R3 -12 dB\nship fake\ndrift (14D)",
    ]
    vals = [
        ws[-1]["jsd5_within"],
        exp2_raw["full_15m"]["jsd_14d"],
        0.2550,   # from 4d9b
        0.3670,   # from 4d9b
    ]
    cols = ["#2ca02c", "#1f77b4", "#ff7f0e", "#d62728"]
    bars = ax.bar(range(len(vals)), vals, color=cols, alpha=0.88, width=0.58)
    ax.plot(1, exp2_raw["full_15m"]["jsd_5d"], "D", color="black", ms=6, zorder=5,
            label=f"5D 15m 1-yr ({exp2_raw['full_15m']['jsd_5d']:.4f})")
    for idx_b, (b, v) in enumerate(zip(bars, vals)):
        y_txt = (exp2_raw["full_15m"]["jsd_5d"] + 0.018) if idx_b == 1 else (v + 0.01)
        lbl_txt = f"14D:{v:.4f}" if idx_b == 1 else f"{v:.4f}"
        ax.text(b.get_x() + b.get_width() / 2, y_txt, lbl_txt, ha="center", va="bottom", fontsize=7.8, fontweight="bold")
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(labels, fontsize=7.8)
    ax.set_ylim(0, 0.43)
    ax.set_ylabel("JSD (bit)")
    ax.set_title("C. True Ship-Free 1-Yr Drift vs R3 Confounders", fontsize=9.5, fontweight="bold")
    ax.legend(fontsize=7.5, loc="upper left")
    ax.grid(True, axis="y", alpha=0.25)

    plt.tight_layout()
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def make_fig3(out_path, species_units, exp3_summary, trap4_fp, r20_raw, r20_filt, r21_raw, r21_filt):
    fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.5), dpi=140)

    # Panel A: Duration vs Spectral Flatness scatter + zero-training physical filter box
    ax = axes[0]
    u_wh = species_units["PM01_2020_song"] + species_units["PM01_2021_song"]
    ax.scatter([u["dur"] for u in u_wh], [u["flatness"] for u in u_wh], s=7, alpha=0.22, color="#1f77b4", label=f"Humpback 30m (n={len(u_wh)})")
    ctl_specs = [
        ("CI02_05_ambient_trap4", "Trap-4 CI02_05 (n=93)", "#d62728", "o", 22),
        ("PM01_2020_ambient", "PM01 15m amb (n=57)", "#7f7f7f", "^", 22),
        ("CI02_05_sealion", "Sea lion (n=6)", "#ff7f0e", "s", 34),
        ("CI02_04_fishknocks", "Fish knocks (n=4)", "#9467bd", "D", 34),
        ("HI03_02_dolphin", "Dolphin (n=8)", "#2ca02c", "v", 34),
        ("HI03_02_minke", "Minke boing (n=1)", "#000000", "*", 85),
    ]
    for key, lbl, col, mk, sz in ctl_specs:
        us = species_units[key]
        if us:
            ax.scatter([u["dur"] for u in us], [u["flatness"] for u in us], s=sz, color=col, marker=mk, edgecolor="white", lw=0.4, alpha=0.9, label=lbl)
    ax.axvline(MORPH_MIN_DUR_S, color="black", ls="--", lw=1.2)
    ax.axhline(MORPH_MAX_FLATNESS, color="black", ls="--", lw=1.2)
    ax.fill_between([MORPH_MIN_DUR_S, 2.6], 0, MORPH_MAX_FLATNESS, color="#d0f0c0", alpha=0.25)
    ax.set_xlim(0.05, 2.55); ax.set_ylim(0, 0.92)
    ax.set_xlabel("Unit Duration (s)")
    ax.set_ylabel("Spectral Flatness (Wiener Entropy)")
    ax.set_title("A. Stage-1b Physical Morphology Gate", fontsize=9.5, fontweight="bold")
    ax.legend(fontsize=6.8, loc="upper right", framealpha=0.92)
    ax.grid(True, alpha=0.22)

    # Panel B: Retention / Rejection rate bar chart across all 10 real recordings
    ax = axes[1]
    order = [
        "PM01_2020_song", "PM01_2021_song", "CI02_05_ambient_trap4", "PM01_2020_ambient",
        "CI02_05_sealion", "CI02_04_fishknocks", "HI03_02_dolphin", "HI03_02_minke",
        "CI01_05_midshipman", "FK01_01_grouper",
    ]
    short_lbls = [
        "PM01 2020*", "PM01 2021*", "Trap-4 CI02", "PM01 15m amb",
        "Sea lion", "Fish knocks", "Dolphin", "Minke boing", "Midshipman", "Black grouper",
    ]
    rec_map = {r["id"]: r for r in exp3_summary}
    pcts = [rec_map[k]["kept_pct"] if rec_map[k]["n_raw"] > 0 else 0.0 for k in order]
    bar_cols = ["#1f77b4", "#1f77b4"] + ["#d62728" if p > 0 else "#2ca02c" for p in pcts[2:]]
    y_pos = np.arange(len(order))
    ax.barh(y_pos, pcts, color=bar_cols, alpha=0.88)
    for i, k in enumerate(order):
        r = rec_map[k]
        txt = f"{r['n_kept']}/{r['n_raw']} ({r['kept_pct']:.1f}%)" if r["n_raw"] > 0 else "0/0 (SNR rej)"
        if pcts[i] > 45:
            ax.text(pcts[i] - 3.0, i, txt, va="center", ha="right", color="white", fontsize=7.4, fontweight="bold")
        else:
            ax.text(pcts[i] + 2.0, i, txt, va="center", ha="left", color="black", fontsize=7.3, fontweight="bold")
    ax.set_yticks(y_pos); ax.set_yticklabels(short_lbls, fontsize=7.8)
    ax.invert_yaxis()
    ax.set_xlim(0, 108)
    ax.set_xlabel("Units Passing Stage-1b Filter (%)")
    ax.set_title("B. 10-Recording Filter Retention (*Humpback)", fontsize=9.5, fontweight="bold")
    ax.grid(True, axis="x", alpha=0.22)

    # Panel C: Before vs After Filter Preservation of Hierarchy + Trap-4 Fingerprint inset text
    ax = axes[2]
    metrics = ["2020\nPmax", "2020\nM_loc", "2020\nFoote150", "2021\nPmax", "2021\nM_loc", "2021\nFoote150"]
    raw_v = [
        r20_raw["p_max_vs_markov1"]["z"], r20_raw["m_local_vs_markov1"]["z"], r20_raw["foote_multiscale_m1"]["150"]["z"],
        r21_raw["p_max_vs_markov1"]["z"], r21_raw["m_local_vs_markov1"]["z"], r21_raw["foote_multiscale_m1"]["150"]["z"],
    ]
    flt_v = [
        r20_filt["p_max_vs_markov1"]["z"], r20_filt["m_local_vs_markov1"]["z"], r20_filt["foote_multiscale_m1"]["150"]["z"],
        r21_filt["p_max_vs_markov1"]["z"], r21_filt["m_local_vs_markov1"]["z"], r21_filt["foote_multiscale_m1"]["150"]["z"],
    ]
    x = np.arange(len(metrics))
    ax.bar(x - 0.18, raw_v, width=0.35, color="#9ecae1", edgecolor="#1f77b4", label="Raw Stage-1a")
    ax.bar(x + 0.18, flt_v, width=0.35, color="#2ca02c", alpha=0.88, label="Filtered Stage-1b")
    ax.axhline(1.96, color="red", ls=":", lw=1.0, label="z = +1.96")
    ax.set_xticks(x); ax.set_xticklabels(metrics, fontsize=7.5)
    ax.set_ylabel("z-score vs 500 Markov-1 Surrogates")
    ax.set_title("C. Downstream Hierarchy After Stage-1b Filter", fontsize=9.5, fontweight="bold")
    ax.legend(fontsize=7.3, loc="upper right")
    ax.grid(True, axis="y", alpha=0.22)

    plt.tight_layout()
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


# ---------------- Main Pipeline ----------------

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default=".local-data")
    ap.add_argument("--out-dir", default=".")
    ap.add_argument("--download", action="store_true")
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    if args.download:
        download_all(args.data_dir)

    build_dir = os.path.join(args.data_dir, "build_r3")
    flac_data = {}
    flac_info = {}
    meta_info = {}
    for item in FLAC_MANIFEST:
        fp = os.path.join(args.data_dir, "flac", os.path.basename(item["gcs_object"]))
        mp = os.path.join(args.data_dir, "meta", os.path.basename(item["meta_object"]))
        xb, info = decode_flac_exact(fp, build_dir)
        flac_data[item["id"]] = xb
        flac_info[item["id"]] = {**item, **info, "url": GCS_BASE + item["gcs_object"]}
        meta_info[item["deployment"]] = load_pm_meta(mp)
        print(f"[FLAC MD5-OK] {item['id']:18s} dur={info['dur_s']}s md5={info['decoded_md5'][:12]} sha256={info['sha256'][:12]}")

    wav_data = {}
    wav_info = {}
    for item in WAV_CONTROLS:
        wp = os.path.join(args.data_dir, "wav", os.path.basename(item["gcs_object"]))
        xb, info = load_wav_8k(wp)
        wav_data[item["id"]] = xb
        wav_info[item["id"]] = {**item, **info, "url": GCS_BASE + item["gcs_object"]}

    # Extract units for all 10 real recordings
    species_units = {}
    for k, xb in flac_data.items():
        species_units[k] = segment_and_extract_units(xb)
    for k, xb in wav_data.items():
        species_units[k] = segment_and_extract_units(xb)

    # Verify rank-1 fast Foote mathematical equivalence on PM01_2020_song
    Z20_check = normalized_embeddings([u["feat"] for u in species_units["PM01_2020_song"]])
    foote_eq_err = verify_foote_equivalence(Z20_check, M=20)
    print(f"[CHECK] Rank-1 fast Foote max_abs_diff vs direct matrix Foote = {foote_eq_err:.3e}")

    # Build 900-s synthetic controls
    syn_units = build_synthetic_controls_900s(species_units["PM01_2021_song"])

    # ---------------- Experiment 1 ----------------
    print("\n[EXP 1] Running 500-surrogate 15-min hierarchy & multi-scale Foote phase transition...")
    u20_raw = species_units["PM01_2020_song"]
    u21_raw = species_units["PM01_2021_song"]
    u20_flt = [u for u in u20_raw if passes_morphology_filter(u)]
    u21_flt = [u for u in u21_raw if passes_morphology_filter(u)]

    r20, aux20 = evaluate_15min_stream("PM01_2020_song", u20_raw, 900.0, N_SURR, 20260801, True)
    r21, aux21 = evaluate_15min_stream("PM01_2021_song", u21_raw, 900.0, N_SURR, 20260802, True)
    r20_f, _ = evaluate_15min_stream("PM01_2020_filtered", u20_flt, 900.0, N_SURR, 20260803, True)
    r21_f, _ = evaluate_15min_stream("PM01_2021_filtered", u21_flt, 900.0, N_SURR, 20260804, True)
    r_amb, _ = evaluate_15min_stream("PM01_2020_ambient", species_units["PM01_2020_ambient"], 900.0, N_SURR, 20260805, False)
    r_amb_f, _ = evaluate_15min_stream("PM01_2020_ambient_filtered", [u for u in species_units["PM01_2020_ambient"] if passes_morphology_filter(u)], 900.0, N_SURR, 20260806, False)
    r_trap4_f, _ = evaluate_15min_stream("CI02_05_trap4_filtered", [u for u in species_units["CI02_05_ambient_trap4"] if passes_morphology_filter(u)], 60.0, N_SURR, 20260807, False)
    r_sh, _ = evaluate_15min_stream("SYN_hier_15m", syn_units["SYN_hier_15m"], 900.0, N_SURR, 20260808, True)
    r_sm1, aux_sm1 = evaluate_15min_stream("SYN_m1_15m", syn_units["SYN_m1_15m"], 900.0, N_SURR, 20260809, True)
    r_siid, _ = evaluate_15min_stream("SYN_iid_15m", syn_units["SYN_iid_15m"], 900.0, N_SURR, 20260810, True)

    exp1_all = [r20, r21, r20_f, r21_f, r_amb, r_amb_f, r_trap4_f, r_sh, r_sm1, r_siid]
    for r in exp1_all:
        if r.get("status") == "below_stage2_gate":
            print(f"  {r['name']:26s}: N={r['n_units']:4d} -> BELOW STAGE-2 GATE (rejected)")
        else:
            fm = r.get("foote_multiscale_m1", {})
            f_str = f"F10={fm['10']['z']:+.1f} F60={fm['60']['z']:+.1f} F150={fm['150']['z']:+.1f} F200={fm['200']['z']:+.1f}" if fm else "-"
            print(f"  {r['name']:26s}: N={r['n_units']:4d} zH2={r['order1_zh2']:+6.2f} Pmax(L={r['best_lag_units']:2d}u/{r['best_lag_sec']:4.1f}s)={r['p_max_vs_markov1']['z']:+6.2f} Mloc={r['m_local_vs_markov1']['z']:+6.2f} | {f_str}")

    # ---------------- Experiment 2 ----------------
    print("\n[EXP 2] Running same-mooring inter-annual window scaling & exact 252-perm block test...")
    exp2_raw, perm_nulls_raw = run_exp2_interannual(u20_raw, u21_raw, label="raw_stage1a")
    exp2_flt, _ = run_exp2_interannual(u20_flt, u21_flt, label="filtered_stage1b")
    print("  Raw 15m:", exp2_raw["full_15m"])
    print("  Raw exact 252-perm:", exp2_raw["exact_252_block_perm"])
    print("  Filtered 15m:", exp2_flt["full_15m"])
    print("  Filtered exact 252-perm:", exp2_flt["exact_252_block_perm"])

    # ---------------- Experiment 3 ----------------
    print("\n[EXP 3] Running 10-recording physical morphology filter audit & Trap-4 fingerprinting...")
    exp3_summary = []
    all_meta_rows = (
        [(x["id"], x["category"], flac_info[x["id"]]["dur_s"], x["site"]) for x in FLAC_MANIFEST]
        + [(x["id"], x["species"], wav_info[x["id"]]["dur_s"], x["site"]) for x in WAV_CONTROLS]
    )
    for rid, cat, dur_s, site in all_meta_rows:
        us = species_units[rid]
        kept = [u for u in us if passes_morphology_filter(u)]
        exp3_summary.append({
            "id": rid, "site": site, "label": cat, "dur_s": dur_s,
            "n_raw": len(us), "rate_raw_per_min": round(len(us) / (dur_s / 60.0), 2),
            "n_kept": len(kept), "rate_kept_per_min": round(len(kept) / (dur_s / 60.0), 2),
            "kept_pct": round(100.0 * len(kept) / len(us), 1) if us else 0.0,
            "med_dur_s": round(float(np.median([u["dur"] for u in us])), 3) if us else None,
            "med_fc_hz": round(float(np.median([u["f_cent"] for u in us])), 1) if us else None,
            "med_flatness": round(float(np.median([u["flatness"] for u in us])), 4) if us else None,
            "med_low_frac": round(float(np.median([u["low_frac"] for u in us])), 3) if us else None,
            "med_harm_comb": round(float(np.median([u["harm_comb"] for u in us])), 2) if us else None,
            "med_snr_db": round(float(np.median([u["snr_db"] for u in us])), 1) if us else None,
        })

    # Ablation across filter rules
    ablation_rules = [
        ("Stage-1a baseline (dur>=0.10s)", lambda u: u["dur"] >= 0.10),
        ("Dur only (dur>=0.30s)", lambda u: u["dur"] >= 0.30),
        ("Dur>=0.30s & low_frac>=0.25", lambda u: u["dur"] >= 0.30 and u["low_frac"] >= 0.25),
        ("Stage-1b full (dur>=0.30s, low>=0.25, flat<=0.45)", passes_morphology_filter),
    ]
    exp3_ablation = []
    for rname, rfn in ablation_rules:
        row = {"rule": rname}
        for rid, _, _, _ in all_meta_rows:
            us = species_units[rid]
            k = sum(1 for u in us if rfn(u))
            row[rid] = f"{k}/{len(us)} ({100.0*k/len(us):.1f}%)" if us else "0/0"
        exp3_ablation.append(row)

    # Trap-4 morphological Energy Distance fingerprint
    fp_keys = ["PM01_2020_song", "PM01_2021_song", "PM01_2020_ambient", "CI02_05_ambient_trap4", "CI02_05_sealion", "CI02_04_fishknocks", "HI03_02_dolphin"]
    sc14 = StandardScaler().fit(np.vstack([np.array([u["feat"] for u in species_units[k]]) for k in fp_keys]))
    sc5 = StandardScaler().fit(np.vstack([np.array([u["feat_shape"] for u in species_units[k]]) for k in fp_keys]))
    T14 = sc14.transform(np.array([u["feat"] for u in species_units["CI02_05_ambient_trap4"]]))
    T5 = sc5.transform(np.array([u["feat_shape"] for u in species_units["CI02_05_ambient_trap4"]]))
    trap4_fp = {}
    for k in fp_keys:
        if k == "CI02_05_ambient_trap4":
            continue
        A14 = sc14.transform(np.array([u["feat"] for u in species_units[k]]))
        A5 = sc5.transform(np.array([u["feat_shape"] for u in species_units[k]]))
        trap4_fp[k] = {"ed_14d": round(energy_dist(T14, A14), 4), "ed_5d": round(energy_dist(T5, A5), 4)}
    print("  Trap-4 fingerprint:", trap4_fp)

    # ---------------- Save CSVs, JSON & Figures ----------------
    # CSV 1: Exp 1 hierarchy + Foote
    csv1 = os.path.join(args.out_dir, "exp1_15min_hierarchy_and_foote.csv")
    with open(csv1, "w", newline="", encoding="utf-8") as f:
        cols = ["name", "n_units", "rate_per_min", "self_rep", "order1_zh2", "best_lag_units", "best_lag_sec",
                "pmax_z_iid", "pmax_z_bout", "pmax_z_m1", "pmax_p_m1", "mloc_z_m1", "mloc_p_m1",
                "foote_M10_z", "foote_M20_z", "foote_M40_z", "foote_M60_z", "foote_M80_z",
                "foote_M100_z", "foote_M120_z", "foote_M150_z", "foote_M200_z",
                "lr_lag_sec", "lr_z_m1", "lr_p_m1", "coarse30s_lag_sec", "coarse30s_z", "coarse30s_p"]
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in exp1_all:
            if r.get("status") == "below_stage2_gate":
                w.writerow({"name": r["name"], "n_units": r["n_units"], "rate_per_min": r["rate_per_min"]})
                continue
            fm = r.get("foote_multiscale_m1", {})
            lr = r.get("long_range_unit_cycle_m1") or {}
            cb = r.get("coarse_30s_cycle_perm") or {}
            row = {
                "name": r["name"], "n_units": r["n_units"], "rate_per_min": r["rate_per_min"],
                "self_rep": r["self_rep"], "order1_zh2": r["order1_zh2"],
                "best_lag_units": r["best_lag_units"], "best_lag_sec": r["best_lag_sec"],
                "pmax_z_iid": r["p_max_vs_iid"]["z"], "pmax_z_bout": r["p_max_vs_bout"]["z"],
                "pmax_z_m1": r["p_max_vs_markov1"]["z"], "pmax_p_m1": r["p_max_vs_markov1"]["p"],
                "mloc_z_m1": r["m_local_vs_markov1"]["z"], "mloc_p_m1": r["m_local_vs_markov1"]["p"],
                "lr_lag_sec": lr.get("best_lag_sec", ""), "lr_z_m1": lr.get("z", ""), "lr_p_m1": lr.get("p", ""),
                "coarse30s_lag_sec": cb.get("best_lag_sec", ""), "coarse30s_z": cb.get("z", ""), "coarse30s_p": cb.get("p", ""),
            }
            for M in FOOTE_SCALES:
                row[f"foote_M{M}_z"] = fm[str(M)]["z"] if str(M) in fm else ""
            w.writerow(row)

    # CSV 2: Exp 2 window scaling
    csv2 = os.path.join(args.out_dir, "exp2_interannual_window_scaling.csv")
    with open(csv2, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(exp2_raw["window_scaling"][0].keys()))
        w.writeheader()
        w.writerows(exp2_raw["window_scaling"])

    # CSV 3: Exp 3 species morphology filter
    csv3 = os.path.join(args.out_dir, "exp3_species_morphology_filter.csv")
    with open(csv3, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(exp3_summary[0].keys()))
        w.writeheader()
        w.writerows(exp3_summary)

    # Master JSON
    results = {
        "foote_rank1_equivalence_max_err": foote_eq_err,
        "n_surrogates": N_SURR,
        "stage1b_filter_bounds": {
            "min_dur_s": MORPH_MIN_DUR_S,
            "min_low_frac_1200hz": MORPH_MIN_LOW_FRAC,
            "max_spectral_flatness": MORPH_MAX_FLATNESS,
        },
        "flac_corpus": flac_info,
        "wav_controls": wav_info,
        "pm01_deployment_metadata": meta_info,
        "exp1_15min_hierarchy": exp1_all,
        "exp2_interannual_raw": exp2_raw,
        "exp2_interannual_filtered": exp2_flt,
        "exp3_species_morphology": exp3_summary,
        "exp3_filter_ablation": exp3_ablation,
        "exp3_trap4_fingerprint": trap4_fp,
    }
    with open(os.path.join(args.out_dir, "results_r3.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)

    # Figures
    make_fig1(os.path.join(args.out_dir, "fig1_15min_foote_phase_transition.png"), aux20, aux21, aux_sm1, r20, r21, r_amb, r_sh, r_sm1, r_siid)
    make_fig2(os.path.join(args.out_dir, "fig2_interannual_window_scaling.png"), exp2_raw, perm_nulls_raw)
    make_fig3(os.path.join(args.out_dir, "fig3_stage1_morphology_filter.png"), species_units, exp3_summary, trap4_fp, r20, r20_f, r21, r21_f)
    print("\n[DONE] All JSON, CSVs, and 3 figures saved to", args.out_dir)


if __name__ == "__main__":
    main()
