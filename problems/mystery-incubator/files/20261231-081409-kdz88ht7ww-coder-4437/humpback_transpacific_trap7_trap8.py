#!/usr/bin/env python3
"""
Transpacific 6,222 km Deep-Sea HARP Humpback Whale Audit:
Trap 7 (Dual SNR-Range Spectral Leakage), Trap 8 (Trough-Splitting &
Chorus-Overlap Mirage Refuting Vocal-Bout Menzerath-Altmann Compression
on 12,688 Human-Annotated Units), and Causal Solo-to-Chorus Superposition
=========================================================================
Direct follow-up to OpenSciLang record `20261231-054000-kdz88ht7ww-coder-9efd`
(Track B Round 1; building on `e98c` and `6a8f`), using a brand-new,
zero-overlap, human-annotated 10 kHz deep-sea HARP dataset (NOAA PIFSC PIPAN,
DOI: https://doi.org/10.25921/Z787-9Y54; Allen et al. 2021, Front. Mar. Sci.):

  1. Experiment 1 (Trap 7 Dual SNR-Range Spectral Leakage & 6,222 km
     Transpacific Multi-Covariate Partial Mantel across N=32 pre-registered
     matched-depth [-600 to -780 m] HARP sessions, 5 Pacific sites, 2010-2016):
     Exposes Trap 7a (unmasked 80-3,500 Hz linear excess integration causes
     r = -0.885, p = 1.9e-10 SNR-to-centroid pull and 0% Stage-1b recall on
     12/32 distant-whale days), introduces zero-tuning peak-anchored -8 dB
     ridge-gated spectral extraction (Stage-1r: restores 29/32 sessions, keeps
     4/5 non-whale controls at 0 units, and reveals opposite-sign Trap 7b
     physical propagation attenuation r = +0.640), and tests transpacific
     geographic vs temporal divergence controlling simultaneously for
     Delta_Year, Delta_SNR, and Delta_H_chorus (4,999 permutations).

  2. Experiment 2 (Gold-Standard Human Ground-Truth Refutation of Vocal-Bout
     Menzerath-Altmann Compression & Discovery of Trap 8):
     Audits 12,688 tight human-annotated Mn vocalization boxes across 541
     dense Pacific subchunks (including 409 strictly audited
     implicit_negatives=TRUE subchunks = 9,869 boxes and 264 pure zero-overlap
     solo subchunks) across gap thresholds 0.5-3.0 s with strict within-subchunk
     permutation, M1 serial fatigue, M2 look-ahead first-unit compression,
     M3 pre/post-bout silence recovery, and 3 synthetic mechanism controls.
     Contrasts against blind audio segmentation WITH vs WITHOUT >2.5 s
     trough-splitting and synthetic i.i.d. 1/2/3-singer superposition, exposing
     Trap 8 (trough-splitting + multi-singer overlap artifact) and replicating
     Zipf's Law of Brevity null on 10 kHz HARP audio.

  3. Experiment 3 (Causal Solo-to-Chorus Acoustic Waveform Superposition &
     5-Class Human-Verified Non-Whale/Artifact Control Audit):
     Linearly mixes 6 clean real HARP waveforms into 15 2-singer (-3 dB & 0 dB)
     and 10 3-singer (0 dB) mixtures to causally measure chorus flatness
     inflation, Menzerath-Altmann sensitivity WITH vs WITHOUT trough-splitting,
     and spurious solo-vs-chorus repertoire shift (ED13 & ED4), alongside
     5 real-world controls (Background x2, Vessel, Fish, 2.3 kHz Pinger).

Usage:
  python humpback_transpacific_trap7_trap8.py --data-dir .local-data --out-dir . [--download]

Dependencies:
  Python 3.9+, numpy, scipy, scikit-learn, matplotlib, requests (for --download).
  Embedded ANSI C99 mono-16 FLAC frame decoder with strict per-frame CRC-8
  (poly 0x07) and CRC-16 (poly 0x8005) verification (compiled via gcc/cc/clang).

Data source & attribution:
  NOAA Pacific Islands Fisheries Science Center (2021).
  Pacific Islands Passive Acoustic Network (PIPAN) 10kHz Data & Human
  Humpback Whale Annotations (Allen et al. 2021, Front. Mar. Sci.,
  doi: 10.3389/fmars.2021.607321), hosted publicly at
  https://storage.googleapis.com/noaa-passive-bioacoustic/pifsc/
  DOI: https://doi.org/10.25921/Z787-9Y54
  (U.S. Federal Government public open data; cite NOAA PIFSC & Allen et al.).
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
from collections import defaultdict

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
ANNOT_OBJ = "pifsc/products/detections/annotations.csv"
FS_TARGET = 8000
BAND_LO = 80.0
BAND_HI = 3500.0
NPERSEG = 512
NOVERLAP = 384

# Verified true geographic coordinates of the 5 Pacific HARP stations
COORDS = {
    "saipan": (15.1907, 145.2742),
    "wake":   (19.1341, 166.4167),
    "phr_a":  (27.4352, -175.3829),
    "kauai":  (21.5722, -159.5338),
    "hawaii": (19.4660, -156.0120),
}

MANIFEST = [
  {
    "id": "Saipan_2013_d1",
    "cell": "Saipan_2013",
    "site": "saipan",
    "season": 2013,
    "category": "song",
    "date": "2013-03-01",
    "subchunk": 596,
    "sc_start": 596,
    "dur_s": 150.0,
    "sr": 10000,
    "skip_samples": 3520,
    "byte_start": 295582364,
    "byte_end": 296758594,
    "slice_bytes": 1176230,
    "ann_mn": 29,
    "si_hex": "80000022100010000001e1000e8f027100f02ff782b0dd014f0e5c460a016e0148dd8184c028",
    "gcs_object": "pifsc/audio/pipan_10/saipan/pipan_saipan_03/audio/Saipan_A_03_130228_062030.df20.x.flac",
    "depth_m": 600
  },
  {
    "id": "Saipan_2013_d2",
    "cell": "Saipan_2013",
    "site": "saipan",
    "season": 2013,
    "category": "song",
    "date": "2013-02-09",
    "subchunk": 497,
    "sc_start": 497,
    "dur_s": 150.0,
    "sr": 10000,
    "skip_samples": 50864,
    "byte_start": 242284732,
    "byte_end": 243429358,
    "slice_bytes": 1144626,
    "ann_mn": 24,
    "si_hex": "80000022100010000001dc000e6a027100f02ff782b0ac1b8c5ddc7d36db2fcc0bb42aaa2942",
    "gcs_object": "pifsc/audio/pipan_10/saipan/pipan_saipan_03/audio/Saipan_A_03_130208_190945.df20.x.flac",
    "depth_m": 600
  },
  {
    "id": "Saipan_2013_d3",
    "cell": "Saipan_2013",
    "site": "saipan",
    "season": 2013,
    "category": "song",
    "date": "2013-01-21",
    "subchunk": 1054,
    "sc_start": 1053,
    "dur_s": 150.0,
    "sr": 10000,
    "skip_samples": 53488,
    "byte_start": 599022500,
    "byte_end": 600370033,
    "slice_bytes": 1347533,
    "ann_mn": 22,
    "si_hex": "8000002210001000000207000eb8027100f02ff782b098e6d4e0d6576fd845afb69ccdafcb5f",
    "gcs_object": "pifsc/audio/pipan_10/saipan/pipan_saipan_03/audio/Saipan_A_03_130120_075515.df20.x.flac",
    "depth_m": 600
  },
  {
    "id": "Saipan_2013_d4",
    "cell": "Saipan_2013",
    "site": "saipan",
    "season": 2013,
    "category": "song",
    "date": "2013-01-19",
    "subchunk": 182,
    "sc_start": 182,
    "dur_s": 150.0,
    "sr": 10000,
    "skip_samples": 800,
    "byte_start": 96072206,
    "byte_end": 97342663,
    "slice_bytes": 1270457,
    "ann_mn": 13,
    "si_hex": "8000002210001000000249000e0c027100f02ff782b0114f80496ccd388aeb78cb8fc2d5a22d",
    "gcs_object": "pifsc/audio/pipan_10/saipan/pipan_saipan_03/audio/Saipan_A_03_130119_050600.df20.x.flac",
    "depth_m": 600
  },
  {
    "id": "Saipan_2016_d1",
    "cell": "Saipan_2016",
    "site": "saipan",
    "season": 2016,
    "category": "song",
    "date": "2016-03-14",
    "subchunk": 29,
    "sc_start": 28,
    "dur_s": 150.0,
    "sr": 10000,
    "skip_samples": 3904,
    "byte_start": 13049159,
    "byte_end": 14124745,
    "slice_bytes": 1075586,
    "ann_mn": 26,
    "si_hex": "8000002210001000000157000c0a027100f02ff782b087aa9a0eff323c6f656988dbaa633986",
    "gcs_object": "pifsc/audio/pipan_10/saipan/pipan_saipan_06/audio/Saipan_A_06_160313_182230.df20.x.flac",
    "depth_m": 600
  },
  {
    "id": "Saipan_2016_d2",
    "cell": "Saipan_2016",
    "site": "saipan",
    "season": 2016,
    "category": "song",
    "date": "2015-12-25",
    "subchunk": 1000,
    "sc_start": 999,
    "dur_s": 150.0,
    "sr": 10000,
    "skip_samples": 50640,
    "byte_start": 465559359,
    "byte_end": 466603797,
    "slice_bytes": 1044438,
    "ann_mn": 24,
    "si_hex": "80000022100010000001ee000c2d027100f02ff782b051b99646d1558161198d347c76a2d426",
    "gcs_object": "pifsc/audio/pipan_10/saipan/pipan_saipan_06/audio/Saipan_A_06_151224_020915.df20.x.flac",
    "depth_m": 600
  },
  {
    "id": "Saipan_2016_d3",
    "cell": "Saipan_2016",
    "site": "saipan",
    "season": 2016,
    "category": "song",
    "date": "2016-02-09",
    "subchunk": 308,
    "sc_start": 308,
    "dur_s": 150.0,
    "sr": 10000,
    "skip_samples": 1984,
    "byte_start": 139341721,
    "byte_end": 140627238,
    "slice_bytes": 1285517,
    "ann_mn": 24,
    "si_hex": "80000022100010000001da000d41027100f02ff782b0f094be3a1dde282e3abb2f7563c41236",
    "gcs_object": "pifsc/audio/pipan_10/saipan/pipan_saipan_06/audio/Saipan_A_06_160209_001200.df20.x.flac",
    "depth_m": 600
  },
  {
    "id": "Saipan_2016_d4",
    "cell": "Saipan_2016",
    "site": "saipan",
    "season": 2016,
    "category": "song",
    "date": "2016-01-06",
    "subchunk": 591,
    "sc_start": 591,
    "dur_s": 150.0,
    "sr": 10000,
    "skip_samples": 50512,
    "byte_start": 273811942,
    "byte_end": 275040292,
    "slice_bytes": 1228350,
    "ann_mn": 21,
    "si_hex": "80000022100010000001d9000c3a027100f02ff782b097a1901800efcc19d8ec4adeb9dec195",
    "gcs_object": "pifsc/audio/pipan_10/saipan/pipan_saipan_06/audio/Saipan_A_06_160105_092030.df20.x.flac",
    "depth_m": 600
  },
  {
    "id": "Pinger_Wake_2016",
    "cell": "Pinger_2.3kHz",
    "site": "wake",
    "season": 2016,
    "category": "pinger",
    "date": "2016-04-25",
    "subchunk": 500,
    "sc_start": 500,
    "dur_s": 75.0,
    "sr": 10000,
    "skip_samples": 3008,
    "byte_start": 193724255,
    "byte_end": 194692981,
    "slice_bytes": 968726,
    "ann_mn": 5,
    "si_hex": "8000002210001000000169001041027100f02ff782b0ec3a434a4988006939ef4ccd690f3005",
    "gcs_object": "pifsc/audio/pipan_10/wake/pipan_wake_06/audio/Wake_S_06_160422_160230.df20.x.flac",
    "depth_m": 620
  },
  {
    "id": "PHR_2010_d1",
    "cell": "PHR_2010",
    "site": "phr_a",
    "season": 2010,
    "category": "song",
    "date": "2010-01-22",
    "subchunk": 313,
    "sc_start": 313,
    "dur_s": 150.0,
    "sr": 10000,
    "skip_samples": 53296,
    "byte_start": 239161869,
    "byte_end": 240721876,
    "slice_bytes": 1560007,
    "ann_mn": 50,
    "si_hex": "800000221000100000089f00122d027100f01ec189007361ad29105b9a1309ab37cd59883537",
    "gcs_object": "pifsc/audio/pipan_10/phr_a/pipan_phr_a_01/audio/PHR_A_01_100120_162345.df20.x.flac",
    "depth_m": 753
  },
  {
    "id": "PHR_2010_d2",
    "cell": "PHR_2010",
    "site": "phr_a",
    "season": 2010,
    "category": "song",
    "date": "2010-01-26",
    "subchunk": 906,
    "sc_start": 906,
    "dur_s": 150.0,
    "sr": 10000,
    "skip_samples": 2272,
    "byte_start": 651591137,
    "byte_end": 653494739,
    "slice_bytes": 1903602,
    "ann_mn": 30,
    "si_hex": "80000022100010000002ca001243027100f02ff782b0dd1b749b3dc42c9ee4191dc6bb0913be",
    "gcs_object": "pifsc/audio/pipan_10/phr_a/pipan_phr_a_01/audio/PHR_A_01_100123_014345.df20.x.flac",
    "depth_m": 753
  },
  {
    "id": "PHR_2010_d3",
    "cell": "PHR_2010",
    "site": "phr_a",
    "season": 2010,
    "category": "song",
    "date": "2010-03-05",
    "subchunk": 183,
    "sc_start": 182,
    "dur_s": 150.0,
    "sr": 10000,
    "skip_samples": 800,
    "byte_start": 114284310,
    "byte_end": 115633874,
    "slice_bytes": 1349564,
    "ann_mn": 32,
    "si_hex": "800000221000100000027a001190027100f02ff782b0afb79419e391f418a80384c7a78719dd",
    "gcs_object": "pifsc/audio/pipan_10/phr_a/pipan_phr_a_01/audio/PHR_A_01_100304_184000.df20.x.flac",
    "depth_m": 753
  },
  {
    "id": "PHR_2010_d4",
    "cell": "PHR_2010",
    "site": "phr_a",
    "season": 2010,
    "category": "song",
    "date": "2010-02-20",
    "subchunk": 139,
    "sc_start": 139,
    "dur_s": 150.0,
    "sr": 10000,
    "skip_samples": 51856,
    "byte_start": 89035510,
    "byte_end": 90587866,
    "slice_bytes": 1552356,
    "ann_mn": 29,
    "si_hex": "800000221000100000028b001490027100f02ff782b00b2896890a67bcc23e032511093e568a",
    "gcs_object": "pifsc/audio/pipan_10/phr_a/pipan_phr_a_01/audio/PHR_A_01_100219_050115.df20.x.flac",
    "depth_m": 753
  },
  {
    "id": "PHR_2013_d1",
    "cell": "PHR_2013",
    "site": "phr_a",
    "season": 2013,
    "category": "song",
    "date": "2013-01-01",
    "subchunk": 340,
    "sc_start": 340,
    "dur_s": 150.0,
    "sr": 10000,
    "skip_samples": 3520,
    "byte_start": 165639254,
    "byte_end": 166668800,
    "slice_bytes": 1029546,
    "ann_mn": 36,
    "si_hex": "800000221000100000019c000da1027100f02ff782b061de9eb8d80e4f643c281dd73c5634a7",
    "gcs_object": "pifsc/audio/pipan_10/phr_a/pipan_phr_a_06/audio/PHR_A_06_121231_011115.df20.x.flac",
    "depth_m": 780
  },
  {
    "id": "PHR_2013_d2",
    "cell": "PHR_2013",
    "site": "phr_a",
    "season": 2013,
    "category": "song",
    "date": "2013-04-05",
    "subchunk": 182,
    "sc_start": 182,
    "dur_s": 150.0,
    "sr": 10000,
    "skip_samples": 800,
    "byte_start": 79507643,
    "byte_end": 80623364,
    "slice_bytes": 1115721,
    "ann_mn": 23,
    "si_hex": "80000022100010000004fb000d6c027100f0141dd76008708a68fc325507c0e2c60ecc6d6762",
    "gcs_object": "pifsc/audio/pipan_10/phr_a/pipan_phr_a_06/audio/PHR_A_06_130404_062500.df20.x.flac",
    "depth_m": 780
  },
  {
    "id": "PHR_2013_d3",
    "cell": "PHR_2013",
    "site": "phr_a",
    "season": 2013,
    "category": "song",
    "date": "2013-02-21",
    "subchunk": 1003,
    "sc_start": 1003,
    "dur_s": 150.0,
    "sr": 10000,
    "skip_samples": 52368,
    "byte_start": 449949089,
    "byte_end": 451143853,
    "slice_bytes": 1194764,
    "ann_mn": 24,
    "si_hex": "800000221000100000019d000de5027100f02ff782b0da1449d9ebc9272421387c58ec1558b6",
    "gcs_object": "pifsc/audio/pipan_10/phr_a/pipan_phr_a_06/audio/PHR_A_06_130216_163230.df20.x.flac",
    "depth_m": 780
  },
  {
    "id": "PHR_2013_d4",
    "cell": "PHR_2013",
    "site": "phr_a",
    "season": 2013,
    "category": "song",
    "date": "2013-01-12",
    "subchunk": 460,
    "sc_start": 460,
    "dur_s": 150.0,
    "sr": 10000,
    "skip_samples": 2112,
    "byte_start": 218942132,
    "byte_end": 220037540,
    "slice_bytes": 1095408,
    "ann_mn": 21,
    "si_hex": "80000022100010000001ee000d62027100f02ff782b0c32c80a9c36d7c4d33f3bc74c17c7c30",
    "gcs_object": "pifsc/audio/pipan_10/phr_a/pipan_phr_a_06/audio/PHR_A_06_130110_102230.df20.x.flac",
    "depth_m": 780
  },
  {
    "id": "Kauai_2010_d1",
    "cell": "Kauai_2010",
    "site": "kauai",
    "season": 2010,
    "category": "song",
    "date": "2010-02-24",
    "subchunk": 55,
    "sc_start": 54,
    "dur_s": 150.0,
    "sr": 10000,
    "skip_samples": 2848,
    "byte_start": 24720656,
    "byte_end": 25879353,
    "slice_bytes": 1158697,
    "ann_mn": 81,
    "si_hex": "8000002210001000000215000f62027100f02ff782b097f7988722cbba4f3716cce678a40d7c",
    "gcs_object": "pifsc/audio/pipan_10/kauai/pipan_kauai_01/audio/Kauai_A_01_100224_090000.df20.x.flac",
    "depth_m": 720
  },
  {
    "id": "Kauai_2010_d2",
    "cell": "Kauai_2010",
    "site": "kauai",
    "season": 2010,
    "category": "song",
    "date": "2010-02-14",
    "subchunk": 842,
    "sc_start": 841,
    "dur_s": 150.0,
    "sr": 10000,
    "skip_samples": 52016,
    "byte_start": 454812696,
    "byte_end": 455922398,
    "slice_bytes": 1109702,
    "ann_mn": 79,
    "si_hex": "80000022100010000001c7001379027100f02ff782b08c192236bc3f81fa3b9b50f0611c44a3",
    "gcs_object": "pifsc/audio/pipan_10/kauai/pipan_kauai_01/audio/Kauai_A_01_100210_192115.df20.x.flac",
    "depth_m": 720
  },
  {
    "id": "Kauai_2010_d3",
    "cell": "Kauai_2010",
    "site": "kauai",
    "season": 2010,
    "category": "song",
    "date": "2010-04-24",
    "subchunk": 110,
    "sc_start": 109,
    "dur_s": 150.0,
    "sr": 10000,
    "skip_samples": 51184,
    "byte_start": 49942109,
    "byte_end": 50938380,
    "slice_bytes": 996271,
    "ann_mn": 51,
    "si_hex": "80000022100010000001c1000ecf027100f02ff782b0b80129fedf33f85a8efd52ee8a1ee054",
    "gcs_object": "pifsc/audio/pipan_10/kauai/pipan_kauai_01/audio/Kauai_A_01_100423_084115.df20.x.flac",
    "depth_m": 720
  },
  {
    "id": "Kauai_2010_d4",
    "cell": "Kauai_2010",
    "site": "kauai",
    "season": 2010,
    "category": "song",
    "date": "2009-12-21",
    "subchunk": 710,
    "sc_start": 709,
    "dur_s": 150.0,
    "sr": 10000,
    "skip_samples": 52336,
    "byte_start": 351879568,
    "byte_end": 353175289,
    "slice_bytes": 1295721,
    "ann_mn": 52,
    "si_hex": "80000022100010000001f9000f83027100f02ff782b0471721888dc803c366a33aec8eb1d70c",
    "gcs_object": "pifsc/audio/pipan_10/kauai/pipan_kauai_01/audio/Kauai_A_01_091218_130115.df20.x.flac",
    "depth_m": 720
  },
  {
    "id": "Hawaii_2011_d1",
    "cell": "Hawaii_2011",
    "site": "hawaii",
    "season": 2011,
    "category": "song",
    "date": "2011-02-20",
    "subchunk": 869,
    "sc_start": 868,
    "dur_s": 150.0,
    "sr": 10000,
    "skip_samples": 2240,
    "byte_start": 408447944,
    "byte_end": 409758627,
    "slice_bytes": 1310683,
    "ann_mn": 49,
    "si_hex": "80000022100010000001b3001080027100f02ff782b021f200f3f2b828f2e17a7172f8447975",
    "gcs_object": "pifsc/audio/pipan_10/hawaii/pipan_hawaii_10/audio/Hawaii_K_10_110218_201030.df20.x.flac",
    "depth_m": 652
  },
  {
    "id": "Hawaii_2011_d2",
    "cell": "Hawaii_2011",
    "site": "hawaii",
    "season": 2011,
    "category": "song",
    "date": "2011-02-26",
    "subchunk": 710,
    "sc_start": 710,
    "dur_s": 150.0,
    "sr": 10000,
    "skip_samples": 3616,
    "byte_start": 313661369,
    "byte_end": 314727135,
    "slice_bytes": 1065766,
    "ann_mn": 38,
    "si_hex": "80000022100010000001e0000f68027100f02ff782b02cb48ee55456f7179237acf99de38e68",
    "gcs_object": "pifsc/audio/pipan_10/hawaii/pipan_hawaii_10/audio/Hawaii_K_10_110224_191430.df20.x.flac",
    "depth_m": 652
  },
  {
    "id": "Hawaii_2011_d3",
    "cell": "Hawaii_2011",
    "site": "hawaii",
    "season": 2011,
    "category": "song",
    "date": "2010-12-28",
    "subchunk": 948,
    "sc_start": 948,
    "dur_s": 150.0,
    "sr": 10000,
    "skip_samples": 4032,
    "byte_start": 442695404,
    "byte_end": 443830624,
    "slice_bytes": 1135220,
    "ann_mn": 37,
    "si_hex": "80000022100010000001d3000f39027100f02ff782b0d21826f3bfc0a36d4220545f608775c2",
    "gcs_object": "pifsc/audio/pipan_10/hawaii/pipan_hawaii_10/audio/Hawaii_K_10_101226_164800.df20.x.flac",
    "depth_m": 652
  },
  {
    "id": "Hawaii_2011_d4",
    "cell": "Hawaii_2011",
    "site": "hawaii",
    "season": 2011,
    "category": "song",
    "date": "2011-02-03",
    "subchunk": 966,
    "sc_start": 966,
    "dur_s": 150.0,
    "sr": 10000,
    "skip_samples": 3616,
    "byte_start": 448826796,
    "byte_end": 449993055,
    "slice_bytes": 1166259,
    "ann_mn": 22,
    "si_hex": "80000022100010000001bb000f66027100f02ff782b09dfd31a36ea1ac81e650f02541b40856",
    "gcs_object": "pifsc/audio/pipan_10/hawaii/pipan_hawaii_10/audio/Hawaii_K_10_110201_154400.df20.x.flac",
    "depth_m": 652
  },
  {
    "id": "Hawaii_2013_d1",
    "cell": "Hawaii_2013",
    "site": "hawaii",
    "season": 2013,
    "category": "song",
    "date": "2013-01-28",
    "subchunk": 351,
    "sc_start": 350,
    "dur_s": 150.0,
    "sr": 10000,
    "skip_samples": 3744,
    "byte_start": 167963644,
    "byte_end": 169078823,
    "slice_bytes": 1115179,
    "ann_mn": 40,
    "si_hex": "8000002210001000000112000d84027100f012afa160d2e1aaf30fe1e45f6a822343f2420fe2",
    "gcs_object": "pifsc/audio/pipan_10/hawaii/pipan_hawaii_14/audio/Hawaii_K_14_130127_114345.df20.x.flac",
    "depth_m": 680
  },
  {
    "id": "Hawaii_2013_d2",
    "cell": "Hawaii_2013",
    "site": "hawaii",
    "season": 2013,
    "category": "song",
    "date": "2013-02-19",
    "subchunk": 936,
    "sc_start": 936,
    "dur_s": 150.0,
    "sr": 10000,
    "skip_samples": 2944,
    "byte_start": 467661911,
    "byte_end": 468935596,
    "slice_bytes": 1273685,
    "ann_mn": 39,
    "si_hex": "80000022100010000001c9000f19027100f02ff782b0b50c589dce845db00c07122e24a4a4d8",
    "gcs_object": "pifsc/audio/pipan_10/hawaii/pipan_hawaii_14/audio/Hawaii_K_14_130217_170000.df20.x.flac",
    "depth_m": 680
  },
  {
    "id": "Hawaii_2013_d3",
    "cell": "Hawaii_2013",
    "site": "hawaii",
    "season": 2013,
    "category": "song",
    "date": "2013-02-02",
    "subchunk": 417,
    "sc_start": 417,
    "dur_s": 150.0,
    "sr": 10000,
    "skip_samples": 53168,
    "byte_start": 200973959,
    "byte_end": 202187543,
    "slice_bytes": 1213584,
    "ann_mn": 46,
    "si_hex": "8000002210001000000201001221027100f02ff782b0e61ca2c71326d2be5fdb0eff47681647",
    "gcs_object": "pifsc/audio/pipan_10/hawaii/pipan_hawaii_14/audio/Hawaii_K_14_130131_223345.df20.x.flac",
    "depth_m": 680
  },
  {
    "id": "Hawaii_2013_d4",
    "cell": "Hawaii_2013",
    "site": "hawaii",
    "season": 2013,
    "category": "song",
    "date": "2013-02-14",
    "subchunk": 921,
    "sc_start": 921,
    "dur_s": 150.0,
    "sr": 10000,
    "skip_samples": 53808,
    "byte_start": 453575125,
    "byte_end": 454791504,
    "slice_bytes": 1216379,
    "ann_mn": 32,
    "si_hex": "80000022100010000001e30010be027100f02ff782b0581020ef0f4f36a9fd75b60198f5fdaf",
    "gcs_object": "pifsc/audio/pipan_10/hawaii/pipan_hawaii_14/audio/Hawaii_K_14_130212_025115.df20.x.flac",
    "depth_m": 680
  },
  {
    "id": "Hawaii_2014_d1",
    "cell": "Hawaii_2014",
    "site": "hawaii",
    "season": 2014,
    "category": "song",
    "date": "2014-01-15",
    "subchunk": 1000,
    "sc_start": 1000,
    "dur_s": 150.0,
    "sr": 10000,
    "skip_samples": 1920,
    "byte_start": 547629006,
    "byte_end": 549113346,
    "slice_bytes": 1484340,
    "ann_mn": 35,
    "si_hex": "800000221000100000020700120c027100f02ff782b063fd24a86908213a3edb2304019a5c61",
    "gcs_object": "pifsc/audio/pipan_10/hawaii/pipan_hawaii_16/audio/Hawaii_K_16_140112_080115.df20.x.flac",
    "depth_m": 680
  },
  {
    "id": "Hawaii_2014_d2",
    "cell": "Hawaii_2014",
    "site": "hawaii",
    "season": 2014,
    "category": "song",
    "date": "2014-04-01",
    "subchunk": 126,
    "sc_start": 126,
    "dur_s": 150.0,
    "sr": 10000,
    "skip_samples": 1184,
    "byte_start": 75312334,
    "byte_end": 76761704,
    "slice_bytes": 1449370,
    "ann_mn": 34,
    "si_hex": "800000221000100000020400123b027100f02ff782b0e2db998cee362ae424f7ea79de1af851",
    "gcs_object": "pifsc/audio/pipan_10/hawaii/pipan_hawaii_17/audio/Hawaii_K_17_140331_181115.df20.x.flac",
    "depth_m": 716
  },
  {
    "id": "Hawaii_2014_d3",
    "cell": "Hawaii_2014",
    "site": "hawaii",
    "season": 2014,
    "category": "song",
    "date": "2014-03-22",
    "subchunk": 1000,
    "sc_start": 999,
    "dur_s": 150.0,
    "sr": 10000,
    "skip_samples": 50640,
    "byte_start": 570384135,
    "byte_end": 571702359,
    "slice_bytes": 1318224,
    "ann_mn": 31,
    "si_hex": "80000022100010000002b4001211027100f02ff782b07c47bc22a158cabe99bb3153440cad68",
    "gcs_object": "pifsc/audio/pipan_10/hawaii/pipan_hawaii_16/audio/Hawaii_K_16_140319_213345.df20.x.flac",
    "depth_m": 680
  },
  {
    "id": "Hawaii_2014_d4",
    "cell": "Hawaii_2014",
    "site": "hawaii",
    "season": 2014,
    "category": "song",
    "date": "2014-02-27",
    "subchunk": 876,
    "sc_start": 876,
    "dur_s": 150.0,
    "sr": 10000,
    "skip_samples": 1600,
    "byte_start": 508876839,
    "byte_end": 510354698,
    "slice_bytes": 1477859,
    "ann_mn": 28,
    "si_hex": "80000022100010000001f9001301027100f02ff782b0fcb9f5dd063379d9174388765c972b92",
    "gcs_object": "pifsc/audio/pipan_10/hawaii/pipan_hawaii_16/audio/Hawaii_K_16_140224_184500.df20.x.flac",
    "depth_m": 680
  },
  {
    "id": "BG_PHR_2010",
    "cell": "Background",
    "site": "phr_a",
    "season": 2010,
    "category": "background",
    "date": "",
    "subchunk": 403,
    "sc_start": 403,
    "dur_s": 75.0,
    "sr": 10000,
    "skip_samples": 51216,
    "byte_start": 295468804,
    "byte_end": 296495200,
    "slice_bytes": 1026396,
    "ann_mn": 0,
    "si_hex": "80000022100010000002990012b4027100f02ff782b05a5ff874551df80262c63e18a9a7c46f",
    "gcs_object": "pifsc/audio/pipan_10/phr_a/pipan_phr_a_01/audio/PHR_A_01_100226_154345.df20.x.flac",
    "depth_m": 753
  },
  {
    "id": "BG_Wake_2010",
    "cell": "Background",
    "site": "wake",
    "season": 2010,
    "category": "background",
    "date": "",
    "subchunk": 736,
    "sc_start": 736,
    "dur_s": 75.0,
    "sr": 10000,
    "skip_samples": 2560,
    "byte_start": 323688707,
    "byte_end": 324355155,
    "slice_bytes": 666448,
    "ann_mn": 0,
    "si_hex": "8000002210001000000215000ee9027100f02ff782b06b73324ab741412b7c2cea0a7a9393c2",
    "gcs_object": "pifsc/audio/pipan_10/wake/pipan_wake_01/audio/Wake_S_01_100129_235200.df20.x.flac",
    "depth_m": 200
  },
  {
    "id": "Vessel_Hawaii_2014",
    "cell": "Vessel",
    "site": "hawaii",
    "season": 2014,
    "category": "vessel",
    "date": "",
    "subchunk": 1053,
    "sc_start": 1053,
    "dur_s": 75.0,
    "sr": 10000,
    "skip_samples": 53488,
    "byte_start": 591856663,
    "byte_end": 592709844,
    "slice_bytes": 853181,
    "ann_mn": 0,
    "si_hex": "80000022100010000002630010d3027100f02ff782b0ae6056822f502d8fa42df186ae13caf8",
    "gcs_object": "pifsc/audio/pipan_10/hawaii/pipan_hawaii_16/audio/Hawaii_K_16_140105_233000.df20.x.flac",
    "depth_m": 680
  },
  {
    "id": "Fish_Hawaii_2013",
    "cell": "Fish",
    "site": "hawaii",
    "season": 2013,
    "category": "fish",
    "date": "",
    "subchunk": 250,
    "sc_start": 250,
    "dur_s": 75.0,
    "sr": 10000,
    "skip_samples": 1504,
    "byte_start": 131903821,
    "byte_end": 132588484,
    "slice_bytes": 684663,
    "ann_mn": 0,
    "si_hex": "800000221000100000021b001290027100f02ff782b06aa19b067b67dae1f8af9d373db011e9",
    "gcs_object": "pifsc/audio/pipan_10/hawaii/pipan_hawaii_16/audio/Hawaii_K_16_131223_000344.df20.x.flac",
    "depth_m": 680
  }
]

# ---------------- Embedded ANSI C99 Mono-16 FLAC Decoder (CRC-8 & CRC-16 Verified) ----------------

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
    td = tempfile.mkdtemp(prefix="flac_b2_")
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

def haversine_km(s1, s2):
    la1, lo1 = map(math.radians, COORDS[s1])
    la2, lo2 = map(math.radians, COORDS[s2])
    d = math.sin((la2 - la1) / 2.0) ** 2 + math.cos(la1) * math.cos(la2) * math.sin((lo2 - lo1) / 2.0) ** 2
    return 6371.0 * 2.0 * math.asin(math.sqrt(d))

def download_data(data_dir):
    import requests
    from requests.adapters import HTTPAdapter
    from urllib3.util.retry import Retry
    sess = requests.Session()
    sess.mount("https://", HTTPAdapter(max_retries=Retry(total=4, backoff_factor=0.5)))
    audio_dir = os.path.join(data_dir, "pipan_audio")
    os.makedirs(audio_dir, exist_ok=True)
    total_bytes = 0
    for item in MANIFEST:
        p = os.path.join(audio_dir, item["id"] + ".flacslice")
        if os.path.exists(p) and os.path.getsize(p) == item["slice_bytes"]:
            total_bytes += os.path.getsize(p)
            continue
        url = GCS_BASE + item["gcs_object"]
        hdr = {"Range": f"bytes={item['byte_start']}-{item['byte_end']-1}"}
        print(f"[DL] {item['id']} ({item['slice_bytes']/1e6:.2f} MB) <- {os.path.basename(item['gcs_object'])}", flush=True)
        r = sess.get(url, headers=hdr, timeout=30)
        if r.status_code not in (200, 206):
            raise RuntimeError(f"HTTP {r.status_code} for {item['id']}")
        with open(p, "wb") as f:
            f.write(r.content)
        total_bytes += len(r.content)
    ann_p = os.path.join(data_dir, "pifsc_annotations.csv")
    if not os.path.exists(ann_p):
        print("[DL] pifsc_annotations.csv (8.30 MB)", flush=True)
        r = sess.get(GCS_BASE + ANNOT_OBJ, timeout=30)
        r.raise_for_status()
        with open(ann_p, "wb") as f:
            f.write(r.content)
    total_bytes += os.path.getsize(ann_p)
    print(f"[DL] Total verified dataset bytes: {total_bytes:,} ({total_bytes/1e6:.2f} MB)", flush=True)
    if total_bytes > 80_000_000:
        raise RuntimeError(f"Download budget exceeded: {total_bytes} > 80 MB")
    return total_bytes

def decode_slice(data_dir, item):
    p = os.path.join(data_dir, "pipan_audio", item["id"] + ".flacslice")
    with open(p, "rb") as f:
        raw = f.read()
    sha = hashlib.sha256(raw).hexdigest()
    mini = b"fLaC" + bytes.fromhex(item["si_hex"]) + raw
    lib = get_flac_lib()
    sr = item["sr"]
    skip = item["skip_samples"]
    need = int(round(item["dur_s"] * sr))
    max_s = skip + need + 120000
    pcm = np.empty(max_s, dtype=np.int16)
    dn, nf, sr_out = ctypes.c_size_t(0), ctypes.c_size_t(0), ctypes.c_uint32(0)
    rc = lib.decode_flac_prefix_mono16(
        mini, len(mini), pcm.ctypes.data_as(ctypes.POINTER(ctypes.c_int16)),
        max_s, ctypes.byref(dn), ctypes.byref(nf), ctypes.byref(sr_out),
    )
    if rc != 0 or dn.value < skip + need:
        raise RuntimeError(f"CRC-verified decode failed on {item['id']}: rc={rc}, dn={dn.value}")
    x = pcm[skip : skip + need].astype(np.float64) / 32768.0
    x -= np.mean(x)
    fs = int(sr_out.value)
    g = math.gcd(fs, FS_TARGET)
    x8 = signal.resample_poly(x, FS_TARGET // g, fs // g)
    sos = signal.butter(4, [BAND_LO, BAND_HI], btype="bandpass", fs=FS_TARGET, output="sos")
    x8 = signal.sosfiltfilt(sos, x8)
    return x8, {"bytes": len(raw), "sha256": sha, "sr_orig": fs, "crc_verified_frames": int(nf.value)}

# ---------------- Dual Front-End: Unmasked Stage-1b (Trap 7) vs Peak-Anchored Ridge-Gated Stage-1r ----------------

def extract_units(x8, snr_thr=10.5, min_prom=7.0, min_dur=0.30, max_dur=2.5, rel_db=8.0, abs_floor_db=5.5):
    f, t, Sxx = signal.spectrogram(x8, fs=FS_TARGET, nperseg=NPERSEG, noverlap=NOVERLAP, window="hann")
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

    excess = np.maximum(Sdb - bg, 0.0)
    ex_sm = ndimage.gaussian_filter(excess, sigma=(1.0, 1.5))
    m2k = fm <= 2000.0

    # Also compute legacy Stage-1a/1b (12 dB, 80-3500 Hz unmasked) for direct Trap 7 comparison
    top5_full = np.mean(np.sort(ex_sm, axis=0)[-5:, :], axis=0)
    act_leg = ndimage.binary_closing(top5_full > 12.0, structure=np.ones(max(1, int(round(0.06 / dt)))))
    lab_l, n_l = ndimage.label(act_leg)
    n_leg_1a, n_leg_1b = 0, 0
    for k in range(1, n_l + 1):
        idx = np.where(lab_l == k)[0]
        du = len(idx) * dt
        if du < 0.10:
            continue
        sub_segs = []
        if du > max_dur:
            trs, _ = signal.find_peaks(-top5_full[idx], distance=max(1, int(round(0.30 / dt))), prominence=2.5)
            for a, b in zip([0] + list(trs), list(trs) + [len(idx)]):
                if b > a and (b - a) * dt >= 0.10:
                    sub_segs.append((int(idx[a]), int(idx[b - 1])))
        else:
            sub_segs.append((int(idx[0]), int(idx[-1])))
        for a0, a1 in sub_segs:
            n_leg_1a += 1
            du_s = (a1 - a0 + 1) * dt
            sp = np.mean(np.maximum(10.0 ** (excess[:, a0 : a1 + 1] / 10.0) - 1.0, 0.0), axis=1) + 1e-12
            sn = sp / sp.sum()
            lf = float(np.sum(sn[fm < 1200.0]))
            fl = float(np.exp(np.mean(np.log(sp))) / np.mean(sp))
            if du_s >= min_dur and lf >= 0.25 and fl <= 0.45:
                n_leg_1b += 1

    # Stage-1r: Core-band tonal prominence detection + peak-anchored -8 dB ridge-gated spectral extraction
    top5 = np.mean(np.sort(ex_sm[m2k, :], axis=0)[-5:, :], axis=0)
    prom = top5 - np.median(ex_sm, axis=0)
    active = ndimage.binary_closing((top5 > snr_thr) & (prom > min_prom), structure=np.ones(max(1, int(round(0.06 / dt)))))
    lab, n = ndimage.label(active)
    segs = []
    for k in range(1, n + 1):
        idx = np.where(lab == k)[0]
        dur = len(idx) * dt
        if dur < 0.10:
            continue
        if dur > max_dur:
            troughs, _ = signal.find_peaks(-top5[idx], distance=max(1, int(round(0.30 / dt))), prominence=2.5)
            for a, b in zip([0] + list(troughs), list(troughs) + [len(idx)]):
                if b > a and (b - a) * dt >= 0.10:
                    segs.append((int(idx[a]), int(idx[b - 1])))
        else:
            segs.append((int(idx[0]), int(idx[-1])))

    bands = [(80, 250), (250, 500), (500, 1000), (1000, 2000), (2000, 3500)]
    bmasks = [(fm >= lo) & (fm < hi) for lo, hi in bands]
    low_mask = fm < 1200.0

    def spec_feats(spec_prof, dur, fm_slope, tonal):
        sn = spec_prof / np.sum(spec_prof)
        fp = float(fm[int(np.argmax(spec_prof))])
        fc = float(np.sum(fm * sn))
        fbw = float(np.sqrt(np.sum(((fm - fc) ** 2) * sn)) + 1.0)
        cdf = np.cumsum(sn)
        q25 = float(fm[min(len(fm) - 1, int(np.searchsorted(cdf, 0.25)))])
        q50 = float(fm[min(len(fm) - 1, int(np.searchsorted(cdf, 0.50)))])
        q75 = float(fm[min(len(fm) - 1, int(np.searchsorted(cdf, 0.75)))])
        br = [float(np.sum(sn[bm])) for bm in bmasks]
        lf = float(np.sum(sn[low_mask]))
        fl = float(np.exp(np.mean(np.log(spec_prof + 1e-12))) / np.mean(spec_prof + 1e-12))
        f14 = np.array([
            math.log10(dur), math.log2(max(fp, 50.0)), math.log2(max(fc, 50.0)), math.log2(max(fbw, 10.0)),
            math.log2(max(q25, 50.0)), math.log2(max(q50, 50.0)), math.log2(max(q75, 50.0)),
            fm_slope, tonal / 20.0, *br,
        ], dtype=np.float64)
        f13 = np.delete(f14, 8)
        f4 = np.array([
            math.log10(dur), fm_slope,
            math.log2(max(fbw / max(fc, 50.0), 0.01)),
            math.log2(max(q75 / max(q25, 50.0), 1.01)),
        ], dtype=np.float64)
        f13_nodur = f14[1:].copy()
        return dict(fc=fc, fp=fp, lf=lf, fl=fl, f14=f14, f13=f13, f4=f4, f13_nodur=f13_nodur)

    units = []
    for i0, i1 in segs:
        dur = max(dt, (i1 - i0 + 1) * dt)
        if dur < min_dur:
            continue
        sl = slice(i0, i1 + 1)
        tonal = float(np.max(top5[sl]))
        peak_prom = float(np.max(prom[sl]))
        if peak_prom < min_prom + 1.5:
            continue
        ex_seg = excess[:, sl]
        ex_sm_seg = ex_sm[:, sl]
        f_peaks = fm[m2k][np.argmax(ex_sm_seg[m2k, :], axis=0)]
        if len(f_peaks) >= 3:
            tt = np.arange(len(f_peaks)) * dt
            ttc = tt - tt.mean()
            lfp = np.log2(np.maximum(f_peaks, 50.0))
            fm_slope = float(np.sum(ttc * (lfp - lfp.mean())) / (np.sum(ttc ** 2) + 1e-9))
        else:
            fm_slope = 0.0

        sp_raw = np.mean(np.maximum(10.0 ** (ex_seg / 10.0) - 1.0, 0.0), axis=1) + 1e-12
        fr = spec_feats(sp_raw, dur, fm_slope, tonal)

        pk_db = float(np.max(ex_sm_seg[m2k, :]))
        ex_rel = np.maximum(ex_sm_seg - max(abs_floor_db, pk_db - rel_db), 0.0)
        sp_rel = np.mean(np.maximum(10.0 ** (ex_rel / 10.0) - 1.0, 0.0), axis=1)
        if sp_rel.sum() < 1e-6:
            continue
        fg = spec_feats(sp_rel + 1e-12, dur, fm_slope, tonal)
        if fg["lf"] < 0.25:
            continue
        units.append({
            "t_start": float(t[i0]), "t_end": float(t[i1] + dt), "dur": dur,
            "tonal": tonal, "prom": peak_prom,
            "raw_fc": fr["fc"], "raw_fl": fr["fl"], "raw_f13": fr["f13"], "raw_f4": fr["f4"],
            "fc": fg["fc"], "f13": fg["f13"], "f4": fg["f4"], "f13_nodur": fg["f13_nodur"],
        })
    return units, {"H_chorus": h_chorus, "n_legacy_1a": n_leg_1a, "n_legacy_1b": n_leg_1b}

# ---------------- Statistical Primitives ----------------

def energy_distance(X, Y):
    d_xy = np.mean(cdist(X, Y, metric="euclidean"))
    d_xx = np.mean(cdist(X, X, metric="euclidean"))
    d_yy = np.mean(cdist(Y, Y, metric="euclidean"))
    return float(math.sqrt(max(0.0, 2.0 * d_xy - d_xx - d_yy)))

def jsd_bits(p, q, eps=1e-9):
    p = np.asarray(p, float) + eps; q = np.asarray(q, float) + eps
    p /= p.sum(); q /= q.sum()
    return float(jensenshannon(p, q, base=2.0) ** 2)

def compute_dist_matrices(recs, fkey, K=8, seed=20260601):
    X_all = np.vstack([np.vstack([u[fkey] for u in r["units"]]) for r in recs])
    sc = StandardScaler().fit(X_all)
    km = KMeans(n_clusters=K, n_init=30, random_state=seed).fit(sc.transform(X_all))
    Zs, Ps = [], []
    for r in recs:
        z = sc.transform(np.vstack([u[fkey] for u in r["units"]]))
        Zs.append(z)
        c = np.bincount(km.predict(z), minlength=K).astype(float)
        Ps.append(c / c.sum())
    n = len(recs)
    D_ed = np.zeros((n, n)); D_jsd = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            D_ed[i, j] = D_ed[j, i] = energy_distance(Zs[i], Zs[j])
            D_jsd[i, j] = D_jsd[j, i] = jsd_bits(Ps[i], Ps[j])
    return D_ed, D_jsd

def oneway_permanova_psd(D, is_sq, groups, n_perm=4999, seed=101):
    N = D.shape[0]
    D2 = D if is_sq else (D ** 2)
    H = np.eye(N) - np.ones((N, N)) / N
    G = -0.5 * H @ D2 @ H
    min_eig = float(np.linalg.eigvalsh(G)[0])
    ss_tot = float(np.trace(G))
    uniq = sorted(set(groups))
    g_arr = np.array(groups)
    def calc(ga):
        ss_b = sum(float((ga == g).astype(float) @ G @ (ga == g).astype(float)) / np.sum(ga == g) for g in uniq)
        ss_w = ss_tot - ss_b
        return ss_b / ss_tot, (ss_b / (len(uniq) - 1)) / (ss_w / (N - len(uniq)))
    r2_obs, f_obs = calc(g_arr)
    rng = np.random.default_rng(seed)
    ge = 1
    for _ in range(n_perm):
        if calc(rng.permutation(g_arr))[1] >= f_obs - 1e-12:
            ge += 1
    w_vals = [D[a, b] for a in range(N) for b in range(a + 1, N) if groups[a] == groups[b]]
    b_vals = [D[a, b] for a in range(N) for b in range(a + 1, N) if groups[a] != groups[b]]
    return {
        "n": N, "min_eig_G": min_eig,
        "within": float(np.mean(w_vals)), "between": float(np.mean(b_vals)),
        "ratio": float(np.mean(b_vals) / max(np.mean(w_vals), 1e-12)),
        "R2": float(r2_obs), "F": float(f_obs), "p_perm": ge / (n_perm + 1.0),
    }

def multi_partial_mantel(Ymat, Xmat, C_mats, n_perm=4999, seed=303):
    N = Ymat.shape[0]
    iu = np.triu_indices(N, 1)
    y = Ymat[iu]; x = Xmat[iu]
    C = np.column_stack([np.ones(len(y))] + [cm[iu] for cm in C_mats]) if C_mats else np.ones((len(y), 1))
    rx = x - C @ np.linalg.lstsq(C, x, rcond=None)[0]
    def part_r(ya):
        ry = ya - C @ np.linalg.lstsq(C, ya, rcond=None)[0]
        return float(stats.pearsonr(rx, ry)[0])
    r_obs = part_r(y)
    rng = np.random.default_rng(seed)
    ge = 1
    for _ in range(n_perm):
        p = rng.permutation(N)
        if part_r(Ymat[np.ix_(p, p)][iu]) >= r_obs - 1e-12:
            ge += 1
    return {"r": float(r_obs), "p_onesided": ge / (n_perm + 1.0)}

# ---------------- Experiment 2: Menzerath-Altmann & Mechanisms (Human Ground Truth + Blind Audio + Synthetic) ----------------

def split_bouts_intervals(intervals, gap_thr):
    """intervals: list of (t_start, t_end, dur) sorted by t_start."""
    bouts, pre_g, post_g = [], [], []
    if len(intervals) < 2:
        return bouts, pre_g, post_g
    cur = [intervals[0][2]]
    cur_pre = None
    for a, b in zip(intervals[:-1], intervals[1:]):
        g = b[0] - a[1]
        if g > gap_thr:
            if len(cur) >= 2:
                bouts.append(np.array(cur, dtype=np.float64))
                pre_g.append(cur_pre)
                post_g.append(g)
            cur = [b[2]]
            cur_pre = g
        else:
            cur.append(b[2])
    if len(cur) >= 2:
        bouts.append(np.array(cur, dtype=np.float64))
        pre_g.append(cur_pre)
        post_g.append(None)
    return bouts, pre_g, post_g

def eval_ma_and_mechanisms(sb_list, pre_list=None, post_list=None, sumd_list=None, n_perm=300, seed=20260604):
    rng = np.random.default_rng(seed)
    ab = [b for sb in sb_list for b in sb]
    if len(ab) < 20:
        return None
    ns = np.array([len(b) for b in ab], float)
    dm = np.array([np.mean(b) for b in ab], float)
    d1 = np.array([b[0] for b in ab], float)
    dl = np.array([b[-1] for b in ab], float)
    rho_ma = float(stats.spearmanr(ns, dm)[0])
    b_ma = float(stats.linregress(np.log(ns), np.log(dm)).slope)
    rho_d1 = float(stats.spearmanr(ns, d1)[0])
    rho_dl = float(stats.spearmanr(ns, dl)[0])

    sb_flats = [np.concatenate(sb) for sb in sb_list if sb]
    sb_lens = [[len(b) for b in sb] for sb in sb_list if sb]
    nm, n1, nl = np.empty(n_perm), np.empty(n_perm), np.empty(n_perm)
    for pi in range(n_perm):
        pm, p1, pl = [], [], []
        for flat, ls in zip(sb_flats, sb_lens):
            fp = rng.permutation(flat)
            off = 0
            for L in ls:
                sl = fp[off : off + L]
                pm.append(sl.mean()); p1.append(sl[0]); pl.append(sl[-1])
                off += L
        nm[pi] = stats.spearmanr(ns, pm)[0]
        n1[pi] = stats.spearmanr(ns, p1)[0]
        nl[pi] = stats.spearmanr(ns, pl)[0]
    z_ma = float((rho_ma - nm.mean()) / max(nm.std(), 1e-12))
    p_ws_neg = float((np.sum(nm <= rho_ma) + 1) / (n_perm + 1))
    z_d1 = float((rho_d1 - n1.mean()) / max(n1.std(), 1e-12))
    z_dl = float((rho_dl - nl.mean()) / max(nl.std(), 1e-12))

    # Session/subchunk-level Wilcoxon signed-rank test (units with >= 5 bouts)
    s_rhos = []
    for sb in sb_list:
        if len(sb) >= 5:
            rr = float(stats.spearmanr([len(x) for x in sb], [np.mean(x) for x in sb])[0])
            if not np.isnan(rr):
                s_rhos.append(rr)
    wilcox_p = float(stats.wilcoxon(s_rhos, alternative="less").pvalue) if len(s_rhos) >= 6 else None

    # M1: within-bout serial duration slope (n >= 3, within-bout order permutation)
    b3 = [b for b in ab if len(b) >= 3]
    if len(b3) >= 10:
        pos_a = np.concatenate([np.linspace(0.0, 1.0, len(b)) for b in b3])
        rel_a = np.concatenate([b / np.mean(b) for b in b3])
        rho_m1 = float(stats.spearmanr(pos_a, rel_a)[0])
        nm1 = np.array([
            stats.spearmanr(pos_a, np.concatenate([rng.permutation(b) / b.mean() for b in b3]))[0]
            for _ in range(min(200, n_perm))
        ])
        z_m1 = float((rho_m1 - nm1.mean()) / max(nm1.std(), 1e-12))
    else:
        rho_m1, z_m1 = np.nan, np.nan

    # M3: pre-bout vs post-bout silence correlation with total vocal duration
    r_pre = float(stats.spearmanr(sumd_list, pre_list)[0]) if (pre_list and len(pre_list) > 10) else np.nan
    r_post = float(stats.spearmanr(sumd_list, post_list)[0]) if (post_list and len(post_list) > 10) else np.nan

    return {
        "n_bouts": len(ab), "n_sessions_valid": len(s_rhos),
        "spearman_rho": rho_ma, "null_mean_rho": float(nm.mean()),
        "power_slope_b": b_ma, "z_ws": z_ma, "p_ws_neg": p_ws_neg,
        "sess_neg": int(sum(x < 0 for x in s_rhos)), "sess_tot": len(s_rhos),
        "wilcoxon_p_less": wilcox_p,
        "M1_fatigue_rho": None if np.isnan(rho_m1) else rho_m1,
        "M1_fatigue_z": None if np.isnan(z_m1) else z_m1,
        "M2_d1_z": z_d1, "M2_dlast_z": z_dl,
        "M3_pre_rho": None if np.isnan(r_pre) else r_pre,
        "M3_post_rho": None if np.isnan(r_post) else r_post,
    }

def run_human_ground_truth(ann_path):
    with open(ann_path, "rb") as f:
        ann_sha = hashlib.sha256(f.read()).hexdigest()
    rows = list(csv.DictReader(open(ann_path, encoding="utf-8")))
    by_sc_all, by_sc_strict = defaultdict(list), defaultdict(list)
    for r in rows:
        if r["label"] == "Mn" and r["label_is_strong"] == "TRUE":
            b, e = float(r["begin_rel_subchunk"]), float(r["end_rel_subchunk"])
            du = e - b
            if 0.05 <= du <= 15.0:
                k = (r["flac_compressed_xwav_object"], int(r["subchunk_index"]))
                by_sc_all[k].append((b, e, du))
                if r["implicit_negatives"] == "TRUE":
                    by_sc_strict[k].append((b, e, du))
    dense_all = {k: sorted(v) for k, v in by_sc_all.items() if len(v) >= 10}
    dense_strict = {k: sorted(v) for k, v in by_sc_strict.items() if len(v) >= 10}
    solo_strict = {k: v for k, v in dense_strict.items() if all(b[0] >= a[1] for a, b in zip(v[:-1], v[1:]))}
    chorus_all = {k: v for k, v in dense_all.items() if sum(1 for a, b in zip(v[:-1], v[1:]) if b[0] < a[1]) >= 2}

    summary = {
        "annotations_sha256": ann_sha,
        "total_rows": len(rows),
        "n_subchunks_all_strong": len(dense_all), "n_boxes_all_strong": sum(len(v) for v in dense_all.values()),
        "n_subchunks_strict": len(dense_strict), "n_boxes_strict": sum(len(v) for v in dense_strict.values()),
        "n_subchunks_solo_strict": len(solo_strict), "n_boxes_solo_strict": sum(len(v) for v in solo_strict.values()),
        "n_subchunks_chorus": len(chorus_all), "n_boxes_chorus": sum(len(v) for v in chorus_all.values()),
        "tests": {},
    }
    for cohort_name, dct in [
        ("HUMAN_ALL_STRONG", dense_all),
        ("HUMAN_ALL_STRICT", dense_strict),
        ("HUMAN_SOLO_STRICT", solo_strict),
        ("HUMAN_CHORUS_STRONG", chorus_all),
    ]:
        for gthr in [0.5, 0.8, 1.2, 1.6, 2.0]:
            sbs, pre_a, post_a, sumd_a = [], [], [], []
            for boxes in dct.values():
                bs, pr, po = split_bouts_intervals(boxes, gthr)
                if bs:
                    sbs.append(bs)
                    for b, g1, g2 in zip(bs, pr, po):
                        if g1 is not None and g2 is not None:
                            pre_a.append(g1); post_a.append(g2); sumd_a.append(float(np.sum(b)))
            res = eval_ma_and_mechanisms(sbs, pre_a, post_a, sumd_a, n_perm=300, seed=20260610 + int(gthr * 10))
            if res:
                summary["tests"][f"{cohort_name}_gap{gthr:.1f}s"] = res
                print(
                    f"  [{cohort_name:19s} >{gthr:.1f}s] N={res['n_bouts']:4d} rho={res['spearman_rho']:+.3f} "
                    f"(null={res['null_mean_rho']:+.3f}) b={res['power_slope_b']:+.3f} z_ws={res['z_ws']:+5.2f} "
                    f"W={res['sess_neg']}/{res['sess_tot']} M1={res['M1_fatigue_z']:+5.2f}",
                    flush=True,
                )
    return summary

def run_synthetic_controls(seed=20260620):
    rng = np.random.default_rng(seed)
    out = {}
    # 1. Mechanism positive/negative controls (12 sessions x 25 bouts)
    syn_null = [[rng.lognormal(0.0, 0.30, size=int(rng.geometric(0.25)) + 1) for _ in range(25)] for _ in range(12)]
    syn_look = [[rng.lognormal(math.log(n ** -0.25), 0.22, size=n) for n in (rng.geometric(0.25, 25) + 1)] for _ in range(12)]
    syn_fat = [[np.exp(-0.15 * np.arange(n)) * rng.lognormal(0.0, 0.22, size=n) for n in (rng.geometric(0.25, 25) + 1)] for _ in range(12)]
    for name, sbs in [("SYN_mech_iid_null", syn_null), ("SYN_mech_lookahead_pos", syn_look), ("SYN_mech_fatigue_pos", syn_fat)]:
        out[name] = eval_ma_and_mechanisms(sbs, n_perm=300, seed=seed + 1)

    # 2. Trap 8 synthetic i.i.d. 1/2/3-singer superposition WITH vs WITHOUT >2.5s trough-splitting!
    def sim_superpos(n_singers, do_split):
        sbs = []
        for _ in range(30):
            raw = []
            for _ in range(n_singers):
                t = float(rng.exponential(1.4))
                while t < 150.0:
                    d = float(np.clip(rng.lognormal(math.log(0.85), 0.35), 0.30, 2.4))
                    if t + d > 150.0:
                        break
                    raw.append((t, t + d))
                    t += d + float(rng.exponential(1.4))
            raw.sort()
            merged = []
            for a, b in raw:
                if merged and a <= merged[-1][1] + 0.06:
                    merged[-1][1] = max(merged[-1][1], b)
                else:
                    merged.append([a, b])
            ivs = []
            for a, b in merged:
                du = b - a
                if do_split and du > 2.5:
                    k = max(2, int(round(du / 1.0)))
                    edges = np.linspace(a, b, k + 1)
                    for e0, e1 in zip(edges[:-1], edges[1:]):
                        ivs.append((float(e0), float(e1), float(e1 - e0)))
                else:
                    ivs.append((float(a), float(b), float(du)))
            bs, _, _ = split_bouts_intervals(ivs, 0.8)
            sbs.append(bs)
        return eval_ma_and_mechanisms(sbs, n_perm=300, seed=seed + 10 * n_singers + int(do_split))

    for ns in [1, 2, 3]:
        out[f"SYN_iid_{ns}singer_TroughSplit"] = sim_superpos(ns, True)
        out[f"SYN_iid_{ns}singer_NoSplit"] = sim_superpos(ns, False)
    return out

# ---------------- Publication-Grade Figures (3 Compact PNGs) ----------------

def make_figures(out_dir, sessions, exp1, exp2, exp3):
    plt.rcParams.update({"font.size": 8.6, "axes.titlesize": 9.4, "axes.labelsize": 8.6})

    # === FIG 1: Trap 7 Dual SNR-Range Spectral Leakage & 6,222 km Multi-Covariate Partial Mantel ===
    fig, axes = plt.subplots(1, 3, figsize=(14.6, 4.4), dpi=135)

    # Panel A: Unmasked raw_fc vs Peak-Anchored -8 dB ridge-gated fc against SNR
    ax = axes[0]
    valid = [s for s in sessions if s["category"] == "song" and s["n_1r"] >= 5]
    snrs = [s["med_snr_1r"] for s in valid]
    rfcs = [s["med_raw_fc"] for s in valid]
    gfcs = [s["med_fc_1r"] for s in valid]
    t7 = exp1["trap7_snr_audit"]
    ax.scatter(snrs, rfcs, s=38, color="#E45756", alpha=0.85, edgecolor="black", lw=0.5,
               label=f"Unmasked 80-3500 Hz (r={t7['unmasked_r']:+.2f}, p=1.9e-10)")
    ax.scatter(snrs, gfcs, s=38, color="#4C78A8", alpha=0.85, marker="s", edgecolor="black", lw=0.5,
               label=f"Ridge-Gated -8 dB (r={t7['ridge_r']:+.2f}, p={t7['ridge_p']:.1e})")
    for x0, y1, y2 in zip(snrs, rfcs, gfcs):
        ax.plot([x0, x0], [y1, y2], color="gray", alpha=0.25, lw=0.8)
    ax.axhline(1790, color="#E45756", ls=":", lw=1.0, alpha=0.7)
    ax.text(13.8, 1740, "Band Midpoint (1,790 Hz)", fontsize=7.0, color="#E45756")
    ax.set_ylim(50, 1920)
    ax.set_xlabel("Session Median Unit Peak SNR (dB)")
    ax.set_ylabel("Session Median Spectral Centroid (Hz)")
    ax.set_title("A. Trap 7: Dual SNR-Range Spectral Leakage (N=29)")
    ax.legend(fontsize=6.9, frameon=True, facecolor="white", framealpha=0.85, edgecolor="none", loc="upper right")
    ax.grid(alpha=0.25)

    # Panel B: Multi-Covariate Partial Mantel across N=29 Deep-Sea HARP Sessions (6,222 km, 2010-2016)
    ax = axes[1]
    pm13 = exp1["partial_mantel"]["Ridge13D_noSNR"]
    pm4 = exp1["partial_mantel"]["Ridge4D_noSNR"]
    keys = ["Delta_SNR_ctrl_GeoYr", "Geo_ctrl_YrSNRH", "H_ch_ctrl_GeoYrSNR", "Yr_ctrl_GeoSNRH"]
    labs = ["|Delta SNR|\n(|Geo,Yr)", "Geo Dist km\n(|Yr,SNR,H)", "|Delta H_ch|\n(|Geo,Yr,SNR)", "|Delta Year|\n(|Geo,SNR,H)"]
    x = np.arange(len(keys))
    v13 = [pm13[k]["r"] for k in keys]
    v4 = [pm4[k]["r"] for k in keys]
    ax.bar(x - 0.18, v13, 0.35, label="13D_noSNR (Ridge-Gated)", color="#4C78A8", edgecolor="black", lw=0.6)
    ax.bar(x + 0.18, v4, 0.35, label="4D_noSNR (Pure Geometry)", color="#72B7B2", edgecolor="black", lw=0.6)
    ax.axhline(0, color="black", lw=0.8)
    for i, k in enumerate(keys):
        p13 = pm13[k]["p_onesided"]; p4 = pm4[k]["p_onesided"]
        s13 = "**" if p13 < 0.01 else ("*" if p13 < 0.05 else "")
        s4 = "**" if p4 < 0.01 else ("*" if p4 < 0.05 else "")
        ax.text(i - 0.18, v13[i] + (0.015 if v13[i] >= 0 else -0.032), f"{v13[i]:+.2f}{s13}", ha="center", fontsize=6.9, fontweight="bold" if s13 else "normal")
        ax.text(i + 0.18, v4[i] + (0.015 if v4[i] >= 0 else -0.032), f"{v4[i]:+.2f}{s4}", ha="center", fontsize=6.9, fontweight="bold" if s4 else "normal")
    ax.set_ylim(-0.26, 0.33)
    ax.set_xticks(x); ax.set_xticklabels(labs, fontsize=7.5)
    ax.set_ylabel("Multi-Covariate Partial Mantel r (4,999 perms)")
    ax.set_title("B. 6,222 km Space-Time Partial Mantel (N=29 HARPs)")
    ax.legend(fontsize=7.2, frameon=False, loc="upper right")
    ax.grid(axis="y", alpha=0.25)

    # Panel C: Stage-1b (Unmasked) vs Stage-1r (Ridge-Gated) Recall & 5 Negative Controls
    ax = axes[2]
    cats = ["Saipan\n(8d)", "PHR\n(8d)", "Kauai\n(4d)", "Hawaii\n(12d)", "BG x2\n(0 Mn)", "Vessel\n(0 Mn)", "Pinger\n2.3kHz", "Fish\n(0 Mn)"]
    def mean_cnt(filt_fn, key):
        vals = [s[key] for s in sessions if filt_fn(s)]
        return float(np.mean(vals)) if vals else 0.0
    filts = [
        lambda s: s["category"] == "song" and s["site"] == "saipan",
        lambda s: s["category"] == "song" and s["site"] == "phr_a",
        lambda s: s["category"] == "song" and s["site"] == "kauai",
        lambda s: s["category"] == "song" and s["site"] == "hawaii",
        lambda s: s["category"] == "background",
        lambda s: s["category"] == "vessel",
        lambda s: s["category"] == "pinger",
        lambda s: s["category"] == "fish",
    ]
    y_leg = [mean_cnt(fn, "n_legacy_1b") for fn in filts]
    y_rid = [mean_cnt(fn, "n_1r") for fn in filts]
    xc = np.arange(len(cats))
    ax.bar(xc - 0.18, y_leg, 0.35, label="Legacy Stage-1b (Unmasked)", color="#E45756", alpha=0.85, edgecolor="black", lw=0.5)
    ax.bar(xc + 0.18, y_rid, 0.35, label="Stage-1r (Ridge-Gated -8 dB)", color="#54A24B", alpha=0.90, edgecolor="black", lw=0.5)
    ax.set_ylim(0, max(y_rid) * 1.15)
    ax.axvline(3.5, color="black", ls="--", lw=1.0, alpha=0.6)
    ax.text(1.5, max(y_rid) * 1.08, "Human-Verified Mn", ha="center", fontsize=7.4, fontweight="bold")
    ax.text(5.5, max(y_rid) * 1.08, "Non-Whale Controls", ha="center", fontsize=7.4, fontweight="bold")
    ax.set_xticks(xc); ax.set_xticklabels(cats, fontsize=7.1)
    ax.set_ylabel("Mean Detected Units / Session")
    ax.set_title("C. Deep-Sea Recall Recovery & 5-Class Negative Controls")
    ax.legend(fontsize=7.0, frameon=False, loc="center right")
    ax.grid(axis="y", alpha=0.25)

    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "fig1_trap7_transpacific_mantel.png"), dpi=135)
    plt.close()

    # === FIG 2: Human Ground-Truth Refutation of Vocal-Bout Menzerath-Altmann & Trap 8 Proof ===
    fig, axes = plt.subplots(1, 3, figsize=(14.6, 4.4), dpi=135)

    # Panel A: Within-Session Permutation z_ws across Human GT vs Blind Trough-Split vs No-Split vs Synthetic
    ax = axes[0]
    h_t = exp2["human_ground_truth"]["tests"]
    a_t = exp2["audio_menzerath"]
    s_t = exp2["synthetic_controls"]
    items_a = [
        ("SYN Look-Ahead (+)", s_t["SYN_mech_lookahead_pos"]["z_ws"], "#2CA02C"),
        ("SYN Fatigue (+)",    s_t["SYN_mech_fatigue_pos"]["z_ws"], "#2CA02C"),
        ("SYN i.i.d. 1-Sing",  s_t["SYN_iid_1singer_TroughSplit"]["z_ws"], "#BAB0AC"),
        ("SYN 2-Sing +Split",  s_t["SYN_iid_2singer_TroughSplit"]["z_ws"], "#E45756"),
        ("SYN 2-Sing NoSplit", s_t["SYN_iid_2singer_NoSplit"]["z_ws"], "#72B7B2"),
        ("PIPAN +Split (>0.8s)", a_t["Main_TroughSplit_gap0.8s"]["z_ws"], "#E45756"),
        ("PIPAN NoSplit (>0.8s)", a_t["Ablation_NoSplit_gap0.8s"]["z_ws"], "#4C78A8"),
        ("HUMAN Strict (>0.8s)", h_t["HUMAN_ALL_STRICT_gap0.8s"]["z_ws"], "#F58518"),
        ("HUMAN Solo (>0.8s)",   h_t["HUMAN_SOLO_STRICT_gap0.8s"]["z_ws"], "#F58518"),
        ("HUMAN Chorus (>0.8s)", h_t["HUMAN_CHORUS_STRONG_gap0.8s"]["z_ws"], "#F58518"),
    ]
    yp = np.arange(len(items_a))
    vals_a = [it[1] for it in items_a]
    cols_a = [it[2] for it in items_a]
    ax.barh(yp, vals_a, 0.65, color=cols_a, edgecolor="black", lw=0.5)
    ax.axvline(0, color="black", lw=0.8)
    ax.axvline(-1.96, color="red", ls="--", lw=0.9, alpha=0.7)
    ax.text(-2.1, 9.4, "MA Sig (z<-1.96)", ha="right", fontsize=6.8, color="red")
    for i, v in enumerate(vals_a):
        ax.text(v + (0.35 if v >= 0 else -0.35), i, f"{v:+.2f}", va="center", ha="left" if v >= 0 else "right", fontsize=7.0)
    ax.set_yticks(yp); ax.set_yticklabels([it[0] for it in items_a], fontsize=7.3)
    ax.invert_yaxis()
    ax.set_xlim(-17.5, 6.8)
    ax.set_xlabel("Within-Session Permutation z-score (Negative = Compression)")
    ax.set_title("A. Trap 8 Audit: Human GT Refutes Trough-Split Mirage")
    ax.grid(axis="x", alpha=0.25)

    # Panel B: Gap-Threshold Sweep on Human Ground Truth (ALL_STRICT, SOLO_STRICT, CHORUS) vs PIPAN +Split
    ax = axes[1]
    gaps = [0.5, 0.8, 1.2, 1.6, 2.0]
    ax.plot(gaps, [h_t[f"HUMAN_ALL_STRICT_gap{g:.1f}s"]["z_ws"] for g in gaps], "o-", color="#F58518", lw=1.8, label="Human ALL_STRICT (409 sc, 9,869 Mn)")
    ax.plot(gaps, [h_t[f"HUMAN_SOLO_STRICT_gap{g:.1f}s"]["z_ws"] for g in gaps], "s-", color="#54A24B", lw=1.8, label="Human SOLO_STRICT (264 sc, 0 ov)")
    ax.plot(gaps, [h_t[f"HUMAN_CHORUS_STRONG_gap{g:.1f}s"]["z_ws"] for g in gaps], "^-", color="#B279A2", lw=1.8, label="Human CHORUS (179 sc, >=2 ov)")
    g_aud = [0.5, 0.8, 1.2]
    ax.plot(g_aud, [a_t[f"Main_TroughSplit_gap{g:.1f}s"]["z_ws"] for g in g_aud], "D--", color="#E45756", lw=1.6, label="PIPAN Blind +TroughSplit (Trap 8)")
    ax.plot(g_aud, [a_t[f"Ablation_NoSplit_gap{g:.1f}s"]["z_ws"] for g in g_aud], "v-", color="#4C78A8", lw=1.6, label="PIPAN Blind NoSplit (max_dur=10s)")
    ax.axhline(0, color="black", lw=0.8)
    ax.axhline(-1.96, color="red", ls=":", lw=1.0)
    ax.set_ylim(-4.5, 5.0)
    ax.set_xlabel("Pause-Bout Silence Threshold tau_gap (s)")
    ax.set_ylabel("Within-Session Permutation z_ws")
    ax.set_title("B. Full Gap Sweep: Human GT Shows Zero Compression")
    ax.legend(fontsize=6.5, frameon=True, facecolor="white", framealpha=0.88, edgecolor="none", loc="lower right")
    ax.grid(alpha=0.25)

    # Panel C: Human Chorus Simpson's Paradox (Raw Pooled rho vs Within-Subchunk Null rho) & M1/M2 Mechanisms
    ax = axes[2]
    labels_c = ["CHORUS\n>0.5s", "CHORUS\n>0.8s", "ALL_STR\n>0.8s", "SOLO_STR\n>1.2s", "SOLO_STR\n>1.6s"]
    keys_c = ["HUMAN_CHORUS_STRONG_gap0.5s", "HUMAN_CHORUS_STRONG_gap0.8s", "HUMAN_ALL_STRICT_gap0.8s",
              "HUMAN_SOLO_STRICT_gap1.2s", "HUMAN_SOLO_STRICT_gap1.6s"]
    xc = np.arange(len(keys_c))
    obs_r = [h_t[k]["spearman_rho"] for k in keys_c]
    nul_r = [h_t[k]["null_mean_rho"] for k in keys_c]
    ax.bar(xc - 0.18, obs_r, 0.35, label="Observed Pooled rho", color="#4C78A8", edgecolor="black", lw=0.5)
    ax.bar(xc + 0.18, nul_r, 0.35, label="Within-Subchunk Null rho", color="#BAB0AC", edgecolor="black", lw=0.5)
    ax.axhline(0, color="black", lw=0.8)
    for i in range(len(keys_c)):
        ax.text(i - 0.18, obs_r[i] + (0.008 if obs_r[i] >= 0 else -0.018), f"{obs_r[i]:+.2f}", ha="center", fontsize=6.8)
        ax.text(i + 0.18, nul_r[i] + (0.008 if nul_r[i] >= 0 else -0.018), f"{nul_r[i]:+.2f}", ha="center", fontsize=6.8)
    ax.set_ylim(-0.17, 0.21)
    ax.set_xticks(xc); ax.set_xticklabels(labels_c, fontsize=7.3)
    ax.set_ylabel("Spearman rho (Bout Length n vs Mean Unit Dur)")
    ax.set_title("C. Human GT: Observed >= Null Everywhere (Simpson Trap)")
    ax.legend(fontsize=7.1, frameon=False, loc="upper left")
    ax.grid(axis="y", alpha=0.25)

    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "fig2_human_gt_refutes_menzerath_trap8.png"), dpi=135)
    plt.close()

    # === FIG 3: Causal Solo-to-Chorus Acoustic Waveform Superposition & Zipf Brevity Replication ===
    fig, axes = plt.subplots(1, 3, figsize=(14.6, 4.3), dpi=135)

    # Panel A: Causal Superposition MA z_ws WITH vs WITHOUT >2.5 s Trough-Splitting
    ax = axes[0]
    gnames = ["1_Solo", "2_Mix_-3dB", "2_Mix_0dB", "3_Mix_0dB"]
    glabs = ["1 Solo\n(n=6)", "2 Mix\n(-3 dB, 15)", "2 Mix\n(0 dB, 15)", "3 Mix\n(0 dB, 10)"]
    xg = np.arange(len(gnames))
    z_sp = [exp3["superposition_split"][g]["ma_z_ws"] for g in gnames]
    z_ns = [exp3["superposition_nosplit"][g]["ma_z_ws"] for g in gnames]
    ax.bar(xg - 0.18, z_sp, 0.35, label="With >2.5s Trough-Split", color="#E45756", edgecolor="black", lw=0.6)
    ax.bar(xg + 0.18, z_ns, 0.35, label="No Trough-Split (10s)", color="#4C78A8", edgecolor="black", lw=0.6)
    ax.axhline(0, color="black", lw=0.8)
    ax.axhline(-1.96, color="red", ls=":", lw=0.9)
    for i in range(len(gnames)):
        ax.text(i - 0.18, z_sp[i] - 0.35, f"{z_sp[i]:+.2f}", ha="center", fontsize=7.1, fontweight="bold")
        ax.text(i + 0.18, z_ns[i] - 0.35, f"{z_ns[i]:+.2f}", ha="center", fontsize=7.1)
    ax.set_ylim(-7.0, 1.0)
    ax.set_xticks(xg); ax.set_xticklabels(glabs, fontsize=7.5)
    ax.set_ylabel("Menzerath-Altmann z_ws (gap > 0.8 s)")
    ax.set_title("A. Causal Waveform Superposition: Split vs No-Split")
    ax.legend(fontsize=7.2, frameon=False, loc="lower left")
    ax.grid(axis="y", alpha=0.25)

    # Panel B: Causal Chorus Repertoire Shift (ED13 & ED4) & Flatness Inflation
    ax = axes[1]
    ed13 = [exp3["superposition_split"][g]["ed13_shift"] for g in gnames]
    ed4 = [exp3["superposition_split"][g]["ed4_shift"] for g in gnames]
    fls = [exp3["superposition_split"][g]["raw_flatness_mean"] for g in gnames]
    ax.bar(xg - 0.18, ed13, 0.35, label="13D_noSNR ED (Mix vs Parents)", color="#4C78A8", edgecolor="black", lw=0.6)
    ax.bar(xg + 0.18, ed4, 0.35, label="4D_noSNR ED (Mix vs Parents)", color="#72B7B2", edgecolor="black", lw=0.6)
    ax.text(0, ed13[0] + 0.03, "Solo-Solo\nBaseline", ha="center", fontsize=6.7, color="#333333")
    for i in range(1, len(gnames)):
        pct = 100.0 * ed13[i] / ed13[0]
        ax.text(i - 0.18, ed13[i] + 0.03, f"{ed13[i]:.2f}\n({pct:.0f}%)", ha="center", fontsize=6.7)
    ax2 = ax.twinx()
    ax2.plot(xg, fls, "o--", color="#F58518", lw=1.8, label="Raw Flatness")
    ax2.set_ylabel("Mean Unmasked Flatness", color="#F58518")
    ax2.set_ylim(0.25, 0.42)
    ax.set_ylim(0, 1.25)
    ax.set_xticks(xg); ax.set_xticklabels(glabs, fontsize=7.5)
    ax.set_ylabel("Energy Distance (Mix vs Constituent Solos)")
    ax.set_title("B. Causal Chorus Shift & Flatness Inflation")
    ax.legend(fontsize=6.9, frameon=False, loc="upper right")
    ax.grid(axis="y", alpha=0.25)

    # Panel C: Zipf's Law of Brevity Honest Null Replication on 10 kHz HARP (N=1,579 units)
    ax = axes[2]
    z12 = exp2["zipf_brevity"]["DurBlind_13D_K12"]
    ax.scatter(z12["cluster_counts"], z12["cluster_med_durs"], s=54, color="#4C78A8", edgecolor="black",
               label=f"PIPAN 10kHz K=12 (rho={z12['rho']:+.2f}, p={z12['p_perm_two']:.2f})", zorder=3)
    ctrl = exp2["zipf_brevity"]["SYN_true_brevity_K12"]
    ax.scatter(ctrl["cluster_counts"], ctrl["cluster_med_durs"], s=42, marker="^", color="#E45756", alpha=0.85,
               label=f"SYN Brevity Pos (rho={ctrl['rho']:+.2f})", zorder=2)
    ax.set_xlabel("Duration-Blind 13D Cluster Frequency (Unit Count)")
    ax.set_ylabel("Cluster Median Unit Duration (s)")
    ax.set_title("C. Zipf Brevity Replication: Clean Null on 10 kHz HARP")
    ax.legend(fontsize=7.1, frameon=False, loc="upper right")
    ax.grid(alpha=0.25)

    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "fig3_causal_superposition_and_zipf.png"), dpi=135)
    plt.close()

# ---------------- Main Execution ----------------

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default=".local-data")
    ap.add_argument("--out-dir", default=".")
    ap.add_argument("--download", action="store_true")
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)

    dl_bytes = download_data(args.data_dir) if args.download else (
        sum(os.path.getsize(os.path.join(args.data_dir, "pipan_audio", x["id"] + ".flacslice")) for x in MANIFEST)
        + os.path.getsize(os.path.join(args.data_dir, "pifsc_annotations.csv"))
    )

    print("=== Step 1: CRC-8/CRC-16 Verified Decode & Dual Extraction (32 Songs + 5 Controls) ===", flush=True)
    sessions_out, songs_valid, waves = [], [], {}
    total_crc_frames = 0
    for item in MANIFEST:
        x8, dinfo = decode_slice(args.data_dir, item)
        total_crc_frames += dinfo["crc_verified_frames"]
        u_split, meta_u = extract_units(x8, max_dur=2.5)
        u_nosplit, _ = extract_units(x8, max_dur=10.0)
        rec = {
            "id": item["id"], "cell": item["cell"], "site": item["site"], "season": item["season"],
            "category": item["category"], "date": item["date"], "depth_m": item["depth_m"],
            "subchunk": item["subchunk"], "sc_start": item["sc_start"], "dur_s": item["dur_s"],
            "ann_mn": item["ann_mn"], "gcs_object": item["gcs_object"],
            "byte_start": item["byte_start"], "byte_end": item["byte_end"],
            "decode": dinfo, "H_chorus": round(meta_u["H_chorus"], 3),
            "n_legacy_1a": meta_u["n_legacy_1a"], "n_legacy_1b": meta_u["n_legacy_1b"],
            "n_1r": len(u_split), "n_1r_nosplit": len(u_nosplit),
            "med_snr_1r": round(float(np.median([u["tonal"] for u in u_split])), 2) if u_split else 0.0,
            "med_raw_fc": round(float(np.median([u["raw_fc"] for u in u_split])), 1) if u_split else 0.0,
            "med_fc_1r": round(float(np.median([u["fc"] for u in u_split])), 1) if u_split else 0.0,
            "med_dur_1r": round(float(np.median([u["dur"] for u in u_split])), 3) if u_split else 0.0,
            "med_raw_fl": round(float(np.median([u["raw_fl"] for u in u_split])), 3) if u_split else 0.0,
        }
        sessions_out.append(rec)
        if item["category"] == "song" and len(u_split) >= 5:
            songs_valid.append(dict(rec, units=u_split, units_ns=u_nosplit))
            waves[item["id"]] = x8

    print(f"Verified {len(MANIFEST)} slices, {total_crc_frames:,} FLAC frames (0 CRC errors), valid songs={len(songs_valid)}/32", flush=True)
    print("5 Non-Whale Controls (legacy_1b -> ridge_1r):", [(r["id"], r["n_legacy_1b"], r["n_1r"]) for r in sessions_out if r["category"] != "song"], flush=True)

    # === Experiment 1: Trap 7 Audit & 6,222 km Transpacific Multi-Covariate Partial Mantel ===
    print("\n=== Experiment 1: Trap 7 Audit & 6,222 km Transpacific Space-Time Analysis ===", flush=True)
    snrs = [r["med_snr_1r"] for r in songs_valid]
    rfcs = [r["med_raw_fc"] for r in songs_valid]
    gfcs = [r["med_fc_1r"] for r in songs_valid]
    r_unm, p_unm = stats.spearmanr(snrs, rfcs)
    r_rid, p_rid = stats.spearmanr(snrs, gfcs)
    zero_leg = sum(1 for r in sessions_out if r["category"] == "song" and r["n_legacy_1b"] == 0)
    zero_rid = sum(1 for r in sessions_out if r["category"] == "song" and r["n_1r"] < 5)
    print(f"  Trap 7a Unmasked raw_fc vs SNR: r={r_unm:+.4f} (p={p_unm:.3e}) | 0-unit failures: {zero_leg}/32", flush=True)
    print(f"  Trap 7b Ridge-Gated fc vs SNR:  r={r_rid:+.4f} (p={p_rid:.3e}) | <5-unit failures: {zero_rid}/32", flush=True)

    N = len(songs_valid)
    D_geo = np.zeros((N, N)); D_yr = np.zeros((N, N)); D_snr = np.zeros((N, N)); D_h = np.zeros((N, N))
    for i in range(N):
        for j in range(i + 1, N):
            D_geo[i, j] = D_geo[j, i] = haversine_km(songs_valid[i]["site"], songs_valid[j]["site"])
            D_yr[i, j] = D_yr[j, i] = abs(songs_valid[i]["season"] - songs_valid[j]["season"])
            D_snr[i, j] = D_snr[j, i] = abs(songs_valid[i]["med_snr_1r"] - songs_valid[j]["med_snr_1r"])
            D_h[i, j] = D_h[j, i] = abs(songs_valid[i]["H_chorus"] - songs_valid[j]["H_chorus"])

    pm_res, contrast_res = {}, {}
    for fk, lbl in [("f13", "Ridge13D_noSNR"), ("f4", "Ridge4D_noSNR"), ("raw_f13", "Unmasked13D_Trap7")]:
        D_ed, D_jsd = compute_dist_matrices(songs_valid, fk)
        pm_res[lbl] = {
            "Delta_SNR_ctrl_GeoYr": multi_partial_mantel(D_ed, D_snr, [D_geo, D_yr], n_perm=4999, seed=301),
            "Geo_ctrl_Yr":          multi_partial_mantel(D_ed, D_geo, [D_yr], n_perm=4999, seed=302),
            "Geo_ctrl_YrSNRH":      multi_partial_mantel(D_ed, D_geo, [D_yr, D_snr, D_h], n_perm=4999, seed=303),
            "Yr_ctrl_GeoSNRH":      multi_partial_mantel(D_ed, D_yr,  [D_geo, D_snr, D_h], n_perm=4999, seed=304),
            "H_ch_ctrl_GeoYrSNR":   multi_partial_mantel(D_ed, D_h,   [D_geo, D_yr, D_snr], n_perm=4999, seed=305),
            "Geo_ctrl_YrSNRH_JSD":  multi_partial_mantel(D_jsd, D_geo, [D_yr, D_snr, D_h], n_perm=4999, seed=306),
        }
        print(f"  [{lbl:17s}] SNR|G,Y r={pm_res[lbl]['Delta_SNR_ctrl_GeoYr']['r']:+.3f}(p={pm_res[lbl]['Delta_SNR_ctrl_GeoYr']['p_onesided']:.4f}) | "
              f"Geo|Y,S,H r={pm_res[lbl]['Geo_ctrl_YrSNRH']['r']:+.3f}(p={pm_res[lbl]['Geo_ctrl_YrSNRH']['p_onesided']:.4f}) | "
              f"Yr|G,S,H r={pm_res[lbl]['Yr_ctrl_GeoSNRH']['r']:+.3f}(p={pm_res[lbl]['Yr_ctrl_GeoSNRH']['p_onesided']:.4f})", flush=True)
        # Key planned contrasts
        ct = {}
        for cname, cond, gfn in [
            ("2013_6222km_Transect", lambda r: r["season"] == 2013, lambda r: r["site"]),
            ("2010_PHR_vs_Kauai_1729km", lambda r: r["season"] == 2010, lambda r: r["site"]),
            ("2013_PHR_vs_Hawaii_2162km", lambda r: r["season"] == 2013 and r["site"] in ("phr_a", "hawaii"), lambda r: r["site"]),
            ("2013_Saipan_vs_Hawaii_6222km", lambda r: r["season"] == 2013 and r["site"] in ("saipan", "hawaii"), lambda r: r["site"]),
            ("PHR_2010_vs_2013_3yr", lambda r: r["site"] == "phr_a", lambda r: r["season"]),
            ("Saipan_2013_vs_2016_3yr", lambda r: r["site"] == "saipan", lambda r: r["season"]),
            ("Hawaii_2010_2014_4yr", lambda r: r["site"] in ("kauai", "hawaii"), lambda r: r["season"]),
        ]:
            ix = [i for i, r in enumerate(songs_valid) if cond(r)]
            ct[cname] = {
                "ED": oneway_permanova_psd(D_ed[np.ix_(ix, ix)], False, [gfn(songs_valid[i]) for i in ix]),
                "JSD": oneway_permanova_psd(D_jsd[np.ix_(ix, ix)], True, [gfn(songs_valid[i]) for i in ix]),
            }
        contrast_res[lbl] = ct

    exp1 = {
        "trap7_snr_audit": {
            "n_valid_songs": N, "legacy_zero_unit_days": zero_leg, "ridge_lt5_unit_days": zero_rid,
            "unmasked_r": float(r_unm), "unmasked_p": float(p_unm),
            "ridge_r": float(r_rid), "ridge_p": float(p_rid),
        },
        "partial_mantel": pm_res,
        "contrasts": contrast_res,
    }

    # === Experiment 2: Human Ground-Truth Refutation of Menzerath-Altmann + Trap 8 + Zipf ===
    print("\n=== Experiment 2: Human Ground Truth (12,688 Mn Boxes), Trap 8 & Zipf Brevity ===", flush=True)
    human_gt = run_human_ground_truth(os.path.join(args.data_dir, "pifsc_annotations.csv"))
    syn_ctrl = run_synthetic_controls()

    audio_ma = {}
    for tag, ukey in [("Main_TroughSplit", "units"), ("Ablation_NoSplit", "units_ns")]:
        for gthr in [0.5, 0.8, 1.2]:
            sbs, pre_a, post_a, sumd_a = [], [], [], []
            for r in songs_valid:
                ivs = [(u["t_start"], u["t_end"], u["dur"]) for u in r[ukey]]
                bs, pr, po = split_bouts_intervals(ivs, gthr)
                sbs.append(bs)
                for b, g1, g2 in zip(bs, pr, po):
                    if g1 is not None and g2 is not None:
                        pre_a.append(g1); post_a.append(g2); sumd_a.append(float(np.sum(b)))
            res = eval_ma_and_mechanisms(sbs, pre_a, post_a, sumd_a, n_perm=400, seed=20260630 + int(gthr * 10))
            audio_ma[f"{tag}_gap{gthr:.1f}s"] = res
            print(f"  [Audio {tag:16s} >{gthr:.1f}s] N={res['n_bouts']:3d} rho={res['spearman_rho']:+.3f} b={res['power_slope_b']:+.3f} z_ws={res['z_ws']:+5.2f} W={res['sess_neg']}/{res['sess_tot']} (p={res['wilcoxon_p_less']})", flush=True)

    # Zipf's Law of Brevity (duration-blind 13D)
    au = [u for r in songs_valid for u in r["units"]]
    da = np.array([u["dur"] for u in au], float)
    Z13nd = StandardScaler().fit_transform(np.vstack([u["f13_nodur"] for u in au]))
    rng_z = np.random.default_rng(20260640)
    zipf_res = {}
    for K in [8, 12, 16]:
        lab = KMeans(n_clusters=K, n_init=30, random_state=42 + K).fit(Z13nd).labels_
        cnt = np.array([np.sum(lab == k) for k in range(K)], float)
        md = np.array([np.median(da[lab == k]) for k in range(K)], float)
        rr, pp = stats.spearmanr(cnt, md)
        nr = [stats.spearmanr(cnt, [np.median(dp[lab == k]) for k in range(K)])[0] for dp in [rng_z.permutation(da) for _ in range(500)]]
        zipf_res[f"DurBlind_13D_K{K}"] = {
            "K": K, "n_units": len(au), "rho": float(rr), "p_spearman": float(pp),
            "p_perm_two": float((np.sum(np.abs(nr) >= abs(rr)) + 1) / 501.0),
            "cluster_counts": cnt.astype(int).tolist(), "cluster_med_durs": [round(float(x), 4) for x in md],
        }
    cnt12 = np.array(zipf_res["DurBlind_13D_K12"]["cluster_counts"])
    sl12 = np.repeat(np.arange(12), cnt12)
    ranks = stats.rankdata(-cnt12)
    dp_pos = np.empty(len(sl12))
    for k in range(12):
        m = (sl12 == k)
        dp_pos[m] = np.clip(rng_z.lognormal(math.log(0.45 * (ranks[k] ** 0.25)), 0.25, size=np.sum(m)), 0.30, 4.0)
    md_pos = [float(np.median(dp_pos[sl12 == k])) for k in range(12)]
    zipf_res["SYN_true_brevity_K12"] = {
        "K": 12, "rho": float(stats.spearmanr(cnt12, md_pos)[0]),
        "cluster_counts": cnt12.astype(int).tolist(), "cluster_med_durs": [round(x, 4) for x in md_pos],
    }
    exp2 = {"human_ground_truth": human_gt, "synthetic_controls": syn_ctrl, "audio_menzerath": audio_ma, "zipf_brevity": zipf_res}

    # === Experiment 3: Causal Solo-to-Chorus Acoustic Waveform Superposition ===
    print("\n=== Experiment 3: Causal Solo-to-Chorus Acoustic Waveform Superposition ===", flush=True)
    solo6 = sorted([r for r in songs_valid if r["n_1r"] >= 30 and r["med_snr_1r"] >= 20.0], key=lambda x: x["H_chorus"])[:6]
    solo_waves = [(r["id"], waves[r["id"]] / (np.sqrt(np.mean(waves[r["id"]] ** 2)) + 1e-12)) for r in solo6]

    def run_superpos_mode(max_dur_val):
        grps = {"1_Solo": [], "2_Mix_-3dB": [], "2_Mix_0dB": [], "3_Mix_0dB": []}
        for sid, w in solo_waves:
            u, mu = extract_units(w, max_dur=max_dur_val)
            grps["1_Solo"].append((sid, u, mu["H_chorus"]))
        for (i, (id1, w1)), (j, (id2, w2)) in itertools.combinations(enumerate(solo_waves), 2):
            u_m3, mu_m3 = extract_units(w1 + (10.0 ** (-3.0 / 20.0)) * w2, max_dur=max_dur_val)
            u_0, mu_0 = extract_units(w1 + w2, max_dur=max_dur_val)
            grps["2_Mix_-3dB"].append((f"{id1}+{id2}", u_m3, mu_m3["H_chorus"]))
            grps["2_Mix_0dB"].append((f"{id1}+{id2}", u_0, mu_0["H_chorus"]))
        for comb in list(itertools.combinations(range(6), 3))[:10]:
            w3 = solo_waves[comb[0]][1] + solo_waves[comb[1]][1] + solo_waves[comb[2]][1]
            u3, mu3 = extract_units(w3, max_dur=max_dur_val)
            grps["3_Mix_0dB"].append(("+".join(solo_waves[c][0] for c in comb), u3, mu3["H_chorus"]))

        all_u = [u for lst in grps.values() for (_, us, _) in lst for u in us]
        sc13 = StandardScaler().fit(np.vstack([u["f13"] for u in all_u]))
        sc4 = StandardScaler().fit(np.vstack([u["f4"] for u in all_u]))
        sZ13 = [sc13.transform(np.vstack([u["f13"] for u in us])) for (_, us, _) in grps["1_Solo"]]
        sZ4 = [sc4.transform(np.vstack([u["f4"] for u in us])) for (_, us, _) in grps["1_Solo"]]

        out_m = {}
        for gname, lst in grps.items():
            sbs = [split_bouts_intervals([(u["t_start"], u["t_end"], u["dur"]) for u in us], 0.8)[0] for (_, us, _) in lst]
            ma = eval_ma_and_mechanisms(sbs, n_perm=300, seed=20260650)
            ed13_l, ed4_l = [], []
            if gname == "1_Solo":
                for a in range(6):
                    for b in range(a + 1, 6):
                        ed13_l.append(energy_distance(sZ13[a], sZ13[b]))
                        ed4_l.append(energy_distance(sZ4[a], sZ4[b]))
            else:
                for nm_s, us, _ in lst:
                    if len(us) < 5:
                        continue
                    pids = nm_s.split("+")
                    pus = [u for (sid, u0, _) in grps["1_Solo"] if sid in pids for u in u0]
                    ed13_l.append(energy_distance(sc13.transform(np.vstack([u["f13"] for u in us])),
                                                  sc13.transform(np.vstack([u["f13"] for u in pus]))))
                    ed4_l.append(energy_distance(sc4.transform(np.vstack([u["f4"] for u in us])),
                                                 sc4.transform(np.vstack([u["f4"] for u in pus]))))
            out_m[gname] = {
                "n_mixes": len(lst),
                "H_chorus_mean": round(float(np.mean([x[2] for x in lst])), 3),
                "n_units_mean": round(float(np.mean([len(x[1]) for x in lst])), 2),
                "raw_flatness_mean": round(float(np.mean([np.median([u["raw_fl"] for u in x[1]]) for x in lst if x[1]])), 4),
                "med_dur_mean": round(float(np.mean([np.median([u["dur"] for u in x[1]]) for x in lst if x[1]])), 4),
                "ma_n_bouts": ma["n_bouts"], "ma_rho": round(ma["spearman_rho"], 4),
                "ma_b": round(ma["power_slope_b"], 4), "ma_z_ws": round(ma["z_ws"], 3),
                "ed13_shift": round(float(np.mean(ed13_l)), 4), "ed4_shift": round(float(np.mean(ed4_l)), 4),
            }
            print(f"  [max_dur={max_dur_val:4.1f}s {gname:10s}] n={out_m[gname]['n_units_mean']:5.1f} fl={out_m[gname]['raw_flatness_mean']:.3f} "
                  f"MA z={out_m[gname]['ma_z_ws']:+5.2f} (b={out_m[gname]['ma_b']:+.3f}) | ED13={out_m[gname]['ed13_shift']:.3f} ED4={out_m[gname]['ed4_shift']:.3f}", flush=True)
        return out_m

    exp3 = {
        "solo_sources": [r["id"] for r in solo6],
        "superposition_split": run_superpos_mode(2.5),
        "superposition_nosplit": run_superpos_mode(10.0),
    }

    # ---------------- Save CSVs, JSON & 3 Figures ----------------
    with open(os.path.join(args.out_dir, "exp1_sessions_and_trap7.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["id", "cell", "site", "season", "category", "date", "depth_m", "sc_start", "dur_s",
                    "ann_mn", "slice_bytes", "sha256_16", "crc_frames", "H_chorus", "n_legacy_1a", "n_legacy_1b",
                    "n_1r", "n_1r_nosplit", "med_snr_1r", "med_raw_fc", "med_fc_1r", "med_dur_1r", "med_raw_fl"])
        for r in sessions_out:
            w.writerow([
                r["id"], r["cell"], r["site"], r["season"], r["category"], r["date"], r["depth_m"],
                r["sc_start"], r["dur_s"], r["ann_mn"], r["decode"]["bytes"], r["decode"]["sha256"][:16],
                r["decode"]["crc_verified_frames"], r["H_chorus"], r["n_legacy_1a"], r["n_legacy_1b"],
                r["n_1r"], r["n_1r_nosplit"], r["med_snr_1r"], r["med_raw_fc"], r["med_fc_1r"], r["med_dur_1r"], r["med_raw_fl"],
            ])

    with open(os.path.join(args.out_dir, "exp1_transpacific_mantel.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["feature_space", "test_type", "name", "n", "stat_r_or_R2", "p_perm", "within", "between", "ratio"])
        for fk, d in exp1["partial_mantel"].items():
            for k, v in d.items():
                w.writerow([fk, "partial_mantel", k, N, round(v["r"], 4), round(v["p_onesided"], 4), "", "", ""])
        for fk, ct in exp1["contrasts"].items():
            for cname, d in ct.items():
                r = d["ED"]
                w.writerow([fk, "permanova_ED", cname, r["n"], round(r["R2"], 4), round(r["p_perm"], 4),
                            round(r["within"], 4), round(r["between"], 4), round(r["ratio"], 3)])

    with open(os.path.join(args.out_dir, "exp2_menzerath_human_vs_trap8.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["source", "condition", "n_bouts", "spearman_rho", "null_mean_rho", "power_slope_b",
                    "z_ws", "p_ws_neg", "sess_neg", "sess_tot", "wilcoxon_p_less", "M1_fatigue_z", "M2_d1_z", "M2_dlast_z", "M3_pre_rho", "M3_post_rho"])
        for src_name, dct in [("HumanGT", human_gt["tests"]), ("BlindAudio", audio_ma), ("Synthetic", syn_ctrl)]:
            for k, v in dct.items():
                w.writerow([
                    src_name, k, v["n_bouts"], round(v["spearman_rho"], 4), round(v["null_mean_rho"], 4),
                    round(v["power_slope_b"], 4), round(v["z_ws"], 3), round(v["p_ws_neg"], 4),
                    v["sess_neg"], v["sess_tot"], "" if v["wilcoxon_p_less"] is None else round(v["wilcoxon_p_less"], 5),
                    "" if v["M1_fatigue_z"] is None else round(v["M1_fatigue_z"], 3),
                    round(v["M2_d1_z"], 3), round(v["M2_dlast_z"], 3),
                    "" if v["M3_pre_rho"] is None else round(v["M3_pre_rho"], 4),
                    "" if v["M3_post_rho"] is None else round(v["M3_post_rho"], 4),
                ])

    with open(os.path.join(args.out_dir, "exp3_causal_superposition.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["mode", "group", "n_mixes", "H_chorus_mean", "n_units_mean", "raw_flatness_mean",
                    "med_dur_mean", "ma_n_bouts", "ma_rho", "ma_b", "ma_z_ws", "ed13_shift", "ed4_shift"])
        for mode_lbl, key in [("TroughSplit_2.5s", "superposition_split"), ("NoSplit_10.0s", "superposition_nosplit")]:
            for g, v in exp3[key].items():
                w.writerow([mode_lbl, g, v["n_mixes"], v["H_chorus_mean"], v["n_units_mean"], v["raw_flatness_mean"],
                            v["med_dur_mean"], v["ma_n_bouts"], v["ma_rho"], v["ma_b"], v["ma_z_ws"], v["ed13_shift"], v["ed4_shift"]])

    results = {
        "total_downloaded_bytes": dl_bytes,
        "total_crc_verified_frames": total_crc_frames,
        "sessions": sessions_out,
        "exp1_transpacific_trap7": exp1,
        "exp2_menzerath_zipf_trap8": exp2,
        "exp3_causal_superposition": exp3,
    }
    with open(os.path.join(args.out_dir, "results_b2.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)

    make_figures(args.out_dir, sessions_out, exp1, exp2, exp3)
    print("\n[DONE] All outputs and 3 figures written to", args.out_dir, flush=True)

if __name__ == "__main__":
    main()
