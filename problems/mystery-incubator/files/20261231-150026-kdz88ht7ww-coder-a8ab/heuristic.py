"""Proto-Elamite arithmetic reconciliation heuristic (v13, Round 23).

Builds on Round 17 with:
- Pipe-safe parsing & metrological fixes (`@g` preservation for N51G/N54G, rare
  CDLI numeral variants, pipe-safe `after_comma` and `@b`-channel filtering,
  broken line-1 header tolerance, all-candidate `1.` reverse resets).
- Canonical prefix/suffix verification (`8c`, `7c-part`) for completely intact
  obverses matching edge-broken reverses (left-broken or right-broken with >=2
  canonical denominations and carry) in both straight systems and D->C rations.
- Generalized commodity & structural reconciliation: non-generic reverse key
  fallback and any-token commodity matching (`4`), grain-tagged C-exclusion in
  `7a-D`, verified contiguous obverse section-subtotal deduplication (`1e`),
  CDLI invalid adjacent repeated-sign normalization (`1a-dup`), reverse-opening
  deficit check (`1c-rev`), and E->C field-area to seed-grain conversion (`7e`).
- Expanded D->C ration reconciliation: `@b`-to-plain grain channel (`7c`),
  monthly/multi-day `d_raw == rv_c` cross-radix fix (`N14` 10-vs-6), equid
  1/2 and 3/10 rates, and strict FP guards.
"""
from collections import Counter
from fractions import Fraction
from pathlib import Path
import re
import sys
from types import SimpleNamespace

_SYS_DIR = str(Path(__file__).resolve().parent)
if _SYS_DIR not in sys.path:
    sys.path.insert(0, _SYS_DIR)

import ledger_rules
import m243_rations

NUM_RE = re.compile(r"(\d+)\((N\d+[A-Za-z0-9~@]*)\)")
FIRST_NUM_RE = re.compile(r"(?:\d+\((?:N\d+|n\))|\bn\()")
PIPE_RE = re.compile(r"\|[^|]*\|")
EMB_RATE_RE = re.compile(r"\|[^|]*\+(\d+)\((N\d+[A-Za-z0-9~@]*)\)[^|]*\|")
TILDE_RE = re.compile(r"~[A-Za-z0-9]+")
SINGLE_DIGIT_N_RE = re.compile(r"^N([1-9])([A-Za-z]*)$")
LINE_PREFIX_RE = re.compile(r"^\s*\d+[A-Za-z']*(?:\.[A-Za-z0-9']+)*\.\s*")
LINE_NUM_RE = re.compile(r"^\s*(\d+)[.']")
SUBLABEL_RE = re.compile(r"^\s*\d+'?\.([A-Za-z]+)\d*'?\.")
PRIME_LINE_RE = re.compile(r"^\s*\d+'")
UNKNOWN_N_RE = re.compile(r"(?:\bn\(|\[n\]|\d+\(n\)|(?:^|\s)n(?:\s|$)|(?:^|\s)x(?:\s|$))")

SYSTEMS = {
    "D": {
        "N07": Fraction(1, 2),
        "N08": Fraction(1, 2),
        "N08A": Fraction(1, 2),
        "N08B": Fraction(1, 2),
        "N01": Fraction(1),
        "N02": Fraction(1),
        "N04": Fraction(1),
        "N57": Fraction(1),
        "N14": Fraction(10),
        "N18": Fraction(10),
        "N22": Fraction(100),
        "N23": Fraction(100),
        "N48": Fraction(100),
        "N51": Fraction(1000),
        "N51G": Fraction(1000),
        "N52": Fraction(1000),
        "N54": Fraction(10000),
        "N54G": Fraction(5000),
    },
    "C": {
        "N39C": Fraction(1, 120),
        "N30D": Fraction(1, 60),
        "N30": Fraction(1, 30),
        "N30C": Fraction(1, 30),
        "N30B": Fraction(1, 30),
        "N30A": Fraction(1, 30),
        "N30E": Fraction(1, 30),
        "N29": Fraction(1, 20),
        "N29B": Fraction(1, 20),
        "N29A": Fraction(1, 20),
        "N24": Fraction(1, 10),
        "N24A": Fraction(1, 10),
        "N28": Fraction(1, 10),
        "N39": Fraction(1, 5),
        "N39B": Fraction(1, 5),
        "N39A": Fraction(1, 5),
        "N39E": Fraction(1, 5),
        "N41": Fraction(1, 5),
        "N42": Fraction(1, 5),
        "N01": Fraction(1),
        "N02": Fraction(1),
        "N04": Fraction(1),
        "N57": Fraction(1),
        "N14": Fraction(6),
        "N45": Fraction(60),
        "N45A": Fraction(60),
        "N34": Fraction(180),
        "N48": Fraction(1800),
        "N49": Fraction(1800),
        "N50": Fraction(1800),
        "N46": Fraction(18000),
        "N47": Fraction(18000),
    },
    "S": {
        "N07": Fraction(1, 2),
        "N08": Fraction(1, 2),
        "N08A": Fraction(1, 2),
        "N08B": Fraction(1, 2),
        "N01": Fraction(1),
        "N02": Fraction(1),
        "N04": Fraction(1),
        "N57": Fraction(1),
        "N14": Fraction(10),
        "N18": Fraction(10),
        "N34": Fraction(60),
        "N48": Fraction(600),
        "N45": Fraction(3600),
        "N45A": Fraction(3600),
        "N54": Fraction(36000),
    },
    "B": {
        "N07": Fraction(1, 2),
        "N08": Fraction(1, 2),
        "N08A": Fraction(1, 2),
        "N08B": Fraction(1, 2),
        "N01": Fraction(1),
        "N02": Fraction(1),
        "N04": Fraction(1),
        "N57": Fraction(1),
        "N14": Fraction(10),
        "N18": Fraction(10),
        "N34": Fraction(60),
        "N51": Fraction(120),
        "N52": Fraction(120),
        "N54": Fraction(1200),
        "N56": Fraction(7200),
    },
    "E": {
        "N07": Fraction(1, 2),
        "N08": Fraction(1, 2),
        "N08A": Fraction(1, 2),
        "N08B": Fraction(1, 2),
        "N01": Fraction(1),
        "N02": Fraction(1),
        "N04": Fraction(1),
        "N14": Fraction(6),
        "N34": Fraction(18),
        "N48": Fraction(180),
        "N45": Fraction(1080),
        "N46": Fraction(10800),
    },
}

CANON_UNITS = {
    "D": (
        ("N54", Fraction(10000)),
        ("N51", Fraction(1000)),
        ("N23", Fraction(100)),
        ("N14", Fraction(10)),
        ("N01", Fraction(1)),
        ("N08", Fraction(1, 2)),
    ),
    "C": (
        ("N46", Fraction(18000)),
        ("N48", Fraction(1800)),
        ("N34", Fraction(180)),
        ("N45", Fraction(60)),
        ("N14", Fraction(6)),
        ("N01", Fraction(1)),
        ("N39B", Fraction(1, 5)),
        ("N24", Fraction(1, 10)),
        ("N30C", Fraction(1, 30)),
        ("N30D", Fraction(1, 60)),
        ("N39C", Fraction(1, 120)),
    ),
    "S": (
        ("N54", Fraction(36000)),
        ("N45", Fraction(3600)),
        ("N48", Fraction(600)),
        ("N34", Fraction(60)),
        ("N14", Fraction(10)),
        ("N01", Fraction(1)),
        ("N08", Fraction(1, 2)),
    ),
    "B": (
        ("N56", Fraction(7200)),
        ("N54", Fraction(1200)),
        ("N51", Fraction(120)),
        ("N34", Fraction(60)),
        ("N14", Fraction(10)),
        ("N01", Fraction(1)),
        ("N08", Fraction(1, 2)),
    ),
    "E": (
        ("N46", Fraction(10800)),
        ("N45", Fraction(1080)),
        ("N48", Fraction(180)),
        ("N34", Fraction(18)),
        ("N14", Fraction(6)),
        ("N01", Fraction(1)),
        ("N08", Fraction(1, 2)),
    ),
}

C_FRAC_SIGNS = {
    "N39C", "N30D", "N30", "N30C", "N30B", "N30A", "N30E",
    "N29", "N29B", "N29A", "N24", "N24A", "N28",
    "N39", "N39B", "N39A", "N39E", "N41", "N42",
}
GRAIN_SIGNS = {"M288", "M297"}
REV_GRAIN_SIGNS = {"M288", "M297", "M289", "M290", "M298", "M243"}
GENERIC_ANCHORS = {"M157", "M388", "M218", "M387"}
WORKER_SIGNS = {
    "M036", "M035", "M354", "M263", "M264", "M260",
    "M265", "M266", "M262", "M261", "M388", "M351", "M054",
}

UNIT_RATIONS = (
    Fraction(1, 120),  # 1(N39C)
    Fraction(1, 60),   # 1(N30D)
    Fraction(1, 30),   # 1(N30C)
    Fraction(1, 20),   # 1(N29B)
    Fraction(1, 15),   # 2(N30C)
    Fraction(1, 10),   # 1(N24)
    Fraction(1, 5),    # 1(N39B)
)

# Standard Proto-Elamite daily ration schedules (Englund 2004; Dahl 2005/2019; Damerow & Englund 1989)
RATION_SCHEDULES = (
    (
        "std_daily",
        {
            "M264": Fraction(1, 10),
            "M263": Fraction(1, 10),
            "M260": Fraction(1, 10),
            "|M260+1(N24)|": Fraction(1, 10),
            "|M260+1(N14)|": Fraction(1, 10),
            "M262": Fraction(1, 10),
            "M261": Fraction(1, 10),
            "|M036+1(N24)|": Fraction(1, 10),
            "M036": Fraction(1, 30),
            "|M036+1(N14)|": Fraction(1, 30),
            "|M351+1(N14)|": Fraction(1, 30),
            "M351": Fraction(1, 30),
            "|M036+1(N39B)|": Fraction(1, 5),
            "|M036+1(N30C)|": Fraction(1, 30),
            "|M036+M035|": Fraction(1, 30),
            "M388": Fraction(1, 30),
            "M054": Fraction(1, 30),
            "M265": Fraction(1, 30),
            "M266": Fraction(1, 30),
            "M354": Fraction(1, 60),
            "|M036+1(N30D)|": Fraction(1, 60),
            "|M036+1(N39C)|": Fraction(1, 120),
        },
    ),
    (
        "half_child",
        {
            "M264": Fraction(1, 10),
            "M263": Fraction(1, 10),
            "M260": Fraction(1, 10),
            "|M260+1(N24)|": Fraction(1, 10),
            "|M260+1(N14)|": Fraction(1, 10),
            "M262": Fraction(1, 10),
            "M261": Fraction(1, 10),
            "|M036+1(N24)|": Fraction(1, 10),
            "M036": Fraction(1, 30),
            "|M036+1(N14)|": Fraction(1, 30),
            "|M351+1(N14)|": Fraction(1, 30),
            "M351": Fraction(1, 30),
            "|M036+1(N39B)|": Fraction(1, 5),
            "|M036+1(N30C)|": Fraction(1, 30),
            "|M036+M035|": Fraction(1, 30),
            "M388": Fraction(1, 30),
            "M054": Fraction(1, 30),
            "M265": Fraction(1, 60),
            "M266": Fraction(1, 60),
            "M354": Fraction(1, 60),
            "|M036+1(N30D)|": Fraction(1, 120),
            "|M036+1(N39C)|": Fraction(1, 120),
        },
    ),
    (
        "super_fifth",
        {
            "M264": Fraction(1, 5),
            "M263": Fraction(1, 5),
            "M260": Fraction(1, 5),
            "M262": Fraction(1, 5),
            "M261": Fraction(1, 5),
            "|M036+1(N24)|": Fraction(1, 10),
            "M036": Fraction(1, 30),
            "|M036+1(N14)|": Fraction(1, 30),
            "|M351+1(N14)|": Fraction(1, 30),
            "M351": Fraction(1, 30),
            "|M036+1(N39B)|": Fraction(1, 5),
            "|M036+1(N30C)|": Fraction(1, 30),
            "|M036+M035|": Fraction(1, 30),
            "M388": Fraction(1, 30),
            "M054": Fraction(1, 30),
            "M265": Fraction(1, 60),
            "M266": Fraction(1, 60),
            "M354": Fraction(1, 60),
            "|M036+1(N30D)|": Fraction(1, 60),
            "|M036+1(N39C)|": Fraction(1, 120),
        },
    ),
    (
        "super_fifth_hc",
        {
            "M264": Fraction(1, 5),
            "M263": Fraction(1, 5),
            "M260": Fraction(1, 5),
            "M262": Fraction(1, 5),
            "M261": Fraction(1, 5),
            "|M036+1(N24)|": Fraction(1, 10),
            "M036": Fraction(1, 30),
            "|M036+1(N14)|": Fraction(1, 30),
            "|M351+1(N14)|": Fraction(1, 30),
            "M351": Fraction(1, 30),
            "|M036+1(N39B)|": Fraction(1, 5),
            "|M036+1(N30C)|": Fraction(1, 30),
            "|M036+M035|": Fraction(1, 30),
            "M388": Fraction(1, 30),
            "M054": Fraction(1, 30),
            "M265": Fraction(1, 60),
            "M266": Fraction(1, 60),
            "M354": Fraction(1, 60),
            "|M036+1(N30D)|": Fraction(1, 120),
            "|M036+1(N39C)|": Fraction(1, 120),
        },
    ),
    (
        "female_30",
        {
            "M264": Fraction(1, 10),
            "M263": Fraction(1, 10),
            "M260": Fraction(1, 10),
            "|M260+1(N24)|": Fraction(1, 10),
            "|M260+1(N14)|": Fraction(1, 10),
            "M262": Fraction(1, 10),
            "M261": Fraction(1, 10),
            "|M036+1(N24)|": Fraction(1, 10),
            "M036": Fraction(1, 30),
            "|M036+1(N14)|": Fraction(1, 30),
            "|M351+1(N14)|": Fraction(1, 30),
            "M351": Fraction(1, 30),
            "|M036+1(N39B)|": Fraction(1, 5),
            "|M036+1(N30C)|": Fraction(1, 30),
            "|M036+M035|": Fraction(1, 30),
            "M388": Fraction(1, 30),
            "M054": Fraction(1, 30),
            "M265": Fraction(1, 30),
            "M266": Fraction(1, 30),
            "M354": Fraction(1, 30),
            "|M036+1(N30D)|": Fraction(1, 60),
            "|M036+1(N39C)|": Fraction(1, 120),
        },
    ),
    (
        "super_fifth_m265",
        {
            "M264": Fraction(1, 5),
            "M263": Fraction(1, 5),
            "M260": Fraction(1, 5),
            "M262": Fraction(1, 5),
            "M261": Fraction(1, 5),
            "|M036+1(N24)|": Fraction(1, 10),
            "M036": Fraction(1, 30),
            "|M036+1(N14)|": Fraction(1, 30),
            "|M351+1(N14)|": Fraction(1, 30),
            "M351": Fraction(1, 30),
            "|M036+1(N39B)|": Fraction(1, 5),
            "|M036+1(N30C)|": Fraction(1, 30),
            "|M036+M035|": Fraction(1, 30),
            "M388": Fraction(1, 30),
            "M054": Fraction(1, 30),
            "M265": Fraction(1, 30),
            "M266": Fraction(1, 30),
            "M354": Fraction(1, 60),
            "|M036+1(N30D)|": Fraction(1, 60),
            "|M036+1(N39C)|": Fraction(1, 120),
        },
    ),
    (
        "equid_5_10",
        {
            "M264": Fraction(1, 5),
            "M263": Fraction(1, 10),
            "M260": Fraction(1, 10),
            "|M260+1(N24)|": Fraction(1, 10),
            "|M260+1(N14)|": Fraction(1, 10),
            "M262": Fraction(1, 10),
            "M261": Fraction(1, 10),
            "|M036+1(N24)|": Fraction(1, 10),
            "M036": Fraction(1, 30),
            "|M036+1(N14)|": Fraction(1, 30),
            "|M351+1(N14)|": Fraction(1, 30),
            "M351": Fraction(1, 30),
            "|M036+1(N39B)|": Fraction(1, 5),
            "|M036+1(N30C)|": Fraction(1, 30),
            "|M036+M035|": Fraction(1, 30),
            "M388": Fraction(1, 30),
            "M054": Fraction(1, 30),
            "M265": Fraction(1, 30),
            "M266": Fraction(1, 30),
            "M354": Fraction(1, 60),
            "|M036+1(N30D)|": Fraction(1, 60),
            "|M036+1(N39C)|": Fraction(1, 120),
        },
    ),
    (
        "equid_5_10_hc",
        {
            "M264": Fraction(1, 5),
            "M263": Fraction(1, 10),
            "M260": Fraction(1, 10),
            "|M260+1(N24)|": Fraction(1, 10),
            "|M260+1(N14)|": Fraction(1, 10),
            "M262": Fraction(1, 10),
            "M261": Fraction(1, 10),
            "|M036+1(N24)|": Fraction(1, 10),
            "M036": Fraction(1, 30),
            "|M036+1(N14)|": Fraction(1, 30),
            "|M351+1(N14)|": Fraction(1, 30),
            "M351": Fraction(1, 30),
            "|M036+1(N39B)|": Fraction(1, 5),
            "|M036+1(N30C)|": Fraction(1, 30),
            "|M036+M035|": Fraction(1, 30),
            "M388": Fraction(1, 30),
            "M054": Fraction(1, 30),
            "M265": Fraction(1, 60),
            "M266": Fraction(1, 60),
            "M354": Fraction(1, 60),
            "|M036+1(N30D)|": Fraction(1, 120),
            "|M036+1(N39C)|": Fraction(1, 120),
        },
    ),
    (
        "equid_264_263_5",
        {
            "M264": Fraction(1, 5),
            "M263": Fraction(1, 5),
            "M260": Fraction(1, 10),
            "|M260+1(N24)|": Fraction(1, 10),
            "|M260+1(N14)|": Fraction(1, 10),
            "M262": Fraction(1, 10),
            "M261": Fraction(1, 10),
            "|M036+1(N24)|": Fraction(1, 10),
            "M036": Fraction(1, 30),
            "|M036+1(N14)|": Fraction(1, 30),
            "|M351+1(N14)|": Fraction(1, 30),
            "M351": Fraction(1, 30),
            "|M036+1(N39B)|": Fraction(1, 5),
            "|M036+1(N30C)|": Fraction(1, 30),
            "|M036+M035|": Fraction(1, 30),
            "M388": Fraction(1, 30),
            "M054": Fraction(1, 30),
            "M265": Fraction(1, 30),
            "M266": Fraction(1, 30),
            "M354": Fraction(1, 60),
            "|M036+1(N30D)|": Fraction(1, 60),
            "|M036+1(N39C)|": Fraction(1, 120),
        },
    ),
    (
        "half_daily",
        {
            "M264": Fraction(1, 20),
            "M263": Fraction(1, 20),
            "M260": Fraction(1, 20),
            "M262": Fraction(1, 20),
            "M261": Fraction(1, 20),
            "M036": Fraction(1, 60),
            "|M036+1(N14)|": Fraction(1, 60),
            "|M351+1(N14)|": Fraction(1, 60),
            "M351": Fraction(1, 60),
            "|M036+1(N30C)|": Fraction(1, 60),
            "M388": Fraction(1, 60),
            "M054": Fraction(1, 60),
            "M265": Fraction(1, 60),
            "M266": Fraction(1, 60),
            "M354": Fraction(1, 120),
            "|M036+1(N30D)|": Fraction(1, 120),
            "|M036+1(N39C)|": Fraction(1, 120),
        },
    ),
    (
        "equid_3_10",
        {
            "M264": Fraction(3, 10),
            "M263": Fraction(1, 5),
            "M260": Fraction(1, 10),
            "|M260+1(N24)|": Fraction(1, 10),
            "|M260+1(N14)|": Fraction(1, 10),
            "M262": Fraction(1, 10),
            "M261": Fraction(1, 10),
            "|M036+1(N24)|": Fraction(1, 10),
            "M036": Fraction(1, 30),
            "|M036+1(N14)|": Fraction(1, 30),
            "|M351+1(N14)|": Fraction(1, 30),
            "M351": Fraction(1, 30),
            "|M036+1(N39B)|": Fraction(1, 5),
            "|M036+1(N30C)|": Fraction(1, 30),
            "|M036+M035|": Fraction(1, 30),
            "M388": Fraction(1, 30),
            "M054": Fraction(1, 30),
            "M265": Fraction(1, 30),
            "M266": Fraction(1, 30),
            "M354": Fraction(1, 60),
            "|M036+1(N30D)|": Fraction(1, 60),
            "|M036+1(N39C)|": Fraction(1, 120),
        },
    ),
    (
        "equid_2_5",
        {
            "M264": Fraction(2, 5),
            "M263": Fraction(1, 5),
            "M260": Fraction(1, 10),
            "|M260+1(N24)|": Fraction(1, 10),
            "|M260+1(N14)|": Fraction(1, 10),
            "M262": Fraction(1, 10),
            "M261": Fraction(1, 10),
            "|M036+1(N24)|": Fraction(1, 10),
            "M036": Fraction(1, 30),
            "|M036+1(N14)|": Fraction(1, 30),
            "|M351+1(N14)|": Fraction(1, 30),
            "M351": Fraction(1, 30),
            "|M036+1(N39B)|": Fraction(1, 5),
            "|M036+1(N30C)|": Fraction(1, 30),
            "|M036+M035|": Fraction(1, 30),
            "M388": Fraction(1, 30),
            "M054": Fraction(1, 30),
            "M265": Fraction(1, 30),
            "M266": Fraction(1, 30),
            "M354": Fraction(1, 60),
            "|M036+1(N30D)|": Fraction(1, 60),
            "|M036+1(N39C)|": Fraction(1, 120),
        },
    ),
    (
        "equid_half",
        {
            "M264": Fraction(1, 2),
            "M263": Fraction(1, 5),
            "M260": Fraction(1, 10),
            "|M260+1(N24)|": Fraction(1, 10),
            "|M260+1(N14)|": Fraction(1, 10),
            "M262": Fraction(1, 10),
            "M261": Fraction(1, 10),
            "|M036+1(N24)|": Fraction(1, 10),
            "M036": Fraction(1, 30),
            "|M036+1(N14)|": Fraction(1, 30),
            "|M351+1(N14)|": Fraction(1, 30),
            "M351": Fraction(1, 30),
            "|M036+1(N39B)|": Fraction(1, 5),
            "|M036+1(N30C)|": Fraction(1, 30),
            "|M036+M035|": Fraction(1, 30),
            "M388": Fraction(1, 30),
            "M054": Fraction(1, 30),
            "M265": Fraction(1, 30),
            "M266": Fraction(1, 30),
            "M354": Fraction(1, 60),
            "|M036+1(N30D)|": Fraction(1, 60),
            "|M036+1(N39C)|": Fraction(1, 120),
        },
    ),
    (
        "squad_n14",
        {
            "M264": Fraction(1, 10),
            "M263": Fraction(1, 10),
            "M260": Fraction(1, 10),
            "|M260+1(N24)|": Fraction(1, 10),
            "|M260+1(N14)|": Fraction(1),
            "M262": Fraction(1, 10),
            "M261": Fraction(1, 10),
            "|M036+1(N24)|": Fraction(1, 10),
            "M036": Fraction(1, 30),
            "|M036+1(N14)|": Fraction(1, 3),
            "|M351+1(N14)|": Fraction(1, 3),
            "M351": Fraction(1, 30),
            "|M036+1(N39B)|": Fraction(1, 5),
            "|M036+1(N30C)|": Fraction(1, 30),
            "|M036+M035|": Fraction(1, 30),
            "M388": Fraction(1, 30),
            "M054": Fraction(1, 30),
            "M265": Fraction(1, 30),
            "M266": Fraction(1, 30),
            "M354": Fraction(1, 60),
            "|M036+1(N30D)|": Fraction(1, 60),
            "|M036+1(N39C)|": Fraction(1, 120),
        },
    ),
    (
        "squad_n14_half",
        {
            "M264": Fraction(1, 10),
            "M263": Fraction(1, 10),
            "M260": Fraction(1, 10),
            "|M260+1(N24)|": Fraction(1, 10),
            "|M260+1(N14)|": Fraction(1, 2),
            "M262": Fraction(1, 10),
            "M261": Fraction(1, 10),
            "|M036+1(N24)|": Fraction(1, 10),
            "M036": Fraction(1, 30),
            "|M036+1(N14)|": Fraction(1, 6),
            "|M351+1(N14)|": Fraction(1, 6),
            "M351": Fraction(1, 30),
            "|M036+1(N39B)|": Fraction(1, 5),
            "|M036+1(N30C)|": Fraction(1, 30),
            "|M036+M035|": Fraction(1, 30),
            "M388": Fraction(1, 30),
            "M054": Fraction(1, 30),
            "M265": Fraction(1, 60),
            "M266": Fraction(1, 60),
            "M354": Fraction(1, 60),
            "|M036+1(N30D)|": Fraction(1, 120),
            "|M036+1(N39C)|": Fraction(1, 120),
        },
    ),
)


# Monotonic 3-tier Proto-Elamite daily ration hierarchy:
# supervisors/equids >= adult workers >= junior/female workers >= half-ration children
SUPERVISOR_SIGNS = {"M264", "M263", "M260", "M262", "M261"}
ADULT_SIGNS = {
    "M036", "M035", "|M036+1(N14)|", "|M351+1(N14)|", "M351",
    "|M036+1(N30C)|", "|M036+M035|", "M388", "M054",
}
MID_SIGNS = {"M265", "M266"}
JUNIOR_SIGNS = {"M354"}
CHILD_SIGNS = {"|M036+1(N30D)|"}
INFANT_SIGNS = {"|M036+1(N39C)|"}

MONOTONIC_RATION_TIERS = tuple(
    (rs, ra, rj, rc)
    for rs in (Fraction(1, 5), Fraction(1, 10), Fraction(1, 15), Fraction(1, 20), Fraction(1, 30))
    for ra in (Fraction(1, 10), Fraction(1, 15), Fraction(1, 20), Fraction(1, 30), Fraction(1, 60))
    if ra <= rs and not (rs == Fraction(1, 15) and ra == Fraction(1, 15))
    and (ra != Fraction(1, 10) or rs == Fraction(1, 5))
    for rj in (Fraction(1, 30), Fraction(1, 60), Fraction(1, 120))
    if rj <= ra
    for rc in (Fraction(1, 60), Fraction(1, 120))
    if rc <= rj
)

CANONICAL_MULTIDAY_TIERS = tuple(
    (rs, ra, rj, rc)
    for rs in (Fraction(1, 5), Fraction(1, 10))
    for ra in (Fraction(1, 30), Fraction(1, 60))
    for rj in (Fraction(1, 30), Fraction(1, 60), Fraction(1, 120))
    if rj <= ra
    for rc in (Fraction(1, 60), Fraction(1, 120))
    if rc <= rj
)


def norm_sign(sign: str) -> str:
    has_g = "@g" in sign
    sign = sign.split("~")[0].split("@")[0]
    m = SINGLE_DIGIT_N_RE.match(sign)
    if m:
        sign = f"N0{m.group(1)}{m.group(2)}"
    if has_g and sign in ("N51", "N54"):
        return f"{sign}G"
    return sign


def _first_num_outside_pipes(line: str) -> int | None:
    masked = PIPE_RE.sub(lambda m: " " * len(m.group(0)), line)
    m = FIRST_NUM_RE.search(masked)
    return m.start() if m else None


def after_comma(line: str) -> str:
    if "," in line:
        return line.split(",", 1)[1]
    pos = _first_num_outside_pipes(line)
    if pos is not None:
        return line[pos:]
    return line


def is_broken_header_line(line: str, idx: int) -> bool:
    """Line 1 header like '1. [...] , [...]' or '1. M157 [...] , [...]' with no numerals."""
    if idx != 0 or extract_line_nums(line):
        return False
    if extract_line_num(line) != 1 or PRIME_LINE_RE.match(line):
        return False
    part = after_comma(line).strip()
    return part in ("", "[...]", "x", "[x]")


def _filter_line_channel(line: str, keep_atb: bool) -> str:
    """Pipe-safe channel filter keeping either @b or plain numerals outside |...|."""
    parts = re.split(r"(\|[^|]*\|)", line)
    out = []
    for p in parts:
        if p.startswith("|") and p.endswith("|"):
            out.append(p)
        else:
            def _repl(m: re.Match) -> str:
                is_b = "@b" in m.group(2)
                return m.group(0) if (is_b == keep_atb) else ""
            out.append(re.sub(r"(\d+)\((N\d+[A-Za-z0-9~@]*)\)[#?!]*", _repl, p))
    return "".join(out)


def canon_decomp(val: Fraction, sname: str) -> list[tuple[int, str]] | None:
    """Exact canonical Proto-Elamite sign decomposition in system sname."""
    if val <= 0 or sname not in CANON_UNITS:
        return None
    res: list[tuple[int, str]] = []
    rem = val
    for s, u in CANON_UNITS[sname]:
        q = int(rem // u)
        if q > 0:
            res.append((q, s))
            rem -= q * u
    return res if rem == 0 else None


def edge_break_status(line: str) -> tuple[bool, bool, bool]:
    """Return (left_brk, right_brk, mid_brk) relative to numerals after comma."""
    part = after_comma(line)
    masked = PIPE_RE.sub(lambda m: " " * len(m.group(0)), part)
    ms = list(NUM_RE.finditer(masked))
    if not ms:
        return False, False, False
    pre = masked[: ms[0].start()]
    post = masked[ms[-1].end() :]
    mid = masked[ms[0].start() : ms[-1].end()]
    left_brk = ("..." in pre) or bool(UNKNOWN_N_RE.search(pre))
    right_brk = ("..." in post) or bool(UNKNOWN_N_RE.search(post))
    mid_brk = ("..." in mid) or bool(UNKNOWN_N_RE.search(mid))
    return left_brk, right_brk, mid_brk


def is_bare_non_numeral_line(line: str) -> bool:
    """True for lines with no comma and no numerals (e.g. colophon '3. x' or bare header '1. [...]')."""
    return ("," not in line) and (not extract_line_nums(line))


def has_unknown_num_break(line: str) -> bool:
    part = after_comma(line)
    if "..." in part:
        return True
    return bool(UNKNOWN_N_RE.search(part))


def has_true_num_break(line: str) -> bool:
    """Unknown numeral break excluding bare comma-less non-numeral colophon/header lines."""
    if is_bare_non_numeral_line(line):
        return False
    return has_unknown_num_break(line)


def extract_line_nums(line: str) -> list[tuple[int, str]]:
    cleaned = PIPE_RE.sub("", line)
    return [(int(m.group(1)), norm_sign(m.group(2))) for m in NUM_RE.finditer(cleaned)]


def extract_line_nums_raw(line: str) -> list[tuple[int, str]]:
    cleaned = PIPE_RE.sub("", line)
    return [(int(m.group(1)), m.group(2)) for m in NUM_RE.finditer(cleaned)]


def extract_before_comma_tokens(line: str) -> list[str]:
    if "," in line:
        part = line.split(",", 1)[0]
    else:
        pos = _first_num_outside_pipes(line)
        if pos is None:
            return []
        part = line[:pos]
    part = LINE_PREFIX_RE.sub("", part)
    part = re.sub(r"[#?\[\]!]", "", part)
    return [tok for tok in part.split() if tok and tok not in ("x", "...")]


def has_broken_trailing_sign(line: str) -> bool:
    """True when the before-comma text is empty or ends with a broken/illegible sign (x / [...])."""
    if "," in line:
        part = line.split(",", 1)[0]
    else:
        pos = _first_num_outside_pipes(line)
        if pos is None:
            return True
        part = line[:pos]
    part = LINE_PREFIX_RE.sub("", part).strip()
    if not part:
        return True
    last = re.sub(r"[#?!\[\]]", "", part.split()[-1])
    return last in ("", "x", "...") or last.endswith("...")


def extract_before_comma_tokens_unbracketed(line: str) -> list[str]:
    """Extract before-comma signs while excluding editorial bracketed restorations like [M317?]."""
    if "," in line:
        part = line.split(",", 1)[0]
    else:
        pos = _first_num_outside_pipes(line)
        if pos is None:
            return []
        part = line[:pos]
    part = LINE_PREFIX_RE.sub("", part)
    part = re.sub(r"\[[^\]]*\]", "", part)
    part = re.sub(r"[#?!]", "", part)
    return [tok for tok in part.split() if tok and tok not in ("x", "...")]


def extract_sublabel(line: str) -> str | None:
    m = SUBLABEL_RE.match(line)
    return m.group(1).lower() if m else None


def extract_line_num(line: str) -> int | None:
    m = LINE_NUM_RE.match(line)
    return int(m.group(1)) if m else None


def find_reset_idxs(reverse_lines: list[str]) -> list[int]:
    """Detect all reverse line-number resets to 1. that have numerals after them."""
    resets: list[int] = []
    for idx in range(1, len(reverse_lines)):
        ln = reverse_lines[idx]
        if extract_line_num(ln) == 1:
            cur_sl = extract_sublabel(ln)
            prev_sl = extract_sublabel(reverse_lines[idx - 1])
            if cur_sl is not None and prev_sl is not None:
                continue
            if any(extract_line_nums(r) for r in reverse_lines[idx:]):
                resets.append(idx)
    return resets


def find_reset_idx(reverse_lines: list[str]) -> int | None:
    resets = find_reset_idxs(reverse_lines)
    return resets[-1] if resets else None


def base_m(tok: str) -> str:
    if tok.startswith("|") and tok.endswith("|"):
        return TILDE_RE.sub("", tok)
    return tok.split("~")[0]


def token_has_grain(tok: str) -> bool:
    bm = base_m(tok)
    if bm in GRAIN_SIGNS:
        return True
    if tok.startswith("|") and tok.endswith("|"):
        return any(g in tok for g in GRAIN_SIGNS)
    return False


def has_rev_grain_marker(line: str) -> bool:
    return any(g in line for g in REV_GRAIN_SIGNS)


def has_worker_evidence(lines: list[str]) -> bool:
    for ln in lines:
        for ws in WORKER_SIGNS:
            if ws in ln:
                return True
        if EMB_RATE_RE.search(ln):
            return True
    return False


def has_c_evidence_lines(
    toks: list[tuple[int, str]], lines: list[str]
) -> bool:
    return any(s in C_FRAC_SIGNS or s in ("N45", "N34") for _, s in toks) or any(
        "M288" in ln or "M297" in ln or "M289" in ln or "M290" in ln or "M298" in ln
        for ln in lines
    )


def has_carry_or_multi(
    obv_toks: list[tuple[int, str]], rev_toks: list[tuple[int, str]]
) -> bool:
    if len(obv_toks) >= 3:
        return True
    obv_signs: Counter[str] = Counter()
    for c, s in obv_toks:
        obv_signs[s] += c
    rev_signs: Counter[str] = Counter()
    for c, s in rev_toks:
        rev_signs[s] += c
    return obv_signs != rev_signs


def split_atb(lines: list[str]) -> tuple[list[tuple[int, str]], list[tuple[int, str]]]:
    plain: list[tuple[int, str]] = []
    atb: list[tuple[int, str]] = []
    for ln in lines:
        for cnt, raw in extract_line_nums_raw(ln):
            s = norm_sign(raw)
            if "@b" in raw:
                atb.append((cnt, s))
            else:
                plain.append((cnt, s))
    return plain, atb


def is_valid_total_line(toks: list[tuple[int, str]], sname: str) -> bool:
    if sname == "C":
        for c, s in toks:
            if s == "N01" and c >= 6:
                return False
            if s in ("N39B", "N39A") and c >= 5:
                return False
    elif sname == "S":
        for c, s in toks:
            if s == "N14" and c >= 6:
                return False
    elif sname == "B":
        for c, s in toks:
            if s == "N14" and c >= 6:
                return False
            if s == "N34" and c >= 2:
                return False
    elif sname == "E":
        for c, s in toks:
            if s == "N01" and c >= 6:
                return False
            if s == "N14" and c >= 3:
                return False
            if s == "N34" and c >= 10:
                return False
            if s == "N48" and c >= 6:
                return False
    return True


def eval_sys(toks: list[tuple[int, str]], sname: str) -> Fraction | None:
    if not toks:
        return None
    mapping = SYSTEMS[sname]
    total = Fraction(0)
    for cnt, sign in toks:
        if sign not in mapping:
            return None
        total += cnt * mapping[sign]
    return total


def eval_lines_match(
    obv_toks: list[tuple[int, str]],
    rev_lines: list[str],
    obv_lines: list[str] | None = None,
) -> tuple[str | None, Fraction | None]:
    rev_toks = [x for ln in rev_lines for x in extract_line_nums(ln)]
    if not obv_toks or not rev_toks:
        return None, None
    has_area_sign = any(s in ("N34", "N48", "N45", "N46") for _, s in obv_toks + rev_toks)
    sys_order = ("D", "C", "S", "B", "E") if has_area_sign else ("D", "C", "S", "B")
    for sname in sys_order:
        if not all(is_valid_total_line(extract_line_nums(ln), sname) for ln in rev_lines):
            continue
        if sname == "E" and obv_lines is not None:
            if not all(is_valid_total_line(extract_line_nums(ln), sname) for ln in obv_lines):
                continue
        if sname in ("S", "B"):
            all_s = {s for _, s in obv_toks + rev_toks}
            if sname == "S" and not (all_s & {"N34", "N48", "N45", "N54"}):
                continue
            if sname == "B" and not (all_s & {"N34", "N51", "N54", "N56"}):
                continue
        ov = eval_sys(obv_toks, sname)
        rv = eval_sys(rev_toks, sname)
        if ov is not None and rv is not None and ov > 0 and ov == rv:
            return sname, ov
    return None, None


def _is_c_frac_match(sname: str, rtoks: list[tuple[int, str]]) -> bool:
    return sname == "C" and any(s in C_FRAC_SIGNS for _, s in rtoks)


def _has_c_frac_carry(
    sname: str,
    obv_toks: list[tuple[int, str]],
    rev_toks: list[tuple[int, str]],
) -> bool:
    if sname != "C":
        return False
    if any(s in C_FRAC_SIGNS for _, s in rev_toks):
        return True
    return any(s in C_FRAC_SIGNS for _, s in obv_toks) and has_carry_or_multi(obv_toks, rev_toks)


def _dedup_inline_grain_subtotals(num_entries: list[str]) -> list[str] | None:
    """If 1-3 worker lines are immediately followed by an explicit M297/M288 or C-fraction ration
    subtotal whose value matches standard worker ration rates, drop the worker line(s) to avoid
    double-counting."""
    dedup: list[str] = []
    i = 0
    changed = False
    std_pair_rates = (
        Fraction(2, 5),
        Fraction(1, 5),
        Fraction(1, 10),
        Fraction(1, 15),
        Fraction(1, 20),
        Fraction(1, 30),
        Fraction(1, 60),
        Fraction(1, 120),
    )
    single_rates = UNIT_RATIONS + (Fraction(3, 10), Fraction(2, 5))
    tablet_has_worker = has_worker_evidence(num_entries)

    def _is_sub_grain(ln_g: str, tg: list[tuple[int, str]], sg: list[str]) -> bool:
        return bool(
            (sg and any(token_has_grain(t) for t in sg))
            or (any(s in C_FRAC_SIGNS for _, s in tg) and not has_worker_evidence([ln_g]))
        )

    def _is_sub_worker(ln_w: str, tw: list[tuple[int, str]], sw: list[str]) -> bool:
        return (
            not (sw and any(token_has_grain(t) for t in sw))
            and not any(s in C_FRAC_SIGNS for _, s in tw)
        )

    while i < len(num_entries):
        if i + 3 < len(num_entries):
            t1, t2, t3, t4 = [extract_line_nums(num_entries[i + k]) for k in range(4)]
            s1, s2, s3, s4 = [extract_before_comma_tokens(num_entries[i + k]) for k in range(4)]
            if (
                _is_sub_grain(num_entries[i + 3], t4, s4)
                and _is_sub_worker(num_entries[i], t1, s1)
                and _is_sub_worker(num_entries[i + 1], t2, s2)
                and _is_sub_worker(num_entries[i + 2], t3, s3)
                and all(has_worker_evidence([num_entries[i + k]]) for k in range(3))
            ):
                v4 = eval_sys(t4, "C")
                if v4 is not None and v4 > 0:
                    matched_3 = False
                    for _, tbl in RATION_SCHEDULES[:4]:
                        acc3 = Fraction(0)
                        ok3 = True
                        for k in range(3):
                            vk = eval_sys(extract_line_nums(num_entries[i + k]), "D") or eval_sys(
                                extract_line_nums(num_entries[i + k]), "B"
                            )
                            sk = extract_before_comma_tokens(num_entries[i + k])
                            rk = None
                            for tok in reversed(sk):
                                if tok in tbl:
                                    rk = tbl[tok]
                                    break
                                if base_m(tok) in tbl:
                                    rk = tbl[base_m(tok)]
                                    break
                            if vk is None or rk is None:
                                ok3 = False
                                break
                            acc3 += vk * rk
                        if ok3 and acc3 == v4:
                            matched_3 = True
                            break
                    if matched_3:
                        dedup.append(num_entries[i + 3])
                        i += 4
                        changed = True
                        continue
        if i + 2 < len(num_entries):
            t1 = extract_line_nums(num_entries[i])
            t2 = extract_line_nums(num_entries[i + 1])
            t3 = extract_line_nums(num_entries[i + 2])
            s1 = extract_before_comma_tokens(num_entries[i])
            s2 = extract_before_comma_tokens(num_entries[i + 1])
            s3 = extract_before_comma_tokens(num_entries[i + 2])
            if (
                _is_sub_grain(num_entries[i + 2], t3, s3)
                and _is_sub_worker(num_entries[i], t1, s1)
                and _is_sub_worker(num_entries[i + 1], t2, s2)
                and (
                    (has_worker_evidence([num_entries[i]]) and has_worker_evidence([num_entries[i + 1]]))
                    or (
                        tablet_has_worker
                        and (s3 and any(token_has_grain(t) for t in s3))
                        and (has_worker_evidence([num_entries[i]]) or has_worker_evidence([num_entries[i + 1]]))
                    )
                )
            ):
                v1 = eval_sys(t1, "D") or eval_sys(t1, "B")
                v2 = eval_sys(t2, "D") or eval_sys(t2, "B")
                v3 = eval_sys(t3, "C")
                if v1 is not None and v2 is not None and v3 is not None and (v1 + v2) > 0:
                    matched_pair = (v3 / (v1 + v2)) in UNIT_RATIONS
                    if not matched_pair:
                        for r1 in std_pair_rates:
                            for r2 in std_pair_rates:
                                if v1 * r1 + v2 * r2 == v3:
                                    matched_pair = True
                                    break
                            if matched_pair:
                                break
                    if matched_pair:
                        dedup.append(num_entries[i + 2])
                        i += 3
                        changed = True
                        continue
        if i + 1 < len(num_entries):
            t1 = extract_line_nums(num_entries[i])
            t2 = extract_line_nums(num_entries[i + 1])
            s1 = extract_before_comma_tokens(num_entries[i])
            s2 = extract_before_comma_tokens(num_entries[i + 1])
            if (
                _is_sub_grain(num_entries[i + 1], t2, s2)
                and _is_sub_worker(num_entries[i], t1, s1)
                and (
                    (s2 and any(token_has_grain(t) for t in s2))
                    or has_worker_evidence([num_entries[i]])
                )
            ):
                v1 = eval_sys(t1, "D")
                if v1 is None:
                    v1 = eval_sys(t1, "B")
                v2 = eval_sys(t2, "C")
                if v1 is not None and v2 is not None and v1 > 0 and (v2 / v1) in single_rates:
                    dedup.append(num_entries[i + 1])
                    i += 2
                    changed = True
                    continue
        dedup.append(num_entries[i])
        i += 1
    return dedup if (changed and len(dedup) >= 2) else None


def _try_ration_reconcile_core(
    num_entries: list[str],
    broken_non_num: int,
    broken_in_other_sublabel: bool,
    rev_line: str,
    allow_a2: bool = True,
    rev_toks_override: list[tuple[int, str]] | None = None,
    has_grain_override: bool | None = None,
) -> tuple[Fraction, str] | None:
    """Core D->C / B->C ration reconciliation against one intact grain reverse line (or combined 2-line grain)."""
    rtoks = rev_toks_override if rev_toks_override is not None else extract_line_nums(rev_line)
    has_cfrac = any(s in C_FRAC_SIGNS for _, s in rtoks)
    n_cfrac = sum(1 for _, s in rtoks if s in C_FRAC_SIGNS)
    obv_has_grain = any(
        any(token_has_grain(t) for t in extract_before_comma_tokens(ln)) for ln in num_entries
    )
    if has_grain_override is not None:
        has_grain = has_grain_override
    else:
        has_grain = has_rev_grain_marker(rev_line) or (
            has_broken_trailing_sign(rev_line)
            and n_cfrac >= 2
            and len(rtoks) >= 3
            and (obv_has_grain or has_worker_evidence(num_entries))
        )
    rv_c = eval_sys(rtoks, "C")
    if rv_c is None or rv_c <= 0:
        return None
    if len(num_entries) < 2 or not has_worker_evidence(num_entries):
        return None

    has_b_sign = any(
        s in ("N34", "N51", "N54", "N56")
        for ln in num_entries
        for _, s in extract_line_nums(ln)
    )
    has_s_sign = any(
        s in ("N34", "N48", "N45", "N54")
        for ln in num_entries
        for _, s in extract_line_nums(ln)
    )
    count_systems: tuple[str, ...] = ("D",)
    if has_b_sign:
        count_systems = count_systems + ("B",)
    if has_s_sign:
        count_systems = count_systems + ("S",)

    # A. Standard scholarly multi-class Proto-Elamite ration schedules (strict known signs only;
    #    right-to-left worker sign lookup; allow at most 1 broken-sign line when >=3 known workers)
    for count_sys in count_systems:
      for tname, tbl in RATION_SCHEDULES:
        if tname in ("std_daily", "half_child", "super_fifth", "equid_5_10"):
            mults = (1, 2, 3, 4, 5, 6, 10, 12, 15, 20, 30, 60)
        else:
            mults = (1,)
        for mult in mults:
            if mult > 1:
                if broken_non_num > 0 or not has_rev_grain_marker(rev_line):
                    continue
                if len(rtoks) < 2 and not (mult in (5, 6, 10, 15, 20, 30, 60) and rv_c >= 2):
                    continue
            tot = Fraction(0)
            d_raw = Fraction(0)
            n_w = 0
            unk_vals: list[Fraction] = []
            ok = True
            for ln in num_entries:
                toks = extract_line_nums(ln)
                signs = extract_before_comma_tokens(ln)
                last = signs[-1] if signs else ""
                if any(s in C_FRAC_SIGNS for _, s in toks) or token_has_grain(last):
                    vc = eval_sys(toks, "C")
                    if vc is None:
                        ok = False
                        break
                    tot += vc
                    continue
                vd = eval_sys(toks, count_sys)
                if vd is None and count_sys == "D":
                    vd = eval_sys(toks, "B")
                if vd is None:
                    ok = False
                    break
                rate = None
                last_bm = base_m(last) if last else ""
                if last in tbl and not (has_broken_trailing_sign(ln) and last_bm == "M388"):
                    rate = tbl[last]
                elif last_bm in tbl and not (has_broken_trailing_sign(ln) and last_bm == "M388"):
                    rate = tbl[last_bm]
                elif last_bm == "M035":
                    rate = tbl["M036"]
                else:
                    em = EMB_RATE_RE.search(ln)
                    if em:
                        rc, rs = int(em.group(1)), norm_sign(em.group(2))
                        if rs in C_FRAC_SIGNS:
                            rate = rc * SYSTEMS["C"][rs]
                    if rate is None and not has_broken_trailing_sign(ln):
                        for ti in range(len(signs) - 1, -1, -1):
                            tok = signs[ti]
                            bm = base_m(tok)
                            if bm == "M388" and ti != len(signs) - 1:
                                continue
                            if tok in tbl:
                                rate = tbl[tok]
                                break
                            if bm in tbl:
                                rate = tbl[bm]
                                break
                            if bm == "M035":
                                rate = tbl["M036"]
                                break
                            if tok.startswith("|") and tok.endswith("|"):
                                for ws in ("M264", "M263", "M260", "M262", "M261", "M036", "M351", "M265", "M266", "M354"):
                                    if ws in tok and ws in tbl:
                                        rate = tbl[ws]
                                        break
                                if rate is not None:
                                    break
                if rate is not None:
                    tot += vd * rate * mult
                    d_raw += vd
                    n_w += 1
                elif (
                    mult == 1
                    and (
                        (not signs or has_broken_trailing_sign(ln))
                        or (
                            has_rev_grain_marker(rev_line)
                            and (
                                (n_cfrac >= 2 and len(rtoks) >= 3 and len(num_entries) >= 4)
                                or (has_cfrac and len(rtoks) >= 2 and broken_non_num == 0 and len(num_entries) >= 4)
                            )
                            and tname in ("std_daily", "half_child", "super_fifth", "equid_5_10", "equid_2_5")
                        )
                    )
                    and (
                        broken_non_num == 0
                        or (has_grain and (broken_in_other_sublabel or broken_non_num <= 2))
                    )
                    and has_cfrac
                    and len(rtoks) >= 2
                ):
                    unk_vals.append(vd)
                    d_raw += vd
                    max_unk = (
                        6
                        if (
                            has_rev_grain_marker(rev_line)
                            and n_cfrac >= 2
                            and len(rtoks) >= 3
                            and tname in ("std_daily", "half_child", "super_fifth", "equid_5_10", "equid_2_5")
                        )
                        else (
                            2
                            if (
                                has_rev_grain_marker(rev_line)
                                and has_cfrac
                                and len(rtoks) >= 2
                                and broken_non_num == 0
                                and tname in ("std_daily", "half_child", "super_fifth", "equid_5_10", "equid_2_5")
                            )
                            else 1
                        )
                    )
                    if len(unk_vals) > max_unk:
                        ok = False
                        break
                else:
                    ok = False
                    break
            if ok and not unk_vals:
                if mult > 1:
                    min_w = (
                        2
                        if (
                            has_rev_grain_marker(rev_line)
                            and has_cfrac
                            and len(rtoks) >= 2
                            and broken_non_num == 0
                            and mult in (2, 3, 4, 5, 6, 10, 15, 20, 30)
                        )
                        else 3
                    )
                else:
                    min_w = (
                        3
                        if (broken_non_num > 0 or len(rtoks) == 1 or not has_cfrac)
                        else (
                            1
                            if (
                                tname in ("std_daily", "half_child", "super_fifth", "equid_5_10", "equid_3_10", "equid_2_5", "equid_half")
                                and len(num_entries) >= 2
                                and has_grain
                                and has_cfrac
                                and len(rtoks) >= 2
                                and (len(num_entries) >= 3 or (rv_c > 0 and tot != d_raw and len(num_entries) - n_w >= 1))
                            )
                            else 2
                        )
                    )
                cross_radix_diff = (
                    mult > 1
                    and d_raw == rv_c
                    and eval_sys(
                        [x for ln in num_entries for x in extract_line_nums(ln)], "C"
                    )
                    != rv_c
                )
                if n_w >= min_w and tot == rv_c and (d_raw != rv_c or cross_radix_diff):
                    label = f"{tname}" if mult == 1 else f"{tname}x{mult}"
                    if count_sys == "B":
                        label = f"B:{label}"
                    return rv_c, f"Proto-Elamite ration schedule ({label})"
            elif ok and unk_vals and (
                (len(unk_vals) == 1 and n_w >= 3)
                or (len(unk_vals) >= 2 and n_w >= 3 and len(rtoks) >= 3 and n_cfrac >= 2)
                or (
                    len(unk_vals) <= 2
                    and n_w >= 3
                    and broken_non_num == 0
                    and has_rev_grain_marker(rev_line)
                    and has_cfrac
                    and len(rtoks) >= 2
                    and tname in ("std_daily", "half_child", "super_fifth", "equid_5_10", "equid_2_5")
                )
                or (
                    len(unk_vals) == 1
                    and n_w == 2
                    and tname in ("std_daily", "half_child", "super_fifth", "equid_5_10")
                    and broken_non_num == 0
                    and has_grain
                    and has_cfrac
                    and len(rtoks) >= 2
                )
            ):
                rem = rv_c - tot
                unk_sum = sum(unk_vals)
                r_cands = (
                    (Fraction(1, 5), Fraction(1, 10), Fraction(1, 30), Fraction(1, 60), Fraction(1, 120))
                    if Fraction(1, 5) in tbl.values()
                    else (Fraction(1, 10), Fraction(1, 30), Fraction(1, 60), Fraction(1, 120))
                )
                for r_cand in r_cands:
                    if unk_sum * r_cand == rem and d_raw != rv_c:
                        return rv_c, f"Proto-Elamite ration schedule ({tname}+unlisted)"

    # A2. Monotonic 3-tier Proto-Elamite daily ration hierarchy:
    #     supervisors (M264 >= M263 >= M260/M262/M261) >= adults >= mid (M265/M266) >= junior (M354) >= children
    a2_bnn_limit = 12 if (has_grain and broken_in_other_sublabel) else (4 if has_grain else 0)
    if allow_a2 and (
        (
            len(num_entries) >= 3
            and (
                (has_cfrac and len(rtoks) >= 2 and broken_non_num <= a2_bnn_limit)
                or (has_grain and broken_non_num == 0 and (has_cfrac or len(rtoks) >= 2))
            )
        )
        or (
            len(num_entries) == 2
            and broken_non_num == 0
            and has_grain
            and has_cfrac
            and len(rtoks) >= 2
        )
    ):
      for count_sys_m in count_systems:
        c_tot = Fraction(0)
        # tiers: 0=M264, 1=adult, 2=junior(M354), 3=child, 4=fixed_embedded, 5=mid(M265/M266), 6=M263, 7=M260/M262/M261
        tiers = [Fraction(0)] * 8
        d_raw_m = Fraction(0)
        n_wm = 0
        unk_m: list[Fraction] = []
        unk_m_all_broken = True
        ok_m = True
        for ln in num_entries:
            toks = extract_line_nums(ln)
            signs = extract_before_comma_tokens(ln)
            last = signs[-1] if signs else ""
            if any(s in C_FRAC_SIGNS for _, s in toks) or token_has_grain(last):
                vc = eval_sys(toks, "C")
                if vc is None:
                    ok_m = False
                    break
                c_tot += vc
                continue
            vd = eval_sys(toks, count_sys_m)
            if vd is None and count_sys_m == "D":
                vd = eval_sys(toks, "B")
            if vd is None:
                ok_m = False
                break
            matched_tier = None
            if not has_broken_trailing_sign(ln):
                for ti in range(len(signs) - 1, -1, -1):
                    tok = signs[ti]
                    bm = base_m(tok)
                    if bm == "M388" and ti != len(signs) - 1:
                        continue
                    if tok in CHILD_SIGNS or bm in CHILD_SIGNS:
                        matched_tier = 3
                        break
                    if tok in INFANT_SIGNS or bm in INFANT_SIGNS:
                        tiers[4] += vd * Fraction(1, 120)
                        matched_tier = 4
                        break
                    if tok in ADULT_SIGNS or bm in ADULT_SIGNS:
                        matched_tier = 1
                        break
                    if bm == "M264":
                        matched_tier = 0
                        break
                    if bm == "M263":
                        matched_tier = 6
                        break
                    if bm in SUPERVISOR_SIGNS:
                        matched_tier = 7
                        break
                    if bm in MID_SIGNS:
                        matched_tier = 5
                        break
                    if bm in JUNIOR_SIGNS:
                        matched_tier = 2
                        break
                    if tok.startswith("|") and tok.endswith("|"):
                        em = EMB_RATE_RE.search(tok)
                        if em and norm_sign(em.group(2)) in C_FRAC_SIGNS:
                            tiers[4] += vd * int(em.group(1)) * SYSTEMS["C"][norm_sign(em.group(2))]
                            matched_tier = 4
                            break
                        if "M264" in tok:
                            matched_tier = 0
                            break
                        if "M263" in tok:
                            matched_tier = 6
                            break
                        if any(s in tok for s in SUPERVISOR_SIGNS):
                            matched_tier = 7
                            break
                        if "M036" in tok or "M035" in tok or "M351" in tok:
                            matched_tier = 1
                            break
                        if "M265" in tok or "M266" in tok:
                            matched_tier = 5
                            break
                        if "M354" in tok:
                            matched_tier = 2
                            break
            elif signs and base_m(signs[-1]) != "M388":
                tok = signs[-1]
                bm = base_m(tok)
                if tok in CHILD_SIGNS or bm in CHILD_SIGNS:
                    matched_tier = 3
                elif tok in INFANT_SIGNS or bm in INFANT_SIGNS:
                    tiers[4] += vd * Fraction(1, 120)
                    matched_tier = 4
                elif tok in ADULT_SIGNS or bm in ADULT_SIGNS:
                    matched_tier = 1
                elif bm == "M264":
                    matched_tier = 0
                elif bm == "M263":
                    matched_tier = 6
                elif bm in SUPERVISOR_SIGNS:
                    matched_tier = 7
                elif bm in MID_SIGNS:
                    matched_tier = 5
                elif bm in JUNIOR_SIGNS:
                    matched_tier = 2
            if matched_tier is None:
                is_brk_sign_ln = (not signs or has_broken_trailing_sign(ln))
                if (
                    (
                        is_brk_sign_ln
                        or (
                            has_rev_grain_marker(rev_line)
                            and n_cfrac >= 2
                            and len(rtoks) >= 3
                            and (broken_non_num <= 1 or broken_in_other_sublabel)
                            and len(num_entries) >= 4
                        )
                    )
                    and (broken_non_num == 0 or broken_in_other_sublabel or broken_non_num == 1)
                    and has_grain
                    and has_cfrac
                    and len(rtoks) >= 2
                ):
                    if not is_brk_sign_ln:
                        unk_m_all_broken = False
                    unk_m.append(vd)
                    d_raw_m += vd
                    max_unk_m = (
                        4
                        if (
                            has_rev_grain_marker(rev_line)
                            and n_cfrac >= 2
                            and len(rtoks) >= 3
                            and (broken_non_num <= 1 or broken_in_other_sublabel)
                        )
                        else 1
                    )
                    if len(unk_m) > max_unk_m:
                        ok_m = False
                        break
                    continue
                ok_m = False
                break
            if matched_tier != 4:
                tiers[matched_tier] += vd
            d_raw_m += vd
            n_wm += 1
        if ok_m and d_raw_m != rv_c:
            rem_m_all = rv_c - c_tot
            if rem_m_all > 0:
                n_sup_classes = int(tiers[0] > 0) + int(tiers[6] > 0) + int(tiers[7] > 0)
                if not unk_m:
                    min_wm = (
                        3
                        if (
                            broken_non_num > 0
                            or len(rtoks) == 1
                            or not has_cfrac
                            or not has_grain
                        )
                        else 2
                    )
                    if n_wm >= min_wm:
                        mid_modes = (
                            ((0, 1, 2, 3) if tiers[1] > 0 else (0, 2, 3))
                            if tiers[5] > 0
                            else (2,)
                        )
                        if (
                            broken_non_num == 0
                            and has_rev_grain_marker(rev_line)
                            and len(rtoks) >= 2
                            and n_wm >= 3
                        ):
                            a2_mults = (
                                (1, 2, 3, 4, 5, 6, 10, 12, 15, 20, 30)
                                if has_cfrac
                                else (1, 5, 6, 10, 15, 20, 30)
                            )
                        else:
                            a2_mults = (1,)
                        for a2_m in a2_mults:
                            tier_grid = (
                                CANONICAL_MULTIDAY_TIERS
                                if (a2_m > 1 and (not has_cfrac or a2_m in (4, 12, 20)))
                                else MONOTONIC_RATION_TIERS
                            )
                            for rs, ra, rj, rc in tier_grid:
                                if rs == ra and n_wm < 3:
                                    continue
                                if a2_m > 1 and rs == ra:
                                    continue
                                sup_combos = [(rs, rs, rs)]
                                if (
                                    a2_m == 1
                                    and n_sup_classes == 1
                                    and tiers[0] > 0
                                    and rs == Fraction(1, 5)
                                    and has_rev_grain_marker(rev_line)
                                    and has_cfrac
                                    and len(rtoks) >= 2
                                    and broken_non_num == 0
                                ):
                                    sup_combos.append((Fraction(3, 10), rs, rs))
                                    sup_combos.append((Fraction(2, 5), rs, rs))
                                if (
                                    a2_m == 1
                                    and n_sup_classes >= 2
                                    and has_cfrac
                                    and len(rtoks) >= 2
                                    and (n_wm >= 3 or (n_wm == 2 and has_rev_grain_marker(rev_line) and broken_non_num == 0))
                                ):
                                    if tiers[0] > 0 and rs < Fraction(1, 5):
                                        sup_combos.append((Fraction(1, 5), rs, rs))
                                    if tiers[0] > 0 and rs <= Fraction(1, 10):
                                        sup_combos.append((Fraction(3, 10), Fraction(1, 5), rs))
                                        sup_combos.append((Fraction(3, 10), rs, rs))
                                        sup_combos.append((Fraction(2, 5), Fraction(1, 5), rs))
                                        sup_combos.append((Fraction(2, 5), Fraction(1, 10), rs))
                                    if (tiers[0] > 0 or tiers[6] > 0) and tiers[7] > 0 and rs < Fraction(1, 5):
                                        sup_combos.append((Fraction(1, 5), Fraction(1, 5), rs))
                                    if (tiers[0] > 0 or tiers[6] > 0) and tiers[7] > 0 and ra < rs:
                                        sup_combos.append((rs, rs, ra))
                                    if tiers[0] > 0 and tiers[6] > 0 and tiers[7] > 0 and ra < Fraction(1, 10):
                                        sup_combos.append((Fraction(1, 5), Fraction(1, 10), ra))
                                elif (
                                    a2_m > 1
                                    and n_sup_classes >= 2
                                    and n_wm >= 3
                                    and tiers[0] > 0
                                    and rs == Fraction(1, 10)
                                    and has_cfrac
                                ):
                                    sup_combos.append((Fraction(1, 5), rs, rs))
                                for r264, r263, r260 in sup_combos:
                                    sup_val = tiers[0] * r264 + tiers[6] * r263 + tiers[7] * r260
                                    for mm in mid_modes:
                                        if mm == 0 and rs > Fraction(1, 10):
                                            continue
                                        if mm == 3 and rc == rj:
                                            continue
                                        rm = rs if mm == 0 else (ra if mm == 1 else (rj if mm == 2 else rc))
                                        if (
                                            (
                                                sup_val
                                                + tiers[1] * ra
                                                + tiers[5] * rm
                                                + tiers[2] * rj
                                                + tiers[3] * rc
                                                + tiers[4]
                                            )
                                            * a2_m
                                            == rem_m_all
                                        ):
                                            mlab = "" if a2_m == 1 else f"x{a2_m}"
                                            return (
                                                rv_c,
                                                f"monotonic 3-tier ration schedule ({rs},{ra},{rj},{rc}{mlab})",
                                            )
                elif unk_m and (
                    (
                        n_wm >= 3
                        and (
                            has_rev_grain_marker(rev_line)
                            or (has_grain and unk_m_all_broken and n_cfrac >= 2 and len(rtoks) >= 3)
                        )
                    )
                    or (
                        n_wm == 2
                        and len(unk_m) == 1
                        and broken_non_num == 0
                        and has_rev_grain_marker(rev_line)
                        and n_cfrac >= 2
                        and len(rtoks) >= 3
                    )
                ):
                    rem_m = rem_m_all - tiers[4]
                    unk_m_sum = sum(unk_m)
                    if rem_m > 0:
                        mid_modes = (
                            ((0, 1, 2, 3) if tiers[1] > 0 else (0, 2, 3))
                            if tiers[5] > 0
                            else (2,)
                        )
                        for rs, ra, rj, rc in MONOTONIC_RATION_TIERS:
                            if rs == ra:
                                continue
                            sup_combos_u = [(rs, rs, rs)]
                            if n_sup_classes >= 2 and has_cfrac and len(rtoks) >= 2:
                                if tiers[0] > 0 and rs < Fraction(1, 5):
                                    sup_combos_u.append((Fraction(1, 5), rs, rs))
                                if (tiers[0] > 0 or tiers[6] > 0) and tiers[7] > 0 and rs < Fraction(1, 5):
                                    sup_combos_u.append((Fraction(1, 5), Fraction(1, 5), rs))
                                if (tiers[0] > 0 or tiers[6] > 0) and tiers[7] > 0 and ra < rs:
                                    sup_combos_u.append((rs, rs, ra))
                            for r264, r263, r260 in sup_combos_u:
                                sup_val = tiers[0] * r264 + tiers[6] * r263 + tiers[7] * r260
                                for mm in mid_modes:
                                    if mm == 0 and rs > Fraction(1, 10):
                                        continue
                                    if mm == 3 and rc == rj:
                                        continue
                                    rm = rs if mm == 0 else (ra if mm == 1 else (rj if mm == 2 else rc))
                                    r_rem = rem_m - (
                                        sup_val
                                        + tiers[1] * ra
                                        + tiers[5] * rm
                                        + tiers[2] * rj
                                        + tiers[3] * rc
                                    )
                                    if r_rem > 0 and (r_rem / unk_m_sum) in (r264, r263, r260, rs, ra, rj, rc):
                                        return (
                                            rv_c,
                                            f"monotonic 3-tier ration schedule ({rs},{ra},{rj},{rc}+unlisted)",
                                        )

    # B. Uniform unit ration rate (strictly requires >=2 C tokens with C-fraction and no broken non-numeral lines)
    if broken_non_num == 0 and has_cfrac and len(rtoks) >= 2 and has_grain:
        c_sum = Fraction(0)
        d_sum = Fraction(0)
        n_d = 0
        ok = True
        for ln in num_entries:
            toks = extract_line_nums(ln)
            signs = extract_before_comma_tokens(ln)
            last = signs[-1] if signs else ""
            if any(s in C_FRAC_SIGNS for _, s in toks) or token_has_grain(last):
                vc = eval_sys(toks, "C")
                if vc is None:
                    ok = False
                    break
                c_sum += vc
            else:
                vd = eval_sys(toks, "D")
                if vd is None:
                    vd = eval_sys(toks, "B")
                if vd is None:
                    ok = False
                    break
                d_sum += vd
                n_d += 1
        if ok and n_d >= 3 and d_sum >= 5 and rv_c > c_sum:
            rem = rv_c - c_sum
            for rate in UNIT_RATIONS:
                if d_sum * rate == rem:
                    return rv_c, f"uniform Proto-Elamite ration rate ({rate})"
    return None


def _try_ration_reconcile(
    entries: list[str],
    rev_line: str,
    allow_a2: bool = True,
    rev_toks_override: list[tuple[int, str]] | None = None,
    has_grain_override: bool | None = None,
) -> tuple[Fraction, str] | None:
    """Test exact D->C / B->C ration reconciliation of entries against one intact grain reverse line."""
    if rev_toks_override is None and has_unknown_num_break(rev_line):
        return None
    rtoks = rev_toks_override if rev_toks_override is not None else extract_line_nums(rev_line)
    if not rtoks or not is_valid_total_line(rtoks, "C"):
        return None
    has_cfrac = any(s in C_FRAC_SIGNS for _, s in rtoks)
    n_cfrac = sum(1 for _, s in rtoks if s in C_FRAC_SIGNS)
    obv_has_grain = any(
        any(token_has_grain(t) for t in extract_before_comma_tokens(ln)) for ln in entries
    )
    if has_grain_override is not None:
        has_grain = has_grain_override
    else:
        has_grain = has_rev_grain_marker(rev_line) or (
            has_broken_trailing_sign(rev_line)
            and n_cfrac >= 2
            and len(rtoks) >= 3
            and (obv_has_grain or has_worker_evidence(entries))
        )
    if not (has_grain or (has_cfrac and len(rtoks) >= 2)):
        return None
    if len(rtoks) == 1 and not has_grain:
        return None
    tablet_has_w = has_worker_evidence(entries)

    def _is_redundant_broken_inline_grain(idx: int) -> bool:
        """A broken M297/M288 line immediately following an intact worker line is a redundant
        broken inline grain subtotal, not a missing independent entry."""
        if idx <= 0:
            return False
        ln_cur = entries[idx]
        if not has_true_num_break(ln_cur):
            return False
        sg_cur = extract_before_comma_tokens(ln_cur)
        if not (sg_cur and any(token_has_grain(t) for t in sg_cur)):
            return False
        prev = entries[idx - 1]
        ptoks = extract_line_nums(prev)
        if not ptoks or has_unknown_num_break(prev):
            return False
        psg = extract_before_comma_tokens(prev)
        return (
            not (psg and any(token_has_grain(t) for t in psg))
            and not any(s in C_FRAC_SIGNS for _, s in ptoks)
            and (
                has_worker_evidence([prev])
                or (tablet_has_w and has_rev_grain_marker(rev_line))
            )
        )

    def _worker_std_rate(ln_w: str) -> Fraction | None:
        em = EMB_RATE_RE.search(ln_w)
        if em:
            rc, rs = int(em.group(1)), norm_sign(em.group(2))
            if rs in C_FRAC_SIGNS:
                return rc * SYSTEMS["C"][rs]
        tbl = RATION_SCHEDULES[0][1]
        for tok in reversed(extract_before_comma_tokens(ln_w)):
            if tok in tbl:
                return tbl[tok]
            bm = base_m(tok)
            if bm in tbl:
                return tbl[bm]
        return None

    # Drop redundant broken inline grain lines, and absorb (broken non-grain + adjacent worker)
    # or broken explicit worker line immediately preceding an intact explicit M288/M297 grain subtotal
    filtered_entries: list[str] = []
    idx = 0
    while idx < len(entries):
        if _is_redundant_broken_inline_grain(idx):
            idx += 1
            continue
        if idx + 2 < len(entries):
            l0, l1, l2 = entries[idx], entries[idx + 1], entries[idx + 2]
            sg2 = extract_before_comma_tokens(l2)
            t2 = extract_line_nums(l2)
            if (
                sg2
                and any(token_has_grain(t) for t in sg2)
                and t2
                and not has_unknown_num_break(l2)
            ):
                v2 = eval_sys(t2, "C")
                if v2 is not None and v2 > 0:
                    absorbed = False
                    for brk_ln, wrk_ln in ((l0, l1), (l1, l0)):
                        bsg = extract_before_comma_tokens(brk_ln)
                        wsg = extract_before_comma_tokens(wrk_ln)
                        wt = extract_line_nums(wrk_ln)
                        if (
                            has_true_num_break(brk_ln)
                            and not (bsg and any(token_has_grain(t) for t in bsg))
                            and wt
                            and not has_unknown_num_break(wrk_ln)
                            and not (wsg and any(token_has_grain(t) for t in wsg))
                            and not any(s in C_FRAC_SIGNS for _, s in wt)
                            and has_worker_evidence([wrk_ln])
                        ):
                            vw = eval_sys(wt, "D") or eval_sys(wt, "B")
                            rw = _worker_std_rate(wrk_ln)
                            if vw is not None and rw is not None and v2 > vw * rw:
                                filtered_entries.append(l2)
                                idx += 3
                                absorbed = True
                                break
                    if absorbed:
                        continue
        if idx + 1 < len(entries):
            l0, l1 = entries[idx], entries[idx + 1]
            sg0 = extract_before_comma_tokens(l0)
            sg1 = extract_before_comma_tokens(l1)
            t1 = extract_line_nums(l1)
            same_case_pair = (
                extract_line_num(l0) is not None
                and extract_line_num(l0) == extract_line_num(l1)
                and extract_sublabel(l0) is not None
                and extract_sublabel(l1) is not None
                and extract_sublabel(l0) != extract_sublabel(l1)
            )
            if (
                has_true_num_break(l0)
                and not (sg0 and any(token_has_grain(t) for t in sg0))
                and (has_worker_evidence([l0]) or same_case_pair)
                and sg1
                and any(token_has_grain(t) for t in sg1)
                and t1
                and not has_unknown_num_break(l1)
            ):
                filtered_entries.append(l1)
                idx += 2
                continue
        filtered_entries.append(entries[idx])
        idx += 1

    num_entries = [ln for ln in filtered_entries if extract_line_nums(ln)]
    if len(num_entries) < 2:
        return None
    if any(has_unknown_num_break(ln) for ln in num_entries):
        return None
    bnn_lines = [ln for ln in filtered_entries if not extract_line_nums(ln) and has_true_num_break(ln)]
    broken_non_num = len(bnn_lines)
    num_sls = {extract_sublabel(ln) for ln in num_entries if extract_sublabel(ln) is not None}
    bnn_sls = {extract_sublabel(ln) for ln in bnn_lines if extract_sublabel(ln) is not None}
    broken_in_other_sublabel = bool(
        broken_non_num > 0
        and bnn_sls
        and len(bnn_sls) == len({extract_sublabel(ln) for ln in bnn_lines})
        and bnn_sls.isdisjoint(num_sls)
    )
    max_bnn = 12 if (has_grain and broken_in_other_sublabel) else (4 if has_grain else 2)
    if broken_non_num > 0:
        if broken_non_num > max_bnn or not (has_cfrac and len(rtoks) >= 2):
            return None

    res = _try_ration_reconcile_core(
        num_entries,
        broken_non_num,
        broken_in_other_sublabel,
        rev_line,
        allow_a2=allow_a2,
        rev_toks_override=rev_toks_override,
        has_grain_override=has_grain,
    )
    if res is not None:
        return res
    dedup = _dedup_inline_grain_subtotals(num_entries)
    if dedup is not None:
        res_d = _try_ration_reconcile_core(
            dedup,
            broken_non_num,
            broken_in_other_sublabel,
            rev_line,
            allow_a2=allow_a2,
            rev_toks_override=rev_toks_override,
            has_grain_override=has_grain,
        )
        if res_d is not None:
            return res_d
        # If deduplication reduced all entries to pure C-grain lines, check exact C sum directly
        if broken_non_num == 0 and has_grain and not has_worker_evidence(dedup):
            dtoks = [x for ln in dedup for x in extract_line_nums(ln)]
            ov_d = eval_sys(dtoks, "C")
            rv_d = eval_sys(rtoks, "C")
            if ov_d is not None and rv_d is not None and ov_d > 0 and ov_d == rv_d and has_carry_or_multi(dtoks, rtoks):
                return rv_d, "deduplicated inline grain C sum"
    return None


def _result(
    balanced: bool,
    nontrivial: bool,
    system: str,
    obv_tot: float,
    rev_tot: float,
    rule_desc: str,
) -> dict:
    return {
        "balanced": balanced,
        "nontrivial": nontrivial,
        "system": system,
        "obverse_total": obv_tot,
        "reverse_total": rev_tot,
        "rule_desc": rule_desc,
    }


def reconcile_tablet(obverse_lines: list[str], reverse_lines: list[str]) -> dict:
    obv_all = [x for ln in obverse_lines for x in extract_line_nums(ln)]
    rev_all = [x for ln in reverse_lines for x in extract_line_nums(ln)]
    if not obv_all or not rev_all:
        return _result(False, False, "none", 0.0, 0.0, "missing numerals")

    rev_has_break = any(has_true_num_break(ln) for ln in reverse_lines)
    obv_has_break = any(
        has_true_num_break(ln) and not is_broken_header_line(ln, idx)
        for idx, ln in enumerate(obverse_lines)
    )
    reset_idxs = find_reset_idxs(reverse_lines)
    reset_idx = reset_idxs[-1] if reset_idxs else None

    # 1. Straight sum across all lines (when numeral-bearing reverse lines have no breaks and no reset)
    if not rev_has_break and reset_idx is None:
        rev_num_lines = [ln for ln in reverse_lines if extract_line_nums(ln)]
        sname, ov = eval_lines_match(obv_all, rev_num_lines, obverse_lines)
        if sname == "E" and (obv_has_break or PRIME_LINE_RE.match(obverse_lines[0])):
            sname, ov = None, None
        if sname == "C" and len(rev_num_lines) >= 2:
            if not has_c_evidence_lines(obv_all + rev_all, obverse_lines + rev_num_lines):
                sname, ov = None, None
        if obv_has_break and len(rev_num_lines) >= 2:
            sname, ov = None, None
        if sname is not None and ov is not None:
            nontrivial = (len(obv_all) >= 2) or (obv_all != rev_all)
            val = float(ov)
            return _result(
                True, nontrivial, sname, val, val, f"single-system {sname} straight sum"
            )

        # 1a-dup. CDLI adjacent repeated-sign stylus typo normalization (e.g. '9(N01)#? 2(N01)# -> 9(N14) 2(N01)')
        if not obv_has_break and len(rev_num_lines) == 1:
            rt_raw = extract_line_nums(rev_num_lines[0])
            if len(rt_raw) >= 3:
                promo_c = {"N01": "N14", "N14": "N45", "N39B": "N01"}
                promo_d = {"N01": "N14", "N14": "N23"}
                for ri_dup in range(len(rt_raw) - 1):
                    c1, s1 = rt_raw[ri_dup]
                    c2, s2 = rt_raw[ri_dup + 1]
                    if s1 != s2:
                        continue
                    for sname_dup, pmap in (("C", promo_c), ("D", promo_d)):
                        if s1 not in pmap:
                            continue
                        if sname_dup == "C" and not has_c_evidence_lines(
                            obv_all + rt_raw, obverse_lines + rev_num_lines
                        ):
                            continue
                        rt_fix = list(rt_raw)
                        rt_fix[ri_dup] = (c1, pmap[s1])
                        if not is_valid_total_line(rt_fix, sname_dup):
                            continue
                        ov_dup = eval_sys(obv_all, sname_dup)
                        rv_dup = eval_sys(rt_fix, sname_dup)
                        if (
                            ov_dup is not None
                            and rv_dup is not None
                            and ov_dup > 0
                            and ov_dup == rv_dup
                            and has_carry_or_multi(obv_all, rt_fix)
                        ):
                            val = float(ov_dup)
                            return _result(
                                True,
                                True,
                                sname_dup,
                                val,
                                val,
                                f"repeated-sign typo normalized {sname_dup} sum",
                            )

    # 1e. Verified contiguous obverse section-subtotal deduplication (sum(all_obv) == 2*rev,
    #     where obverse partitions into >=2 contiguous sections each ending in its exact subtotal)
    if not rev_has_break and not obv_has_break and reset_idx is None:
        obv_num_lns = [ln for ln in obverse_lines if extract_line_nums(ln)]
        rev_num_lns = [ln for ln in reverse_lines if extract_line_nums(ln)]
        if 6 <= len(obv_num_lns) <= 30 and len(rev_num_lns) == 1:
            rt_1e = extract_line_nums(rev_num_lns[0])
            if len(rt_1e) >= 2:
                for sname_1e in ("D", "C", "S", "B"):
                    if not is_valid_total_line(rt_1e, sname_1e):
                        continue
                    if sname_1e == "C" and not has_c_evidence_lines(
                        obv_all + rt_1e, obverse_lines + rev_num_lns
                    ):
                        continue
                    ovals = [eval_sys(extract_line_nums(ln), sname_1e) for ln in obv_num_lns]
                    rv_1e = eval_sys(rt_1e, sname_1e)
                    if rv_1e is None or rv_1e <= 0 or any(v is None for v in ovals):
                        continue
                    if sum(ovals) != 2 * rv_1e:
                        continue
                    # Greedily verify contiguous sections (each >=2 items + 1 subtotal line)
                    pos = 0
                    n_sec = 0
                    sec_ok = True
                    while pos < len(ovals):
                        acc = Fraction(0)
                        found_end = None
                        for j in range(pos, len(ovals) - 1):
                            acc += ovals[j]
                            if j - pos + 1 >= 2 and acc == ovals[j + 1]:
                                found_end = j + 1
                                break
                            if acc > rv_1e:
                                break
                        if found_end is None:
                            sec_ok = False
                            break
                        n_sec += 1
                        pos = found_end + 1
                    if sec_ok and n_sec >= 2:
                        val = float(rv_1e)
                        return _result(
                            True,
                            True,
                            sname_1e,
                            val,
                            val,
                            f"obverse section-subtotal deduplicated {sname_1e} sum (n_sec={n_sec})",
                        )

    # 1b. Double/triple-verified reverse subtotal + grand total, or duplicate reverse confirmation
    check_blocks_1b = (
        [(obverse_lines, [ln for ln in reverse_lines if extract_line_nums(ln) and not has_unknown_num_break(ln)])]
        if reset_idx is None
        else [
            (
                obverse_lines + reverse_lines[:reset_idx],
                [ln for ln in reverse_lines[reset_idx:] if extract_line_nums(ln) and not has_unknown_num_break(ln)],
            )
        ]
    )
    for ent_blk, rev_num_lines in check_blocks_1b:
        blk_toks = [x for ln in ent_blk for x in extract_line_nums(ln)]
        if len(blk_toks) < 2:
            continue
        if len(rev_num_lines) >= 3:
            for gi in (0, len(rev_num_lines) - 1):
                gt = rev_num_lines[gi]
                subs = [ln for j, ln in enumerate(rev_num_lines) if j != gi]
                sname, ov = eval_lines_match(blk_toks, [gt], ent_blk)
                if sname is not None and ov is not None:
                    sub_toks = [x for ln in subs for x in extract_line_nums(ln)]
                    sv = eval_sys(sub_toks, sname)
                    if sv is not None and sv == ov:
                        val = float(ov)
                        return _result(
                            True,
                            True,
                            sname,
                            val,
                            val,
                            f"double-verified reverse grand total ({sname})",
                        )
        elif not rev_has_break and len(rev_num_lines) == 2:
            sname0, ov0 = eval_lines_match(blk_toks, [rev_num_lines[0]], ent_blk)
            sname1, ov1 = eval_lines_match(blk_toks, [rev_num_lines[1]], ent_blk)
            if sname0 is not None and sname0 == sname1 and ov0 is not None and ov0 == ov1:
                val = float(ov0)
                return _result(
                    True,
                    True,
                    sname0,
                    val,
                    val,
                    f"duplicate-verified reverse total ({sname0})",
                )

    # 1c. Proto-Elamite deficit / remainder accounting: ent[0] - sum(ent[1:]) == tot
    #     (e.g. M056~f grain allotment minus expenditure = remaining balance on reverse, with or without reset)
    if not rev_has_break and not obv_has_break and not PRIME_LINE_RE.match(obverse_lines[0]):
        def_blocks = (
            [(obverse_lines, reverse_lines)]
            if reset_idx is None
            else [(obverse_lines + reverse_lines[:reset_idx], reverse_lines[reset_idx:])]
        )
        for ent_blk, tot_blk in def_blocks:
            ent_num_lns = [ln for ln in ent_blk if extract_line_nums(ln)]
            tot_num_lns = [ln for ln in tot_blk if extract_line_nums(ln)]
            if len(ent_num_lns) >= 2 and len(tot_num_lns) == 2:
                t0 = extract_line_nums(ent_num_lns[0])
                rt0 = extract_line_nums(tot_num_lns[0])
                rt1 = extract_line_nums(tot_num_lns[1])
                if len(t0) >= 2:
                    for sname in ("C", "D", "S", "B"):
                        if not (
                            is_valid_total_line(rt0, sname) and is_valid_total_line(rt1, sname)
                        ):
                            continue
                        vals = [eval_sys(extract_line_nums(ln), sname) for ln in ent_num_lns]
                        rv0 = eval_sys(rt0, sname)
                        rv1 = eval_sys(rt1, sname)
                        if (
                            any(v is None for v in vals)
                            or rv0 is None
                            or rv1 is None
                            or rv0 <= 0
                            or rv1 <= 0
                        ):
                            continue
                        rest_sum = sum(vals[1:])
                        if (
                            vals[0] > rest_sum > 0
                            and rv0 + rv1 == vals[0]
                            and rest_sum in (rv0, rv1)
                        ):
                            if sname == "C" and not has_c_evidence_lines(
                                obv_all + rev_all, ent_blk + tot_num_lns
                            ):
                                continue
                            val = float(vals[0])
                            return _result(
                                True,
                                True,
                                sname,
                                val,
                                val,
                                f"double-verified deficit/expenditure balance ({sname})",
                            )
            if len(ent_num_lns) >= 2 and len(tot_num_lns) == 1:
                rt = extract_line_nums(tot_num_lns[0])
                if len(rt) >= 2 or any(s in C_FRAC_SIGNS for _, s in rt):
                    open_idxs = [0]
                    for oi in range(1, len(ent_num_lns)):
                        if "M056" in ent_num_lns[oi]:
                            open_idxs.append(oi)
                    for open_i in open_idxs:
                        t0 = extract_line_nums(ent_num_lns[open_i])
                        if len(t0) < 2 and "M056" not in ent_num_lns[open_i]:
                            continue
                        for sname in ("C", "D", "S", "B"):
                            if not is_valid_total_line(rt, sname):
                                continue
                            vals = [eval_sys(extract_line_nums(ln), sname) for ln in ent_num_lns]
                            rv = eval_sys(rt, sname)
                            if any(v is None for v in vals) or rv is None or rv <= 0:
                                continue
                            rest_sum = sum(v for idx_v, v in enumerate(vals) if idx_v != open_i)
                            if vals[open_i] > rest_sum > 0 and vals[open_i] - rest_sum == rv:
                                if sname == "C" and not has_c_evidence_lines(
                                    obv_all + rev_all, ent_blk + tot_num_lns
                                ):
                                    continue
                                val = float(rv)
                                return _result(
                                    True,
                                    True,
                                    sname,
                                    val,
                                    val,
                                    f"deficit/remainder subtraction ({sname})",
                                )

    # 1d. Inline worker-to-grain converted C-sum (1-3 worker lines immediately followed by M297/M288 ration line)
    c_dedup_blocks = (
        [(obverse_lines, [ln for ln in reverse_lines if extract_line_nums(ln)], False)]
        if reset_idx is None
        else [
            (
                obverse_lines + reverse_lines[:reset_idx],
                [ln for ln in reverse_lines[reset_idx:] if extract_line_nums(ln)],
                False,
            )
        ]
    )
    if reset_idx is None and len(reverse_lines) >= 2:
        for ri in range(1, len(reverse_lines)):
            if extract_line_nums(reverse_lines[ri]) and not has_unknown_num_break(reverse_lines[ri]):
                c_dedup_blocks.append((obverse_lines + reverse_lines[:ri], [reverse_lines[ri]], True))
    for ent_blk, tot_lns, is_rev_cont in c_dedup_blocks:
        if not tot_lns:
            continue
        ent_num = [ln for ln in ent_blk if extract_line_nums(ln)]
        if len(ent_num) < 3:
            continue
        kept_c: list[str] = []
        dropped_w = 0
        idx_c = 0
        def _is_inline_grain_line(ln_g: str) -> bool:
            sg = extract_before_comma_tokens(ln_g)
            tg = extract_line_nums(ln_g)
            return bool(
                (sg and any(token_has_grain(t) for t in sg))
                or (any(s in C_FRAC_SIGNS for _, s in tg) and not has_worker_evidence([ln_g]))
            )

        def _is_inline_worker_line(ln_w: str, g_ln_next: str | None = None) -> bool:
            sg = extract_before_comma_tokens(ln_w)
            tw = extract_line_nums(ln_w)
            if (sg and any(token_has_grain(t) for t in sg)) or any(s in C_FRAC_SIGNS for _, s in tw):
                return False
            if has_worker_evidence([ln_w]):
                return True
            if g_ln_next is not None and has_worker_evidence(ent_num):
                if (
                    extract_line_num(ln_w) is not None
                    and extract_line_num(ln_w) == extract_line_num(g_ln_next)
                    and extract_sublabel(ln_w) is not None
                    and extract_sublabel(g_ln_next) is not None
                    and extract_sublabel(ln_w) != extract_sublabel(g_ln_next)
                ):
                    return True
            return False

        while idx_c < len(ent_num):
            matched_w = 0
            for k_w in (6, 5, 4, 3, 2, 1):
                if idx_c + k_w < len(ent_num):
                    g_ln = ent_num[idx_c + k_w]
                    if not has_unknown_num_break(g_ln) and _is_inline_grain_line(g_ln):
                        if all(_is_inline_worker_line(ent_num[idx_c + j], g_ln if k_w == 1 else None) for j in range(k_w)):
                            dropped_w += k_w
                            kept_c.append(g_ln)
                            idx_c += k_w + 1
                            matched_w = k_w
                            break
            if matched_w:
                continue
            kept_c.append(ent_num[idx_c])
            idx_c += 1
        min_kept = 3 if is_rev_cont else 2
        if (
            dropped_w >= 1
            and len(kept_c) >= min_kept
            and not any(has_unknown_num_break(ln) for ln in kept_c)
        ):
            ktoks = [x for ln in kept_c for x in extract_line_nums(ln)]
            ov_c = eval_sys(ktoks, "C")
            if ov_c is not None and ov_c > 0:
                for rln in tot_lns:
                    if has_unknown_num_break(rln):
                        continue
                    rtoks = extract_line_nums(rln)
                    if not rtoks or not is_valid_total_line(rtoks, "C"):
                        continue
                    has_r_grain = has_rev_grain_marker(rln)
                    has_r_cf = any(s in C_FRAC_SIGNS for _, s in rtoks)
                    if not has_r_grain and not (has_r_cf and len(rtoks) >= 2 and len(kept_c) >= 3):
                        continue
                    if len(rtoks) < 2 and not has_r_cf:
                        continue
                    if len(tot_lns) >= 2 and len(kept_c) < 3:
                        continue
                    rv_c = eval_sys(rtoks, "C")
                    if rv_c is not None and ov_c == rv_c and has_carry_or_multi(ktoks, rtoks):
                        val = float(ov_c)
                        return _result(
                            True,
                            True,
                            "C",
                            val,
                            val,
                            "inline worker-to-grain converted C sum",
                        )

    # 2. Reverse continuation entries followed by line-number reset to 1. (total block)
    if reset_idx is not None:
        tot_lines = [ln for ln in reverse_lines[reset_idx:] if extract_line_nums(ln)]
        ent_lines = obverse_lines + reverse_lines[:reset_idx]
        ent_toks = [x for ln in ent_lines for x in extract_line_nums(ln)]
        tot_has_break = any(has_true_num_break(ln) for ln in reverse_lines[reset_idx:])
        if tot_lines and len(ent_toks) >= 2:
            if not tot_has_break:
                sname, ov = eval_lines_match(ent_toks, tot_lines, ent_lines)
                tot_toks_2 = [x for ln in tot_lines for x in extract_line_nums(ln)]
                if (
                    sname is not None
                    and ov is not None
                    and (
                        not obv_has_break
                        or (len(tot_toks_2) >= 2 and has_carry_or_multi(ent_toks, tot_toks_2))
                    )
                ):
                    val = float(ov)
                    return _result(
                        True, True, sname, val, val, f"reverse-continuation + reset {sname} sum"
                    )
            else:
                # Allow broken total line ONLY if entries are completely intact with strong carry
                ent_intact = (
                    not any(has_true_num_break(ln) for ln in ent_lines)
                    and not PRIME_LINE_RE.match(obverse_lines[0])
                    and len(ent_toks) >= 3
                )
                tot_toks = [x for ln in tot_lines for x in extract_line_nums(ln)]
                if ent_intact and len(tot_toks) >= 2:
                    sname, ov = eval_lines_match(ent_toks, tot_lines, ent_lines)
                    if (
                        sname is not None
                        and ov is not None
                        and (ov >= 5 or _has_c_frac_carry(sname, ent_toks, tot_toks))
                        and has_carry_or_multi(ent_toks, tot_toks)
                    ):
                        val = float(ov)
                        return _result(
                            True,
                            True,
                            sname,
                            val,
                            val,
                            f"intact reverse-continuation + reset {sname} sum",
                        )
                if ent_intact and len(tot_lines) >= 2:
                    for tln in tot_lines:
                        if has_unknown_num_break(tln):
                            continue
                        ttoks = extract_line_nums(tln)
                        if len(ttoks) < 2:
                            continue
                        sname, ov = eval_lines_match(ent_toks, [tln], ent_lines)
                        if (
                            sname is not None
                            and ov is not None
                            and (ov >= 5 or _has_c_frac_carry(sname, ent_toks, ttoks))
                            and has_carry_or_multi(ent_toks, ttoks)
                        ):
                            if sname == "C" and not has_c_evidence_lines(
                                ent_toks + ttoks, ent_lines + [tln]
                            ):
                                continue
                            val = float(ov)
                            return _result(
                                True,
                                True,
                                sname,
                                val,
                                val,
                                f"intact reverse-continuation + reset per-line {sname} sum",
                            )
        # 2b. Reset total block equals obverse alone (when rev[:reset_idx] are subtotals, not continuation)
        if tot_lines and not tot_has_break and len(obv_all) >= 2:
            tot_toks = [x for ln in tot_lines for x in extract_line_nums(ln)]
            if not obv_has_break or len(tot_toks) >= 2:
                sname, ov = eval_lines_match(obv_all, tot_lines, obverse_lines)
                if sname is not None and ov is not None and has_carry_or_multi(obv_all, tot_toks):
                    if sname != "C" or has_c_evidence_lines(obv_all + tot_toks, obverse_lines + tot_lines):
                        val = float(ov)
                        return _result(
                            True, True, sname, val, val, f"reset grand-total {sname} sum"
                        )

    # 3. Sub-label partitioned reconciliation (.a., .b., .A., .B., including rev continuation & rations)
    ent_lines_sl = (
        obverse_lines + reverse_lines[:reset_idx] if reset_idx is not None else obverse_lines
    )
    tot_lines_sl = reverse_lines[reset_idx:] if reset_idx is not None else reverse_lines
    all_obv_sublabels = {
        extract_sublabel(oln) for oln in ent_lines_sl if extract_sublabel(oln) is not None
    }
    obv_sub_groups: dict[str, list[int]] = {}
    for oi, oln in enumerate(ent_lines_sl):
        sl = extract_sublabel(oln)
        if sl is not None and extract_line_nums(oln):
            obv_sub_groups.setdefault(sl, []).append(oi)
    if len(all_obv_sublabels) >= 2:
        rev_sub_groups: dict[str, list[str]] = {}
        for rln in tot_lines_sl:
            rsl = extract_sublabel(rln)
            if rsl is not None and extract_line_nums(rln):
                rev_sub_groups.setdefault(rsl, []).append(rln)
        matched_sl = []
        used_sls: set[str] = set()
        for sl, rlines in rev_sub_groups.items():
            if sl in obv_sub_groups and len(obv_sub_groups[sl]) >= 2:
                if any(has_unknown_num_break(l) for l in rlines):
                    continue
                sub_lines = [ent_lines_sl[oi] for oi in obv_sub_groups[sl]]
                sub_toks = [x for ln in sub_lines for x in extract_line_nums(ln)]
                sname, ov = eval_lines_match(sub_toks, rlines, sub_lines)
                if sname is not None and ov is not None:
                    matched_sl.append((sl, sname, ov))
                    used_sls.add(sl)
        for rln in tot_lines_sl:
            rtoks = extract_line_nums(rln)
            if not rtoks or has_unknown_num_break(rln):
                continue
            rsl = extract_sublabel(rln)
            if rsl is not None and rsl in used_sls:
                continue
            rsigns = {base_m(s) for s in extract_before_comma_tokens(rln)}
            for sl, oidxs in obv_sub_groups.items():
                if sl in used_sls or len(oidxs) < 2:
                    continue
                sub_lines = [ent_lines_sl[oi] for oi in oidxs]
                osigns = {
                    base_m(s) for ln in sub_lines for s in extract_before_comma_tokens(ln)
                }
                sub_toks = [x for ln in sub_lines for x in extract_line_nums(ln)]
                sign_linked = (
                    (rsl == sl)
                    or bool((rsigns - GENERIC_ANCHORS) & (osigns - GENERIC_ANCHORS))
                    or (bool(rsigns & GRAIN_SIGNS) and bool(osigns & GRAIN_SIGNS))
                    or (
                        any(s in C_FRAC_SIGNS for _, s in sub_toks)
                        and (
                            any(s in C_FRAC_SIGNS for _, s in rtoks)
                            or bool(rsigns & GRAIN_SIGNS)
                        )
                    )
                )
                broken_rev_sign_ok = (
                    ((not rsigns) or rsigns.issubset(GENERIC_ANCHORS))
                    and len(sub_lines) >= 3
                    and len(rtoks) >= 2
                    and has_carry_or_multi(sub_toks, rtoks)
                )
                if sign_linked or broken_rev_sign_ok:
                    sname, ov = eval_lines_match(sub_toks, [rln], sub_lines)
                    if sname is not None and ov is not None and (
                        rsl == sl or has_carry_or_multi(sub_toks, rtoks)
                    ):
                        matched_sl.append((sl, sname, ov))
                        used_sls.add(sl)
                        break
                rat = _try_ration_reconcile(sub_lines, rln)
                if rat is not None:
                    rv_c, _ = rat
                    matched_sl.append((sl, "D->C", rv_c))
                    used_sls.add(sl)
                    break
        if matched_sl:
            tot = float(sum(m[2] for m in matched_sl))
            syss = "+".join(sorted({m[1] for m in matched_sl}))
            return _result(
                True,
                True,
                syss,
                tot,
                tot,
                f"sub-label grouped reconciliation ({len(matched_sl)} groups)",
            )
        # Multi-sublabel non-header/non-broken aggregation: exclude a broken/header sublabel and sum remaining intact lines
        cand_excl_sls = ["a"] if "a" in all_obv_sublabels else []
        for sl_c in sorted(all_obv_sublabels):
            if sl_c not in cand_excl_sls and any(
                extract_sublabel(oln) == sl_c and has_true_num_break(oln) for oln in ent_lines_sl
            ):
                cand_excl_sls.append(sl_c)
        for excl_sl in cand_excl_sls:
            sl_has_brk = any(
                extract_sublabel(oln) == excl_sl and has_true_num_break(oln) for oln in ent_lines_sl
            )
            non_sl_all = [
                oln for oln in ent_lines_sl if extract_sublabel(oln) != excl_sl
            ]
            non_sl_lines = [oln for oln in non_sl_all if extract_line_nums(oln)]
            has_unsublabeled = any(
                extract_sublabel(oln) is None and extract_line_nums(oln) for oln in ent_lines_sl
            )
            if (len(all_obv_sublabels) >= 3 or sl_has_brk or has_unsublabeled) and len(non_sl_lines) >= 2:
                for rln in tot_lines_sl:
                    rtoks = extract_line_nums(rln)
                    if not rtoks or has_unknown_num_break(rln):
                        continue
                    rat = _try_ration_reconcile(non_sl_all, rln)
                    if rat is not None:
                        rv_c, desc = rat
                        val = float(rv_c)
                        return _result(True, True, "D->C", val, val, f"sub-label non-header {desc}")
                if not any(has_unknown_num_break(ln) for ln in non_sl_lines):
                    non_sl_toks = [x for ln in non_sl_lines for x in extract_line_nums(ln)]
                    for rln in tot_lines_sl:
                        rtoks = extract_line_nums(rln)
                        if not rtoks or has_unknown_num_break(rln):
                            continue
                        rat = _try_ration_reconcile(non_sl_lines, rln)
                        if rat is not None:
                            rv_c, desc = rat
                            val = float(rv_c)
                            return _result(True, True, "D->C", val, val, f"sub-label non-header {desc}")
                        if len(non_sl_lines) >= 3:
                            sname, ov = eval_lines_match(non_sl_toks, [rln], non_sl_lines)
                            if (
                                sname is not None
                                and ov is not None
                                and len(rtoks) >= 2
                                and has_carry_or_multi(non_sl_toks, rtoks)
                            ):
                                if sname == "C" and not has_c_evidence_lines(
                                    obv_all + rev_all, obverse_lines + reverse_lines
                                ):
                                    continue
                                val = float(ov)
                                return _result(
                                    True,
                                    True,
                                    sname,
                                    val,
                                    val,
                                    f"sub-label non-header sum ({sname})",
                                )
        # Intact-sublabel union: when >=3 sublabels and >=2 have breaks, union all completely intact sublabels
        if len(all_obv_sublabels) >= 3:
            intact_sls = [
                sl_c
                for sl_c in sorted(all_obv_sublabels)
                if sl_c in obv_sub_groups
                and not any(
                    extract_sublabel(oln) == sl_c and has_true_num_break(oln)
                    for oln in ent_lines_sl
                )
            ]
            if 2 <= len(intact_sls) <= len(all_obv_sublabels) - 2:
                intact_sl_lines = [
                    oln
                    for oln in ent_lines_sl
                    if extract_sublabel(oln) in intact_sls and extract_line_nums(oln)
                ]
                if len(intact_sl_lines) >= 3:
                    intact_sl_toks = [x for ln in intact_sl_lines for x in extract_line_nums(ln)]
                    for rln in tot_lines_sl:
                        rtoks = extract_line_nums(rln)
                        if not rtoks or has_unknown_num_break(rln):
                            continue
                        rat = _try_ration_reconcile(intact_sl_lines, rln)
                        if rat is not None:
                            rv_c, desc = rat
                            val = float(rv_c)
                            return _result(True, True, "D->C", val, val, f"intact-sublabel union {desc}")
                        sname, ov = eval_lines_match(intact_sl_toks, [rln], intact_sl_lines)
                        if (
                            sname is not None
                            and ov is not None
                            and len(rtoks) >= 2
                            and (ov >= 5 or _has_c_frac_carry(sname, intact_sl_toks, rtoks))
                            and has_carry_or_multi(intact_sl_toks, rtoks)
                        ):
                            if sname == "C" and not has_c_evidence_lines(
                                obv_all + rev_all, obverse_lines + reverse_lines
                            ):
                                continue
                            val = float(ov)
                            return _result(
                                True,
                                True,
                                sname,
                                val,
                                val,
                                f"intact-sublabel union sum ({sname})",
                            )

    # 4. Commodity-grouped reverse lines (exact trailing sign, base M-sign, and unified M288/M297 grain)
    comm_splits = (
        [(obverse_lines + reverse_lines[:reset_idx], reverse_lines[reset_idx:]), (obverse_lines, reverse_lines)]
        if reset_idx is not None
        else [(obverse_lines, reverse_lines)]
    )
    for ent_lines_comm, tot_lines_comm in comm_splits:
        matched_rev = []
        for rln in tot_lines_comm:
            rtoks = extract_line_nums(rln)
            if not rtoks or has_unknown_num_break(rln):
                continue
            rsigns = extract_before_comma_tokens(rln)
            if not rsigns:
                continue
            modes = ["exact_last", "base_last"]
            if has_rev_grain_marker(rln):
                modes.append("grain_unified")
            else:
                if base_m(rsigns[-1]) not in GENERIC_ANCHORS:
                    modes.append("compound_last")
                    modes.append("unbracketed_last")
                    modes.append("any_token")
                else:
                    non_gen_r = [base_m(s) for s in rsigns if base_m(s) not in GENERIC_ANCHORS]
                    if non_gen_r:
                        modes.append("nongeneric_last")
            for mode in modes:
                if mode == "grain_unified":
                    key = "GRAIN"
                elif mode == "exact_last":
                    key = rsigns[-1]
                elif mode == "nongeneric_last":
                    key = [base_m(s) for s in rsigns if base_m(s) not in GENERIC_ANCHORS][-1]
                else:
                    key = base_m(rsigns[-1])
                sub_lines = []
                for ln in ent_lines_comm:
                    if not extract_line_nums(ln):
                        continue
                    osigns = (
                        extract_before_comma_tokens_unbracketed(ln)
                        if mode == "unbracketed_last"
                        else extract_before_comma_tokens(ln)
                    )
                    if not osigns:
                        continue
                    if mode == "exact_last" and osigns[-1] == key:
                        sub_lines.append(ln)
                    elif mode in ("base_last", "unbracketed_last", "nongeneric_last") and base_m(osigns[-1]) == key:
                        sub_lines.append(ln)
                    elif mode == "grain_unified" and any(token_has_grain(t) for t in osigns):
                        sub_lines.append(ln)
                    elif mode == "any_token" and any(base_m(t) == key for t in osigns):
                        sub_lines.append(ln)
                    elif mode == "compound_last":
                        last_o = osigns[-1]
                        if base_m(last_o) == key or (
                            last_o.startswith("|") and last_o.endswith("|") and key in last_o
                        ):
                            sub_lines.append(ln)
                min_sub = 3 if mode in ("compound_last", "unbracketed_last", "any_token", "nongeneric_last") else 2
                if len(sub_lines) >= min_sub:
                    sub_toks = [x for ln in sub_lines for x in extract_line_nums(ln)]
                    sname, ov = eval_lines_match(sub_toks, [rln], sub_lines)
                    if sname is not None and ov is not None:
                        if mode in ("compound_last", "unbracketed_last", "any_token", "nongeneric_last") and (
                            not has_carry_or_multi(sub_toks, rtoks)
                            or (mode in ("any_token", "nongeneric_last") and len(rtoks) < 2)
                            or (
                                sname == "C"
                                and not has_c_evidence_lines(
                                    obv_all + rev_all, obverse_lines + reverse_lines
                                )
                            )
                        ):
                            continue
                        matched_rev.append(
                            (
                                key,
                                sname,
                                ov,
                                len(sub_lines),
                                has_carry_or_multi(sub_toks, rtoks),
                                _has_c_frac_carry(sname, sub_toks, rtoks),
                                len(rtoks),
                            )
                        )
                        break
        if len(matched_rev) >= 2:
            tot = float(sum(m[2] for m in matched_rev))
            syss = "+".join(sorted({m[1] for m in matched_rev}))
            return _result(
                True,
                True,
                syss,
                tot,
                tot,
                f"commodity-grouped multi-line ({len(matched_rev)} groups)",
            )
        if len(matched_rev) == 1:
            key, sname, ov, cnt, hc, is_cf, n_rtoks = matched_rev[0]
            if (
                (cnt >= 3 and (ov >= 5 or (is_cf and hc)))
                or (len(tot_lines_comm) >= 2 and cnt >= 2 and hc and key not in GENERIC_ANCHORS)
                or (
                    cnt == 2
                    and hc
                    and n_rtoks >= 2
                    and key not in GENERIC_ANCHORS
                    and (ov >= 10 or (sname == "C" and ov >= 7) or is_cf)
                )
            ):
                val = float(ov)
                return _result(
                    True, True, sname, val, val, f"commodity-grouped match ({key}, n={cnt})"
                )

    ent_lines_comm, tot_lines_comm = comm_splits[0]

    # 4b. Reverse-continuation commodity total WITHOUT explicit 1. reset (obv + rev[:ri] -> rev[ri])
    if reset_idx is None and len(reverse_lines) >= 2:
        for ri in range(1, len(reverse_lines)):
            rln = reverse_lines[ri]
            rtoks = extract_line_nums(rln)
            if not rtoks or has_unknown_num_break(rln):
                continue
            rsigns = extract_before_comma_tokens(rln)
            if not rsigns:
                continue
            key = base_m(rsigns[-1])
            if key in GENERIC_ANCHORS:
                continue
            match_keys = GRAIN_SIGNS if key in GRAIN_SIGNS else {key}
            sub_obv = [
                ln
                for ln in obverse_lines
                if extract_line_nums(ln)
                and extract_before_comma_tokens(ln)
                and (
                    any(token_has_grain(t) for t in extract_before_comma_tokens(ln))
                    if key in GRAIN_SIGNS
                    else base_m(extract_before_comma_tokens(ln)[-1]) in match_keys
                )
            ]
            sub_rev = [
                ln
                for ln in reverse_lines[:ri]
                if extract_line_nums(ln)
                and extract_before_comma_tokens(ln)
                and (
                    any(token_has_grain(t) for t in extract_before_comma_tokens(ln))
                    if key in GRAIN_SIGNS
                    else base_m(extract_before_comma_tokens(ln)[-1]) in match_keys
                )
            ]
            if len(sub_obv) >= 1 and len(sub_rev) >= 1 and len(sub_obv) + len(sub_rev) >= 3:
                sub = sub_obv + sub_rev
                sub_toks = [x for ln in sub for x in extract_line_nums(ln)]
                sname, ov = eval_lines_match(sub_toks, [rln], sub)
                if (
                    sname is not None
                    and ov is not None
                    and (ov >= 5 or _has_c_frac_carry(sname, sub_toks, rtoks))
                    and has_carry_or_multi(sub_toks, rtoks)
                ):
                    if sname == "C" and not has_c_evidence_lines(
                        obv_all + rev_all, obverse_lines + reverse_lines
                    ):
                        continue
                    val = float(ov)
                    return _result(
                        True,
                        True,
                        sname,
                        val,
                        val,
                        f"reverse-continuation commodity match ({key}, n={len(sub)})",
                    )

    # 4c. Complementary 2-commodity partition: another rev line tags commodity B (>=2 obv lines),
    #     and the intact untagged/non-B complement (>=3 obv lines) sums to an intact rev line
    if len(tot_lines_comm) >= 2:
        for ri, rln in enumerate(tot_lines_comm):
            rtoks = extract_line_nums(rln)
            if not rtoks or has_unknown_num_break(rln):
                continue
            r_own_signs = {base_m(s) for s in extract_before_comma_tokens(rln)} - GENERIC_ANCHORS
            other_keys = set()
            for rj, rln2 in enumerate(tot_lines_comm):
                if rj == ri:
                    continue
                sg2 = extract_before_comma_tokens(rln2)
                if sg2:
                    k2 = base_m(sg2[-1])
                    if k2 not in GENERIC_ANCHORS:
                        other_keys.add(k2)
            for excl_keys_set in (
                [{k} for k in sorted(other_keys)]
                + ([set(other_keys)] if len(other_keys) >= 2 else [])
            ):
                if excl_keys_set & r_own_signs:
                    continue
                excl_has_grain = bool(excl_keys_set & GRAIN_SIGNS)
                if excl_has_grain and (r_own_signs & GRAIN_SIGNS):
                    continue
                r_has_cfrac = any(s in C_FRAC_SIGNS for _, s in rtoks)
                excl_is_c_channel = (
                    len(excl_keys_set) == 1
                    and (not r_has_cfrac)
                    and not (r_own_signs & GRAIN_SIGNS)
                    and any(
                        any(base_m(s) in excl_keys_set for s in extract_before_comma_tokens(ln))
                        and any(s in C_FRAC_SIGNS for _, s in extract_line_nums(ln))
                        for ln in ent_lines_comm + tot_lines_comm
                    )
                )
                sub_comp = []
                excl_lns = []
                n_excl = 0
                comp_has_break = False
                for ln in ent_lines_comm:
                    osg = extract_before_comma_tokens(ln)
                    ltoks = extract_line_nums(ln)
                    is_excl = bool(
                        (
                            osg
                            and (
                                (excl_has_grain and any(token_has_grain(t) for t in osg))
                                or (base_m(osg[-1]) in excl_keys_set)
                            )
                        )
                        or (excl_is_c_channel and any(s in C_FRAC_SIGNS for _, s in ltoks))
                    )
                    if is_excl:
                        if ltoks or has_true_num_break(ln):
                            n_excl += 1
                            if ltoks:
                                excl_lns.append(ln)
                    elif has_true_num_break(ln):
                        comp_has_break = True
                        break
                    elif ltoks:
                        sub_comp.append(ln)
                if comp_has_break:
                    continue
                # Allow 1-to-1 reverse-verified single excluded commodity line
                single_verified = False
                if n_excl == 1 and len(excl_keys_set) == 1 and len(excl_lns) == 1 and not has_unknown_num_break(excl_lns[0]):
                    ek = next(iter(excl_keys_set))
                    et = extract_line_nums(excl_lns[0])
                    for rj, rln2 in enumerate(tot_lines_comm):
                        if rj == ri or has_unknown_num_break(rln2):
                            continue
                        sg2 = extract_before_comma_tokens(rln2)
                        if sg2 and base_m(sg2[-1]) == ek:
                            sn2, ov2 = eval_lines_match(et, [rln2], [excl_lns[0]])
                            if sn2 is not None and ov2 is not None:
                                single_verified = True
                                break
                if (n_excl >= 2 or single_verified) and len(sub_comp) >= 3:
                    excl_label = "+".join(sorted(excl_keys_set))
                    if (
                        not excl_has_grain
                        and not (excl_keys_set & WORKER_SIGNS)
                        and not any(EMB_RATE_RE.search(ek) for ek in excl_keys_set)
                        and (has_rev_grain_marker(rln) or r_has_cfrac)
                    ):
                        rat_c = _try_ration_reconcile(sub_comp, rln)
                        if rat_c is not None:
                            rv_c, desc = rat_c
                            val = float(rv_c)
                            return _result(
                                True,
                                True,
                                "D->C",
                                val,
                                val,
                                f"complementary ration partition (excl {excl_label}): {desc}",
                            )
                    if r_own_signs:
                        comp_signs = {
                            base_m(s) for ln in sub_comp for s in extract_before_comma_tokens(ln)
                        }
                        grain_link = bool(r_own_signs & GRAIN_SIGNS) and bool(
                            comp_signs & GRAIN_SIGNS
                        )
                        if not ((r_own_signs & comp_signs) or grain_link):
                            continue
                    sub_toks = [x for ln in sub_comp for x in extract_line_nums(ln)]
                    sname, ov = eval_lines_match(sub_toks, [rln], sub_comp)
                    if (
                        sname is not None
                        and ov is not None
                        and (ov >= 5 or _has_c_frac_carry(sname, sub_toks, rtoks))
                        and has_carry_or_multi(sub_toks, rtoks)
                    ):
                        if sname == "C" and not has_c_evidence_lines(
                            obv_all + rev_all, obverse_lines + reverse_lines
                        ):
                            continue
                        val = float(ov)
                        return _result(
                            True,
                            True,
                            sname,
                            val,
                            val,
                            f"complementary commodity partition (excl {excl_label}, n={len(sub_comp)})",
                        )

    # 5. Contiguous section block anchored by non-generic reverse header/commodity signs (exact & base)
    for rln in reverse_lines:
        rtoks = extract_line_nums(rln)
        if not rtoks or has_unknown_num_break(rln):
            continue
        rsigns = extract_before_comma_tokens(rln)
        if not rsigns:
            continue
        if len(rsigns) == 1 and base_m(rsigns[0]) in GENERIC_ANCHORS:
            continue
        for use_base in (False, True):
            if not use_base:
                r_set = set(rsigns)
                anchors = [
                    oi
                    for oi, oln in enumerate(obverse_lines)
                    if r_set.issubset(set(extract_before_comma_tokens(oln)))
                ]
                other_rev_signs = {
                    s
                    for rl2 in reverse_lines
                    if rl2 != rln
                    for s in extract_before_comma_tokens(rl2)
                }
                min_span = 3
            else:
                r_set = {base_m(s) for s in rsigns} - GENERIC_ANCHORS
                if not r_set:
                    continue
                anchors = [
                    oi
                    for oi, oln in enumerate(obverse_lines)
                    if r_set.issubset({base_m(s) for s in extract_before_comma_tokens(oln)})
                ]
                other_rev_signs = {
                    base_m(s)
                    for rl2 in reverse_lines
                    if rl2 != rln
                    for s in extract_before_comma_tokens(rl2)
                } - GENERIC_ANCHORS
                min_span = 4
            if len(anchors) == 1:
                start = anchors[0]
                for end in range(start + min_span, len(obverse_lines) + 1):
                    sub_lines = obverse_lines[start:end]
                    sub_toks = [x for ln in sub_lines for x in extract_line_nums(ln)]
                    if len(sub_toks) < 3:
                        continue
                    sname, ov = eval_lines_match(sub_toks, [rln], sub_lines)
                    if (
                        sname is not None
                        and ov is not None
                        and (ov >= 2 or _has_c_frac_carry(sname, sub_toks, rtoks))
                        and has_carry_or_multi(sub_toks, rtoks)
                    ):
                        if sname == "C" and not has_c_evidence_lines(
                            obv_all + rev_all, obverse_lines + reverse_lines
                        ):
                            continue
                        if end == len(obverse_lines):
                            val = float(ov)
                            return _result(
                                True, True, sname, val, val, f"anchored section sum ({sname})"
                            )
                        next_signs = (
                            {base_m(s) for s in extract_before_comma_tokens(obverse_lines[end])}
                            if use_base
                            else set(extract_before_comma_tokens(obverse_lines[end]))
                        )
                        if next_signs & other_rev_signs:
                            val = float(ov)
                            return _result(
                                True,
                                True,
                                sname,
                                val,
                                val,
                                f"anchored section-boundary sum ({sname})",
                            )

    # 6. @b subsystem & plain-channel reconciliation + embedded-rate ration multiplication (|...+1(Nxx)|)
    atb_splits = (
        [(obverse_lines + reverse_lines[:reset_idx], reverse_lines[reset_idx:]), (obverse_lines, reverse_lines)]
        if reset_idx is not None
        else [(obverse_lines, reverse_lines)]
    )
    for ent_atb_lns, tot_atb_lns in atb_splits:
        ob_plain, ob_atb = split_atb(ent_atb_lns)
        rb_plain, rb_atb = split_atb(tot_atb_lns)
        rev_atb_has_break = any(has_unknown_num_break(ln) for ln in tot_atb_lns if "@b" in ln)
        if not rev_atb_has_break:
            if len(ob_atb) >= 2 and rb_atb:
                for sname in ("C", "D", "S", "B"):
                    if not is_valid_total_line(rb_atb, sname):
                        continue
                    ovb = eval_sys(ob_atb, sname)
                    rvb = eval_sys(rb_atb, sname)
                    if ovb is not None and rvb is not None and ovb > 0 and ovb == rvb and has_carry_or_multi(
                        ob_atb, rb_atb
                    ):
                        val = float(ovb)
                        return _result(
                            True, True, f"{sname}@b", val, val, f"@b subsystem {sname} sum"
                        )
        elif len(ob_atb) >= 3:
            # Per-line intact @b reverse match when another @b reverse line is broken
            for rln in tot_atb_lns:
                if has_unknown_num_break(rln) or "@b" not in rln:
                    continue
                _, rln_atb = split_atb([rln])
                if len(rln_atb) >= 2 or any(s in C_FRAC_SIGNS for _, s in rln_atb):
                    for sname in ("C", "D", "S", "B"):
                        if not is_valid_total_line(rln_atb, sname):
                            continue
                        ovb = eval_sys(ob_atb, sname)
                        rvb = eval_sys(rln_atb, sname)
                        if (
                            ovb is not None
                            and rvb is not None
                            and ovb > 0
                            and ovb == rvb
                            and (ovb >= 5 or _has_c_frac_carry(sname, ob_atb, rln_atb))
                            and has_carry_or_multi(ob_atb, rln_atb)
                        ):
                            val = float(ovb)
                            return _result(
                                True, True, f"{sname}@b", val, val, f"@b subsystem {sname} per-line sum"
                            )
        # Dual-channel plain sum when tablet mixes plain and @b numerals
        if (ob_atb or rb_atb) and len(ob_plain) >= 2 and rb_plain:
            rev_plain_has_break = any(
                has_unknown_num_break(ln)
                for ln in tot_atb_lns
                if any("@b" not in r for _, r in extract_line_nums_raw(ln))
            )
            if not rev_plain_has_break:
                for sname in ("C", "D", "S", "B"):
                    if not is_valid_total_line(rb_plain, sname):
                        continue
                    ovp = eval_sys(ob_plain, sname)
                    rvp = eval_sys(rb_plain, sname)
                    if (
                        ovp is not None
                        and rvp is not None
                        and ovp > 0
                        and ovp == rvp
                        and (ovp >= 5 or _has_c_frac_carry(sname, ob_plain, rb_plain))
                        and has_carry_or_multi(ob_plain, rb_plain)
                    ):
                        if sname == "C" and not has_c_evidence_lines(
                            ob_plain + rb_plain, ent_atb_lns + tot_atb_lns
                        ):
                            continue
                        val = float(ovp)
                        return _result(
                            True,
                            True,
                            sname,
                            val,
                            val,
                            f"plain-channel {sname} sum on @b-mixed tablet",
                        )
            elif len(ob_plain) >= 3:
                for rln in tot_atb_lns:
                    if has_unknown_num_break(rln):
                        continue
                    rln_plain, _ = split_atb([rln])
                    if len(rln_plain) >= 2 or any(s in C_FRAC_SIGNS for _, s in rln_plain):
                        for sname in ("C", "D", "S", "B"):
                            if not is_valid_total_line(rln_plain, sname):
                                continue
                            ovp = eval_sys(ob_plain, sname)
                            rvp = eval_sys(rln_plain, sname)
                            if (
                                ovp is not None
                                and rvp is not None
                                and ovp > 0
                                and ovp == rvp
                                and (ovp >= 5 or _has_c_frac_carry(sname, ob_plain, rln_plain))
                                and has_carry_or_multi(ob_plain, rln_plain)
                            ):
                                if sname == "C" and not has_c_evidence_lines(
                                    ob_plain + rln_plain, ent_atb_lns + [rln]
                                ):
                                    continue
                                val = float(ovp)
                                return _result(
                                    True,
                                    True,
                                    sname,
                                    val,
                                    val,
                                    f"plain-channel {sname} per-line sum on @b-mixed tablet",
                                )
    ob_plain, ob_atb = split_atb(obverse_lines)
    rb_plain, rb_atb = split_atb(reverse_lines)
    rev_atb_has_break = any(has_unknown_num_break(ln) for ln in reverse_lines if "@b" in ln)
    if not rev_atb_has_break:
        for mode in ("atb_only", "all"):
            if mode == "all" and rev_has_break:
                continue
            tot = Fraction(0)
            n_used = 0
            ok = True
            for ln in obverse_lines:
                toks_raw = extract_line_nums_raw(ln)
                if not toks_raw:
                    continue
                if mode == "atb_only" and not all("@b" in r for _, r in toks_raw):
                    continue
                toks = [(c, norm_sign(r)) for c, r in toks_raw]
                em = EMB_RATE_RE.search(ln)
                if em:
                    rc, rs = int(em.group(1)), norm_sign(em.group(2))
                    em_norm = base_m(em.group(0))
                    if rs in C_FRAC_SIGNS:
                        rate = rc * SYSTEMS["C"][rs]
                    elif em_norm in ("|M036+1(N14)|", "|M351+1(N14)|"):
                        rate = Fraction(1, 30)
                    elif em_norm == "|M260+1(N14)|":
                        rate = Fraction(1, 10)
                    else:
                        rate = None
                    cnt_val = eval_sys(toks, "D")
                    if cnt_val is None:
                        cnt_val = eval_sys(toks, "B")
                    if rate is not None and cnt_val is not None:
                        tot += cnt_val * rate
                        n_used += 1
                        continue
                if any(s in C_FRAC_SIGNS for _, s in toks):
                    v = eval_sys(toks, "C")
                    if v is not None:
                        tot += v
                        n_used += 1
                        continue
                ok = False
                break
            if ok and n_used >= 2 and tot > 0:
                rt = rb_atb if mode == "atb_only" else rev_all
                if rt and is_valid_total_line(rt, "C"):
                    rv = eval_sys(rt, "C")
                    if rv is not None and rv == tot:
                        val = float(tot)
                        return _result(
                            True,
                            True,
                            "C",
                            val,
                            val,
                            f"embedded-rate ration multiplication ({mode})",
                        )
                if mode == "atb_only" and not any(
                    has_unknown_num_break(ln) for ln in obverse_lines if "@b" in ln
                ):
                    for rln in reverse_lines:
                        if has_unknown_num_break(rln) or not (
                            "M288" in rln or "M297" in rln
                        ):
                            continue
                        rt_g = extract_line_nums(rln)
                        if (
                            rt_g
                            and any(s in C_FRAC_SIGNS for _, s in rt_g)
                            and is_valid_total_line(rt_g, "C")
                            and eval_sys(rt_g, "C") == tot
                        ):
                            val = float(tot)
                            return _result(
                                True,
                                True,
                                "C",
                                val,
                                val,
                                "embedded-rate @b ration matching grain reverse",
                            )

    # 7. Mixed-system tablet: C-fraction (+ grain M288/M297) lines summing to intact C-fraction reverse total
    c_splits = [(obverse_lines, reverse_lines)]
    if reset_idx is not None:
        c_splits.append((obverse_lines + reverse_lines[:reset_idx], reverse_lines[reset_idx:]))
    for ent_lines_c, tot_lines_c in c_splits:
        ent_num_lines_c = [oln for oln in ent_lines_c if extract_line_nums(oln)]
        c_only_lines = [
            oln
            for oln in ent_num_lines_c
            if any(s in C_FRAC_SIGNS for _, s in extract_line_nums(oln))
        ]
        c_grain_lines = [
            oln
            for oln in ent_num_lines_c
            if any(s in C_FRAC_SIGNS or s == "N45" for _, s in extract_line_nums(oln))
            or any(token_has_grain(t) for t in extract_before_comma_tokens(oln))
        ]
        for cname, c_lines in (("cfrac", c_only_lines), ("cfrac+grain", c_grain_lines)):
            if cname == "cfrac+grain" and len(c_lines) == len(c_only_lines):
                continue
            if 2 <= len(c_lines) < len(ent_num_lines_c):
                if cname == "cfrac+grain" and any(has_unknown_num_break(oln) for oln in c_lines):
                    continue
                c_toks = [x for oln in c_lines for x in extract_line_nums(oln)]
                ov = eval_sys(c_toks, "C")
                if ov is not None and ov > 0:
                    for rln in tot_lines_c:
                        if has_unknown_num_break(rln):
                            continue
                        rtoks = extract_line_nums(rln)
                        if not rtoks or not is_valid_total_line(rtoks, "C"):
                            continue
                        has_r_cf = any(s in C_FRAC_SIGNS for _, s in rtoks)
                        has_r_grain = has_rev_grain_marker(rln)
                        c_carry_diff = (
                            has_r_grain
                            and len(c_lines) >= 3
                            and len(rtoks) >= 2
                            and eval_sys(c_toks, "D") != eval_sys(rtoks, "D")
                        )
                        int_carry_ok = (
                            (not has_r_cf)
                            and ov.denominator == 1
                            and not any(has_unknown_num_break(oln) for oln in c_lines)
                            and (
                                (
                                    len(c_only_lines) >= 2
                                    and (
                                        has_r_grain
                                        or (
                                            len(tot_lines_c) == 1
                                            and not rev_has_break
                                            and (ov >= 2 or len(rtoks) >= 2)
                                        )
                                    )
                                )
                                or c_carry_diff
                            )
                        )
                        if has_r_cf or int_carry_ok:
                            rv = eval_sys(rtoks, "C")
                            if rv == ov:
                                if len(tot_lines_c) == 1 and not rev_has_break:
                                    val = float(ov)
                                    return _result(
                                        True,
                                        True,
                                        "C",
                                        val,
                                        val,
                                        f"mixed-system {cname} subset sum",
                                    )
                                if len(c_lines) >= 3 and has_carry_or_multi(c_toks, rtoks):
                                    val = float(ov)
                                    return _result(
                                        True,
                                        True,
                                        "C",
                                        val,
                                        val,
                                        f"mixed-system {cname} subset sum (multi-line)",
                                    )
        # 7a-D. Complementary pure-D subset on a mixed-system tablet (when C-frac/grain reverse line is broken/absent)
        c_excl_sets = [c_only_lines]
        if len(c_grain_lines) > len(c_only_lines) and len(c_grain_lines) >= 2:
            c_excl_sets.append(c_grain_lines)
        for c_excl in c_excl_sets:
            if len(c_excl) < 2:
                continue
            d_only_lines = [
                oln
                for oln in ent_num_lines_c
                if oln not in c_excl
                and not any(token_has_grain(t) for t in extract_before_comma_tokens(oln))
            ]
            if len(d_only_lines) >= 3 and not any(
                has_unknown_num_break(oln) for oln in d_only_lines
            ):
                d_toks = [x for oln in d_only_lines for x in extract_line_nums(oln)]
                ov_d = eval_sys(d_toks, "D")
                min_d = 5 if c_excl is c_only_lines else 10
                if ov_d is not None and ov_d >= min_d:
                    for rln in tot_lines_c:
                        if has_unknown_num_break(rln):
                            continue
                        rtoks = extract_line_nums(rln)
                        if (
                            len(rtoks) >= 2
                            and not any(s in C_FRAC_SIGNS for _, s in rtoks)
                            and not any(
                                token_has_grain(t) for t in extract_before_comma_tokens(rln)
                            )
                        ):
                            rv_d = eval_sys(rtoks, "D")
                            if rv_d == ov_d and has_carry_or_multi(d_toks, rtoks):
                                val = float(ov_d)
                                return _result(
                                    True,
                                    True,
                                    "D",
                                    val,
                                    val,
                                    "mixed-system D subset sum",
                                )

    # 7a-cont. Mixed-system C-fraction (+ grain) reverse-continuation sum: obv + rev[:ri] -> rev[ri]
    if len(reverse_lines) >= 2:
        for ri in range(1, len(reverse_lines)):
            rln = reverse_lines[ri]
            if has_unknown_num_break(rln):
                continue
            rtoks = extract_line_nums(rln)
            if not rtoks or not is_valid_total_line(rtoks, "C"):
                continue
            has_r_cf = any(s in C_FRAC_SIGNS for _, s in rtoks)
            has_r_grain = has_rev_grain_marker(rln)
            if not (has_r_cf or has_r_grain):
                continue
            c_only_obv = [
                ln
                for ln in obverse_lines
                if extract_line_nums(ln) and any(s in C_FRAC_SIGNS for _, s in extract_line_nums(ln))
            ]
            c_only_rev = [
                ln
                for ln in reverse_lines[:ri]
                if extract_line_nums(ln) and any(s in C_FRAC_SIGNS for _, s in extract_line_nums(ln))
            ]
            c_grain_obv = [
                ln
                for ln in obverse_lines
                if extract_line_nums(ln)
                and (
                    any(s in C_FRAC_SIGNS for _, s in extract_line_nums(ln))
                    or any(token_has_grain(t) for t in extract_before_comma_tokens(ln))
                )
            ]
            c_grain_rev = [
                ln
                for ln in reverse_lines[:ri]
                if extract_line_nums(ln)
                and (
                    any(s in C_FRAC_SIGNS for _, s in extract_line_nums(ln))
                    or any(token_has_grain(t) for t in extract_before_comma_tokens(ln))
                )
            ]
            for cname, co, cr in (("cfrac", c_only_obv, c_only_rev), ("cfrac+grain", c_grain_obv, c_grain_rev)):
                if not co or not cr:
                    continue
                cl = co + cr
                if len(cl) >= 3 and not any(has_unknown_num_break(ln) for ln in cl):
                    ct = [x for ln in cl for x in extract_line_nums(ln)]
                    ov_c = eval_sys(ct, "C")
                    rv_c = eval_sys(rtoks, "C")
                    if (
                        ov_c is not None
                        and rv_c is not None
                        and ov_c > 0
                        and ov_c == rv_c
                        and has_carry_or_multi(ct, rtoks)
                    ):
                        if has_r_cf or (
                            has_r_grain
                            and len(c_only_obv) + len(c_only_rev) >= 2
                            and ov_c.denominator == 1
                        ):
                            val = float(ov_c)
                            return _result(
                                True,
                                True,
                                "C",
                                val,
                                val,
                                f"mixed-system {cname} reverse-continuation sum",
                            )

    # 7b. Simultaneous D+C dual-system partition across multi-line reverse (allowing unrelated broken lines)
    dc_splits = (
        [(obverse_lines + reverse_lines[:reset_idx], reverse_lines[reset_idx:]), (obverse_lines, reverse_lines)]
        if reset_idx is not None
        else [(obverse_lines, reverse_lines)]
    )
    for ent_dc_lns, tot_dc_lns in dc_splits:
        intact_rev_lines = [
            rln for rln in tot_dc_lns if extract_line_nums(rln) and not has_unknown_num_break(rln)
        ]
        if len(intact_rev_lines) >= 2:
            c_preds = (
                lambda ln: any(s in C_FRAC_SIGNS or s == "N45" for _, s in extract_line_nums(ln)),
                lambda ln: any(
                    s in C_FRAC_SIGNS or s in ("N45", "N34") for _, s in extract_line_nums(ln)
                )
                or any(token_has_grain(t) for t in extract_before_comma_tokens(ln)),
            )
            for pred in c_preds:
                c_lines_dc = [ln for ln in ent_dc_lns if extract_line_nums(ln) and pred(ln)]
                d_lines_dc = [ln for ln in ent_dc_lns if extract_line_nums(ln) and ln not in c_lines_dc]
                if len(c_lines_dc) >= 2 and len(d_lines_dc) >= 2:
                    cv = eval_sys([x for ln in c_lines_dc for x in extract_line_nums(ln)], "C")
                    if cv is not None and cv > 0:
                        c_idxs = {
                            idx
                            for idx, rln in enumerate(intact_rev_lines)
                            if is_valid_total_line(extract_line_nums(rln), "C")
                            and eval_sys(extract_line_nums(rln), "C") == cv
                        }
                        if c_idxs:
                            d_toks_dc = [x for ln in d_lines_dc for x in extract_line_nums(ln)]
                            for d_sys in ("D", "S", "B"):
                                if d_sys == "S" and not any(s in ("N34", "N48", "N45", "N54") for _, s in d_toks_dc):
                                    continue
                                if d_sys == "B" and not any(s in ("N34", "N51", "N54", "N56") for _, s in d_toks_dc):
                                    continue
                                dv = eval_sys(d_toks_dc, d_sys)
                                if dv is not None and dv > 0:
                                    d_idxs = {
                                        idx
                                        for idx, rln in enumerate(intact_rev_lines)
                                        if is_valid_total_line(extract_line_nums(rln), d_sys)
                                        and eval_sys(extract_line_nums(rln), d_sys) == dv
                                    }
                                    if d_idxs and (len(c_idxs | d_idxs) >= 2):
                                        tot = float(cv + dv)
                                        return _result(
                                            True,
                                            True,
                                            f"{d_sys}+C",
                                            tot,
                                            tot,
                                            f"simultaneous dual-system {d_sys}+C partition",
                                        )

    # 7c. Proto-Elamite ration reconciliation (D->C / B->C): multi-class schedules & uniform unit rates
    if len(reverse_lines) <= 20:
        for ri in range(len(reverse_lines) - 1, -1, -1):
            rln = reverse_lines[ri]
            has_r_grain = has_rev_grain_marker(rln)
            is_tail_or_post_reset = (ri == len(reverse_lines) - 1) or (
                reset_idx is not None and ri >= reset_idx
            )
            allow_a2 = has_r_grain or len(reverse_lines) < 4 or is_tail_or_post_reset
            cands = [obverse_lines]
            if reset_idx is not None and ri > reset_idx:
                cands.append(obverse_lines + reverse_lines[:reset_idx])
            if ri > 0:
                cands.append(obverse_lines + reverse_lines[:ri])
            for entries in cands:
                rat = _try_ration_reconcile(entries, rln, allow_a2=allow_a2)
                if rat is not None:
                    rv_c, desc = rat
                    val = float(rv_c)
                    return _result(True, True, "D->C", val, val, desc)
                # Separate plain vs @b ration channel on @b-mixed tablets (pipe-safe, including @b-to-plain grain)
                if any("@b" in ln for ln in entries):
                    r_plain_toks, r_atb_toks = split_atb([rln])
                    if r_plain_toks and not has_unknown_num_break(rln):
                        plain_ent = [
                            _filter_line_channel(ln, keep_atb=False)
                            for ln in entries
                        ]
                        plain_ent = [
                            ln for ln in plain_ent if extract_line_nums(ln) or has_true_num_break(ln)
                        ]
                        if len(plain_ent) >= 2:
                            rat_p = _try_ration_reconcile(
                                plain_ent,
                                rln,
                                allow_a2=allow_a2,
                                rev_toks_override=r_plain_toks if r_atb_toks else None,
                            )
                            if rat_p is not None:
                                rv_c, desc = rat_p
                                val = float(rv_c)
                                return _result(True, True, "D->C", val, val, f"plain-channel {desc}")
                    if not has_unknown_num_break(rln) and (r_atb_toks or (r_plain_toks and has_rev_grain_marker(rln))):
                        atb_ent = [
                            _filter_line_channel(ln, keep_atb=True)
                            for ln in entries
                            if "@b" in ln
                        ]
                        atb_ent = [ln for ln in atb_ent if extract_line_nums(ln)]
                        if len(atb_ent) >= 2:
                            use_plain_gr = (not r_atb_toks) and has_rev_grain_marker(rln)
                            rat_b = _try_ration_reconcile(
                                atb_ent,
                                rln,
                                allow_a2=(allow_a2 and not use_plain_gr),
                                rev_toks_override=(r_atb_toks if (r_atb_toks and r_plain_toks) else None),
                            )
                            if rat_b is not None:
                                rv_c, desc = rat_b
                                val = float(rv_c)
                                return _result(True, True, "D->C", val, val, f"@b-channel {desc}")
        # 2-line combined grain reverse (when two intact grain/C-frac lines split the total ration)
        rev_tot_block = reverse_lines[reset_idx:] if reset_idx is not None else reverse_lines
        ent_tot_block = obverse_lines + reverse_lines[:reset_idx] if reset_idx is not None else obverse_lines
        intact_gr_rev = [
            ln
            for ln in rev_tot_block
            if extract_line_nums(ln)
            and not has_unknown_num_break(ln)
            and (
                has_rev_grain_marker(ln)
                or (has_broken_trailing_sign(ln) and any(s in C_FRAC_SIGNS for _, s in extract_line_nums(ln)))
            )
            and is_valid_total_line(extract_line_nums(ln), "C")
        ]
        if (
            len(intact_gr_rev) == 2
            and any(has_rev_grain_marker(ln) for ln in intact_gr_rev)
            and not any(has_true_num_break(ln) for ln in ent_tot_block)
        ):
            comb_toks = [x for ln in intact_gr_rev for x in extract_line_nums(ln)]
            n_cf_comb = sum(1 for _, s in comb_toks if s in C_FRAC_SIGNS)
            if n_cf_comb >= 1:
                rat_2 = _try_ration_reconcile(
                    ent_tot_block,
                    intact_gr_rev[0],
                    allow_a2=(n_cf_comb >= 2 and len(comb_toks) >= 3),
                    rev_toks_override=comb_toks,
                    has_grain_override=True,
                )
                if rat_2 is not None:
                    rv_c, desc = rat_2
                    val = float(rv_c)
                    return _result(True, True, "D->C", val, val, f"2-line grain reverse {desc}")

    # 7d. Reverse continuation without explicit reset: 1-line or 2-line tail total
    rev_num_lines = [ln for ln in reverse_lines if extract_line_nums(ln)]
    if len(rev_num_lines) >= 2 and reset_idx is None:
        last_rln = rev_num_lines[-1]
        if not has_unknown_num_break(last_rln):
            last_rtoks = extract_line_nums(last_rln)
            ent_lines = obverse_lines + rev_num_lines[:-1]
            ent_toks = [x for ln in ent_lines for x in extract_line_nums(ln)]
            if len(ent_toks) >= 3:
                sname, ov = eval_lines_match(ent_toks, [last_rln], ent_lines)
                if (
                    sname is not None
                    and ov is not None
                    and has_carry_or_multi(ent_toks, last_rtoks)
                    and (
                        len(last_rtoks) >= 2
                        or (ov >= 10 and not any(has_true_num_break(l) for l in ent_lines))
                    )
                ):
                    val = float(ov)
                    return _result(
                        True,
                        True,
                        sname,
                        val,
                        val,
                        f"reverse-continuation tail total ({sname})",
                    )
        if len(rev_num_lines) >= 3:
            tail2 = rev_num_lines[-2:]
            if not any(has_unknown_num_break(ln) for ln in tail2):
                ent_lines = obverse_lines + rev_num_lines[:-2]
                if not any(has_true_num_break(ln) for ln in ent_lines):
                    ent_toks = [x for ln in ent_lines for x in extract_line_nums(ln)]
                    tail_toks = [x for ln in tail2 for x in extract_line_nums(ln)]
                    if len(ent_toks) >= 3 and len(tail_toks) >= 2:
                        sname, ov = eval_lines_match(ent_toks, tail2, ent_lines)
                        if (
                            sname is not None
                            and ov is not None
                            and (ov >= 10 or _has_c_frac_carry(sname, ent_toks, tail_toks))
                            and has_carry_or_multi(ent_toks, tail_toks)
                        ):
                            if sname != "C" or has_c_evidence_lines(
                                ent_toks + tail_toks, ent_lines + tail2
                            ):
                                val = float(ov)
                                return _result(
                                    True,
                                    True,
                                    sname,
                                    val,
                                    val,
                                    f"reverse-continuation 2-line tail total ({sname})",
                                )
        if len(rev_num_lines) >= 3:
            pen_rln = rev_num_lines[-2]
            if not has_unknown_num_break(pen_rln):
                pen_rtoks = extract_line_nums(pen_rln)
                ent_lines = obverse_lines + rev_num_lines[:-2]
                if not any(has_true_num_break(ln) for ln in ent_lines):
                    ent_toks = [x for ln in ent_lines for x in extract_line_nums(ln)]
                    if len(ent_toks) >= 3 and len(pen_rtoks) >= 2:
                        sname, ov = eval_lines_match(ent_toks, [pen_rln], ent_lines)
                        if (
                            sname is not None
                            and ov is not None
                            and (ov >= 10 or _has_c_frac_carry(sname, ent_toks, pen_rtoks))
                            and has_carry_or_multi(ent_toks, pen_rtoks)
                        ):
                            if sname != "C" or has_c_evidence_lines(
                                ent_toks + pen_rtoks, ent_lines + [pen_rln]
                            ):
                                val = float(ov)
                                return _result(
                                    True,
                                    True,
                                    sname,
                                    val,
                                    val,
                                    f"reverse-continuation penultimate total ({sname})",
                                )

    # 8. Strict straight sum with broken reverse ONLY when obverse is intact
    #    and reverse has >=2 numeral tokens with carry/multi-token convergence
    if rev_has_break and reset_idx is None:
        obv_no_brk = not any(has_true_num_break(ln) for ln in obverse_lines)
        obv_intact = obv_no_brk and (
            (not PRIME_LINE_RE.match(obverse_lines[0]) and len(obv_all) >= 3)
            or len(obv_all) >= 4
        )
        if obv_intact and len(rev_all) >= 2:
            sname, ov = eval_lines_match(obv_all, reverse_lines, obverse_lines)
            min_ov = 10 if PRIME_LINE_RE.match(obverse_lines[0]) else 5
            if (
                sname is not None
                and ov is not None
                and (ov >= min_ov or _has_c_frac_carry(sname, obv_all, rev_all))
                and has_carry_or_multi(obv_all, rev_all)
            ):
                val = float(ov)
                return _result(
                    True,
                    True,
                    sname,
                    val,
                    val,
                    f"intact-obverse {sname} sum matching partial reverse",
                )
        rev_num_only = [ln for ln in reverse_lines if extract_line_nums(ln)]
        if (
            not obv_has_break
            and rev_num_only
            and not any(has_unknown_num_break(ln) for ln in rev_num_only)
            and len(obv_all) >= 2
            and (len(rev_all) >= 2 or len(obv_all) >= 3)
        ):
            sname, ov = eval_lines_match(obv_all, rev_num_only, obverse_lines)
            if (
                sname is not None
                and ov is not None
                and (ov >= 5 or _has_c_frac_carry(sname, obv_all, rev_all))
                and has_carry_or_multi(obv_all, rev_all)
            ):
                val = float(ov)
                return _result(
                    True,
                    True,
                    sname,
                    val,
                    val,
                    f"intact-obverse {sname} sum ignoring broken non-numeral reverse line",
                )
        if obv_intact and not PRIME_LINE_RE.match(obverse_lines[0]) and len(reverse_lines) >= 2:
            obv_signs_all = {
                base_m(s) for ln in obverse_lines for s in extract_before_comma_tokens(ln)
            } - GENERIC_ANCHORS
            for rln in reverse_lines:
                if has_unknown_num_break(rln):
                    continue
                rtoks = extract_line_nums(rln)
                if len(rtoks) < 2:
                    continue
                rsg = {base_m(s) for s in extract_before_comma_tokens(rln)} - GENERIC_ANCHORS
                linked = bool(rsg & obv_signs_all) or (
                    bool(rsg & GRAIN_SIGNS) and bool(obv_signs_all & GRAIN_SIGNS)
                )
                if not linked:
                    continue
                sname, ov = eval_lines_match(obv_all, [rln], obverse_lines)
                if (
                    sname is not None
                    and ov is not None
                    and (ov >= 10 or _has_c_frac_carry(sname, obv_all, rtoks))
                    and has_carry_or_multi(obv_all, rtoks)
                ):
                    if sname == "C" and not has_c_evidence_lines(
                        obv_all + rtoks, obverse_lines + [rln]
                    ):
                        continue
                    val = float(ov)
                    return _result(
                        True,
                        True,
                        sname,
                        val,
                        val,
                        f"intact-obverse {sname} sum matching intact reverse line",
                    )

    # 8b. Intact obverse matching a single sign-linked intact reverse line on multi-line intact reverse
    if not rev_has_break and not obv_has_break and reset_idx is None and not PRIME_LINE_RE.match(obverse_lines[0]):
        rev_num_intact = [ln for ln in reverse_lines if extract_line_nums(ln)]
        if len(rev_num_intact) >= 2 and len(obv_all) >= 3:
            obv_signs_all = {
                base_m(s) for ln in obverse_lines for s in extract_before_comma_tokens(ln)
            } - GENERIC_ANCHORS
            for rln in rev_num_intact:
                rtoks = extract_line_nums(rln)
                if len(rtoks) < 2:
                    continue
                rsg = {base_m(s) for s in extract_before_comma_tokens(rln)} - GENERIC_ANCHORS
                linked = bool(rsg & obv_signs_all) or (
                    bool(rsg & REV_GRAIN_SIGNS) and bool(obv_signs_all & REV_GRAIN_SIGNS)
                )
                if not linked:
                    continue
                sname, ov = eval_lines_match(obv_all, [rln], obverse_lines)
                if (
                    sname is not None
                    and ov is not None
                    and (ov >= 10 or _has_c_frac_carry(sname, obv_all, rtoks))
                    and has_carry_or_multi(obv_all, rtoks)
                ):
                    if sname == "C" and not has_c_evidence_lines(
                        obv_all + rtoks, obverse_lines + [rln]
                    ):
                        continue
                    val = float(ov)
                    return _result(
                        True,
                        True,
                        sname,
                        val,
                        val,
                        f"intact-obverse {sname} sum matching sign-linked reverse line",
                    )

    # 8c. Canonical prefix/suffix verification for completely intact obverse + edge-broken reverse
    #     (left-broken '[...] <tail>' or right-broken '<head> [...]' with >=2 canonical denominations)
    if (
        rev_has_break
        and not obv_has_break
        and reset_idx is None
        and not PRIME_LINE_RE.match(obverse_lines[0])
        and len(obv_all) >= 3
    ):
        rev_active = [
            ln for ln in reverse_lines if extract_line_nums(ln) or has_true_num_break(ln)
        ]
        if len(rev_active) == 1:
            rln = rev_active[0]
            rt = extract_line_nums(rln)
            left_brk, right_brk, mid_brk = edge_break_status(rln)
            if len(rt) >= 2 and (left_brk ^ right_brk) and not mid_brk:
                # 8c-1. Single-system canonical prefix/suffix
                has_area_sign = any(
                    s in ("N34", "N48", "N45", "N46") for _, s in obv_all + rt
                )
                sys_ord = ("D", "C", "S", "B", "E") if has_area_sign else ("D", "C", "S", "B")
                for sname in sys_ord:
                    if not is_valid_total_line(rt, sname):
                        continue
                    if sname == "C" and not has_c_evidence_lines(
                        obv_all + rt, obverse_lines + [rln]
                    ):
                        continue
                    if sname == "E" and not all(
                        is_valid_total_line(extract_line_nums(ln), "E") for ln in obverse_lines
                    ):
                        continue
                    if sname in ("S", "B"):
                        all_s = {s for _, s in obv_all + rt}
                        if sname == "S" and not (all_s & {"N34", "N48", "N45", "N54"}):
                            continue
                        if sname == "B" and not (all_s & {"N34", "N51", "N54", "N56"}):
                            continue
                    ov = eval_sys(obv_all, sname)
                    rv = eval_sys(rt, sname)
                    if ov is None or rv is None or ov <= rv:
                        continue
                    c_obv = canon_decomp(ov, sname)
                    c_rev = canon_decomp(rv, sname)
                    if (
                        c_obv
                        and c_rev
                        and len(c_rev) >= 2
                        and len(c_obv) > len(c_rev)
                        and has_carry_or_multi(obv_all, rt)
                    ):
                        if (left_brk and c_obv[-len(c_rev) :] == c_rev) or (
                            right_brk and c_obv[: len(c_rev)] == c_rev
                        ):
                            val = float(ov)
                            side_tag = "suffix" if left_brk else "prefix"
                            return _result(
                                True,
                                True,
                                sname,
                                val,
                                val,
                                f"intact-obverse canonical {side_tag} match on edge-broken reverse ({sname})",
                            )
                # 8c-2. D->C standard ration schedule canonical prefix/suffix on edge-broken grain reverse
                if (
                    has_worker_evidence(obverse_lines)
                    and is_valid_total_line(rt, "C")
                    and (has_rev_grain_marker(rln) or any(s in C_FRAC_SIGNS for _, s in rt))
                ):
                    rv_c = eval_sys(rt, "C")
                    c_rev = canon_decomp(rv_c, "C") if rv_c else None
                    obv_num_e = [ln for ln in obverse_lines if extract_line_nums(ln)]
                    if c_rev and len(c_rev) >= 2 and len(obv_num_e) >= 3:
                        for tname, tbl in RATION_SCHEDULES[:6]:
                            tot = Fraction(0)
                            n_w = 0
                            ok = True
                            for ln in obv_num_e:
                                toks = extract_line_nums(ln)
                                signs = extract_before_comma_tokens(ln)
                                last = signs[-1] if signs else ""
                                if any(s in C_FRAC_SIGNS for _, s in toks) or token_has_grain(last):
                                    vc = eval_sys(toks, "C")
                                    if vc is None:
                                        ok = False
                                        break
                                    tot += vc
                                    continue
                                vd = eval_sys(toks, "D") or eval_sys(toks, "B")
                                if vd is None:
                                    ok = False
                                    break
                                rate = None
                                for tok in reversed(signs):
                                    bm = base_m(tok)
                                    if tok in tbl:
                                        rate = tbl[tok]
                                        break
                                    if bm in tbl:
                                        rate = tbl[bm]
                                        break
                                if rate is None:
                                    ok = False
                                    break
                                tot += vd * rate
                                n_w += 1
                            if ok and n_w >= 2 and tot > rv_c:
                                c_obv = canon_decomp(tot, "C")
                                if c_obv and len(c_obv) > len(c_rev):
                                    if (left_brk and c_obv[-len(c_rev) :] == c_rev) or (
                                        right_brk and c_obv[: len(c_rev)] == c_rev
                                    ):
                                        val = float(tot)
                                        side_tag = "suffix" if left_brk else "prefix"
                                        return _result(
                                            True,
                                            True,
                                            "D->C",
                                            val,
                                            val,
                                            f"intact-obverse ration canonical {side_tag} match ({tname})",
                                        )

    # 9. Modular Round-1 extensions: multi-line commodity ledger, caprine herd taxonomy,
    #    header-preceded section blocks, complementary C-fraction partition, M243 rations, N02 dual-channel
    _api = SimpleNamespace(**globals())
    for _res in (
        ledger_rules.reconcile_multirev_commodity_ledger(obverse_lines, reverse_lines, reset_idx, _api),
        ledger_rules.reconcile_caprine_herd(obverse_lines, reverse_lines, reset_idx, _api),
        ledger_rules.reconcile_header_preceded_section(obverse_lines, reverse_lines, _api),
        ledger_rules.reconcile_complementary_cfrac(obverse_lines, reverse_lines, reset_idx, _api),
        m243_rations.reconcile_m243_double_ration(obverse_lines, reverse_lines, reset_idx, _api),
        ledger_rules.reconcile_n02_dual_channel(obverse_lines, reverse_lines, reset_idx, rev_has_break, _api),
    ):
        if _res is not None:
            return _res

    return _result(False, False, "none", 0.0, 0.0, "unbalanced")
