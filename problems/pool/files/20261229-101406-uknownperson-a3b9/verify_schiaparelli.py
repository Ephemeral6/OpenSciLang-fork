#!/usr/bin/env python3
"""Independent pure-stdlib verification for Gacitua et al. (2021),
doi:10.5194/essd-13-231-2021 & PANGAEA.919331.

Usage:
  python verify_schiaparelli.py [pangaea.tab]
"""
from collections import Counter
import datetime
from fractions import Fraction as F
import math
import pathlib
import sys


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


def utm19s_to_wgs84(easting, northing):
    a = 6378137.0
    f = 1.0 / 298.257223563
    e2 = f * (2.0 - f)
    ep2 = e2 / (1.0 - e2)
    k0 = 0.9996
    x = easting - 500000.0
    y = northing - 10000000.0
    m = y / k0
    mu = m / (a * (1.0 - e2 / 4.0 - 3.0 * e2 ** 2 / 64.0 - 5.0 * e2 ** 3 / 256.0))
    e1 = (1.0 - math.sqrt(1.0 - e2)) / (1.0 + math.sqrt(1.0 - e2))
    phi1 = (mu + (3 * e1 / 2 - 27 * e1 ** 3 / 32) * math.sin(2 * mu)
            + (21 * e1 ** 2 / 16 - 55 * e1 ** 4 / 32) * math.sin(4 * mu)
            + (151 * e1 ** 3 / 96) * math.sin(6 * mu)
            + (1097 * e1 ** 4 / 512) * math.sin(8 * mu))
    sp, cp, tp = math.sin(phi1), math.cos(phi1), math.tan(phi1)
    n1 = a / math.sqrt(1.0 - e2 * sp * sp)
    t1 = tp * tp
    c1 = ep2 * cp * cp
    r1 = a * (1.0 - e2) / (1.0 - e2 * sp * sp) ** 1.5
    d = x / (n1 * k0)
    lat = phi1 - (n1 * tp / r1) * (
        d ** 2 / 2.0
        - (5.0 + 3.0 * t1 + 10.0 * c1 - 4.0 * c1 ** 2 - 9.0 * ep2) * d ** 4 / 24.0
        + (61.0 + 90.0 * t1 + 298.0 * c1 + 45.0 * t1 ** 2 - 252.0 * ep2 - 3.0 * c1 ** 2) * d ** 6 / 720.0
    )
    lon = math.radians(-69.0) + (
        d - (1.0 + 2.0 * t1 + c1) * d ** 3 / 6.0
        + (5.0 - 2.0 * c1 + 28.0 * t1 - 3.0 * c1 ** 2 + 8.0 * ep2 + 24.0 * t1 ** 2) * d ** 5 / 120.0
    ) / cp
    return math.degrees(lat), math.degrees(lon)


def run_analytical():
    print("== Analytical & Classification Checks ==")
    n_rows = 3174
    d0 = datetime.date(2016, 4, 1)
    dates = [(d0 + datetime.timedelta(days=k)).strftime("%Y-%m") for k in range(n_rows)]
    mc = Counter(dates)
    check(d0 + datetime.timedelta(days=n_rows - 1) == datetime.date(2024, 12, 8), "CE1 end date")
    check(len(mc) == 105 and mc["2020-02"] == 29 and mc["2024-02"] == 29 and mc["2024-12"] == 8, "CE1 leap Febs")
    print(f"  CE1: 2016-04..2024-12 ({len(mc)} mo), >2016-04={sum(d>'2016-04' for d in dates)}, >2021-02={sum(d>'2021-02' for d in dates)}")

    # Missing IDs strictly split into 2 initial vs 37 periodic
    missing_init = [1, 2]
    missing_periodic = [
        22, 65, 108, 151, 194, 237, 280, 323, 366, 409, 452, 495, 537, 580,
        623, 666, 709, 752, 795, 838, 881, 924, 967, 1010, 1053, 1095, 1138, 1181,
        1224, 1267, 1310, 1353, 1396, 1439, 1482, 1525, 1568,
    ]
    strides = Counter(missing_periodic[i] - missing_periodic[i - 1] for i in range(1, len(missing_periodic)))
    check(len(missing_init) == 2 and len(missing_periodic) == 37, "2 initial + 37 periodic")
    check(3213 - (len(missing_init) + len(missing_periodic)) == n_rows, "3213 - 39 = 3174")
    check(strides == Counter({43: 34, 42: 2}), "periodic stride 43x34, 42x2")
    print(f"  CE3 missing IDs: {len(missing_init)} initial {missing_init} + {len(missing_periodic)} periodic (strides={dict(strides)})")

    # CRIM wet-ice bias
    c, v_ice = 0.299792458, 0.168
    eps_ice = (c / v_ice) ** 2
    for tw in (0.01, 0.02, 0.03):
        v_eff = c / ((1.0 - tw) * math.sqrt(eps_ice) + tw * math.sqrt(88.0))
        bias = (v_ice / v_eff - 1.0) * 100.0
        print(f"  CRIM {tw*100:.0f}% water: v_eff={v_eff:.4f} m/ns, bias={bias:+.2f}%")

    # Rational bed<0 fractions
    check(F(2411, 3174) > F(51, 100), "PANGAEA > 51%")
    print(f"  CE2: 2411/3174 = {2411/3174*100:.2f}% (vs 51%)")


def run_pangaea(tab_path):
    print(f"\n== Full PANGAEA Verification ({pathlib.Path(tab_path).name}) ==")
    lines = pathlib.Path(tab_path).read_text("utf-8").splitlines()
    end_hdr = next(i for i, ln in enumerate(lines) if ln.strip() == "*/")
    rows = []
    for k, ln in enumerate(lines[end_hdr + 2:]):
        if not ln.strip():
            continue
        p = ln.split("\t")
        rows.append((k, int(p[0]), p[1], float(p[2]), float(p[3]), float(p[5]), float(p[6]), float(p[7]), float(p[8])))
    check(len(rows) == 3174, "3174 rows")
    d0 = datetime.date(2016, 4, 1)
    max_err = 0.0
    for k, _, dt, e, n, _, _, lat, lon in rows:
        check((d0 + datetime.timedelta(days=k)).strftime("%Y-%m") == dt, f"date row {k}")
        la, lo = utm19s_to_wgs84(e, n)
        max_err = max(max_err, abs(la - lat), abs(lo - lon))
    check(max_err <= 5.5e-6, f"UTM max err {max_err}")
    beds = [round(r[5] - r[6], 4) for r in rows]
    check(sum(b < 0 for b in beds) == 2411, "2411 bed<0")
    check(max(r[6] for r in rows) == 325.4 and min(beds) == -162.0, "extrema")
    present = {r[1] for r in rows}
    miss = [i for i in range(1, max(present) + 1) if i not in present]
    check([i for i in miss if i < 22] == [1, 2], "2 initial missing IDs")
    check(len([i for i in miss if 22 <= i <= 1568]) == 37, "37 periodic drops on Leg 1")
    check(len([i for i in miss if i > 1568]) == 0, "0 missing IDs on Leg 2")
    print(f"  Full table OK: 3174 rows, UTM max err={max_err:.2e} deg, bed<0={sum(b<0 for b in beds)}/3174, maxH=325.4, minBed=-162.0")


if __name__ == "__main__":
    run_analytical()
    if len(sys.argv) >= 2:
        run_pangaea(sys.argv[1])
    print("ALL CHECKS PASSED")
