"""Recompute the Singapore comparison from the v30 NetCDF using h5py and NumPy.
Usage: python verify_nc.py <NetCDF_file> <table_directory>
Data: T. Kerzenmacher and P. Braesicke, https://zenodo.org/records/22238623
The archive indicates CC0 1.0. The NetCDF license attribute reads CC-BY 4.0.
"""
import csv
from datetime import date, timedelta
from hashlib import sha256
from pathlib import Path
import sys

import h5py
import numpy as np


def read_csv(path):
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def verify(path, folder):
    digest = "e77f8abad63ea8a69e561481676a435f8a33bf5fb97d374ba1a851c2b5bd3240"
    assert sha256(path.read_bytes()).hexdigest() == digest
    months = read_csv(folder/"months.csv")
    with h5py.File(path) as f:
        assert f["u"].attrs["units"] == b"m/s"
        assert f["pressure"].attrs["units"] == b"hPa"
        assert f["time"].attrs["units"].startswith(b"days since 1950-01-01")
        dates = [(date(1950,1,1)+timedelta(days=int(d))).isoformat()[:7] for d in f["time"][:]]
        keep = np.array([1990 <= int(d[:4]) <= 2025 for d in dates])
        assert [d for d,k in zip(dates, keep) if k] == [r["month"] for r in months]
        assert keep.sum() == len(months) == 432
        assert np.all(f["station_number"][:][keep] == 48698)
        assert f["u_qc"].attrs["flag_meanings"] == b"interpolated missing"
        assert np.all(f["u_qc"][:][keep] == 0)
        p = list(f["pressure"][:])
        y = f["u"][:][keep][:, [p.index(j) for j in [50,45,40,35,30]]]
        assert np.all(np.isfinite(y)) and not np.any(y == -9999)
    # All values lie on tenths apart from binary float representation.
    u = np.rint(y*10).astype(int)
    assert np.max(abs(y*10-u)) < 1e-9
    text = np.array([[int(row[f"U{h}_10"]) for h in [50,45,40,35,30]] for row in months])
    differences = [(months[t]["month"], j, text[t,j], u[t,j]) for t,j in np.argwhere(u != text)]
    assert differences == [("2010-04", 4, -271, -272)]
    assert np.array_equal(u[:,4], [int(r["fine30_10"]) for r in months])
    print("mismatch (month, column index, text, NetCDF) in tenths", differences)

    bottom, lower, core, upper, top = u.T
    split = (bottom > 0) & (core < 0) & (top > 0)
    assert np.array_equal(split, [bool(int(r["sign"])) for r in months])
    assert np.array_equal((bottom>20) & (core < -20) & (top>20), [bool(int(r["strong"])) for r in months])
    print("inner levels with negative winds between positive flanks")
    for h, center in [(45,lower), (40,core), (35,upper)]:
        print(h, [months[t]["month"] for t in np.where((bottom>0) & (center<0) & (top>0))[0]])
    idx = np.arange(len(months))
    allowed = np.where((core>0) & (idx>=3) & (idx<431))[0]
    eligible = [t for t,r in enumerate(months) if int(r["eligible"])]
    assert allowed.tolist() == eligible
    events = []
    for year in [2016, 2020]:
        jan = 12*(year-1990)
        events.append(next(t for t in range(jan-2, jan+4) if core[t]>0 and core[t+1]<0))
    assert [i for i,r in enumerate(months) if int(r["target_alert"])] == events
    # min(x,y) = (x+y-|x-y|)/2. Calculate all scores independently.
    flank = (bottom+top-abs(bottom-top))//2
    old = np.roll(core, 3)
    values = {"B": 3*(flank-core), "T": 3*flank-4*core+old,
              "core": -3*core, "core_trend": old-4*core}
    cutoff = 12*(2015-1990)+9
    table = read_csv(folder/"scores.csv")
    for key, arr in values.items():
        assert np.array_equal(arr[allowed], [int(months[t][key+"_30"]) for t in allowed])
        for name in ["gt_zero", "gt_frozen", "ge_weaker_hit"]:
            test = allowed[allowed>cutoff] if name == "gt_frozen" else allowed
            if name == "gt_frozen":
                threshold = max(arr[allowed[allowed<=cutoff]])
            elif name == "gt_zero":
                threshold = 0
            else:
                threshold = min(arr[events])-1  # integer scores, equivalent to >=
            alerts = set(test[arr[test]>threshold])
            hit = len(alerts.intersection(events))
            target = next(r for r in table if (r["score"],r["rule"]) == (key,name))
            assert hit == int(target["hits"]) and len(alerts)-hit == int(target["false_months"])
            assert set(target["wrong_dates"].split()) == {months[t]["month"] for t in alerts-set(events)}
    print("Verified dates, 2160 wind cells (one noted discrepancy), all eligible scores and 12 rule rows.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    verify(*map(Path, sys.argv[1:]))
