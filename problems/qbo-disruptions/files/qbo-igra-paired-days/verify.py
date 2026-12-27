"""Alternate calculation of monthly IGRA means and coverage, NumPy only.
Usage: python verify.py <zip_directory> <table_directory>
The primary sonde.py script checks the archive subset digests.
"""
import csv
from collections import defaultdict
from pathlib import Path
import sys
from zipfile import ZipFile

import numpy as np


def reports(z, station):
    with z.open(station+"-data.txt") as f:
        key, sound = None, {}
        for ln in f:
            if ln.startswith(b"#"):
                if key:
                    yield key, sound
                station_id, year, month, day, hour = ln[:26].split()
                assert station_id[1:].decode() == station
                fields = list(map(int, [year, month, day, hour]))
                key = tuple(fields) if 1990 <= fields[0] <= 2025 and fields[3] in [0,12] else None
                sound = {}
            elif key and ln[0] in [49,50]:
                pressure = int(ln[9:15])
                wd, speed = map(int, ln[40:].split())
                if 3000 <= pressure <= 5000 and 0 <= wd <= 360 and speed>=0:
                    assert pressure not in sound
                    sound[pressure] = speed/10*np.cos(np.deg2rad(270-wd))
        if key:
            yield key, sound


def verify(station, source, saved):
    # Interpolate all five levels on every launch using one vector call.
    target = np.array([5000,4500,4000,3500,3000])
    grouped = defaultdict(lambda:defaultdict(dict))
    for (year, month, day, hour), sound in reports(source, station):
        if 3000 not in sound or 5000 not in sound:
            continue
        p = np.array(sorted(sound))
        w = np.array([sound[k] for k in p])
        log_values = np.interp(np.log(target), np.log(p), w)
        lin_values = np.interp(target,p,w)
        g = grouped[f"{year:04d}-{month:02d}"][day]
        assert hour not in g
        g[hour] = np.r_[log_values,lin_values[1:4]]
    err, checked, months = 0., 0, 0
    names = ["u50","u45","u40","u35","u30","linear45","linear40","linear35"]
    for record in saved:
        if record["site"] != station:
            continue
        months += 1
        d = grouped[record["month"]]
        assert len(d)==int(record["days"])
        assert sum(map(len,d.values()))==int(record["soundings"])
        rows = [np.mean(list(x.values()),axis=0) for x in d.values()]
        checks = {name: (np.mean(rows,axis=0)[i] if len(rows)>=15 else None)
                  for i,name in enumerate(names)}
        for label, hours in [("utc00",[0]),("utc12",[12]),("paired",[0,12])]:
            used = [[x[h][1] for h in hours] for x in d.values() if set(hours)<=x.keys()]
            assert len(used)==int(record[label+"_days"])
            checks[label+"_45"]=np.mean(used) if len(used)>=15 else None
        for col, number in checks.items():
            if number is not None:
                err = max(err,abs(float(record[col])-number))
                checked += 1
            else:
                assert record[col]==""
    assert months==432 and err<5.01e-9
    print(station,months,"months",checked,"populated means, max difference",err)


def main(root, folder):
    with (folder/"profiles.csv").open(encoding="utf-8") as f:
        saved = list(csv.DictReader(f))
    assert len({(r["site"],r["month"]) for r in saved})==len(saved)==864
    for station in ("SNM00048698","MYM00096413"):
        with ZipFile(root/(station+"-data.txt.zip")) as z:
            verify(station, z, saved)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    main(*map(Path,sys.argv[1:]))
