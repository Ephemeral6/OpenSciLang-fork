"""Stream the 10 Tecplot maps. Never expand a whole map on disk."""
import csv
import gzip
import hashlib
from itertools import islice
import math
from pathlib import Path
import re
import sys

import numpy as np

from maps import CODES, name


def write(path, records):
    path.parent.mkdir(exist_ok=True, parents=True)
    with path.open("w", newline="") as f:
        t = csv.DictWriter(f, list(records[0]), lineterminator="\n")
        t.writeheader()
        t.writerows(records)


def half(x):
    # Nine significant digits in the printed map columns.
    return .5 * np.power(10., np.floor(np.log10(np.abs(x)))-8)


def stream(raw, key):
    path = raw/name(key)
    with path.open("rb") as f:
        digest = hashlib.file_digest(f, "sha256").hexdigest()
    rows = []
    with gzip.open(path, "rb") as f:
        header = f.readline().decode().lower().replace(" ", "").strip()
        expected = "variables=lz+,y+,w,v,u,t,p"+(",cuv,quv" if key.endswith("_co") else "")
        assert header == expected
        ncols = len(header.split(","))
        modes, levels = map(int, re.findall(rb"\d+", f.readline()))
        n = np.arange(1., modes+1.)
        inv = 1/n
        err = 0.
        neg = bad = 0
        ratio = 0.
        for index in range(levels, 0, -1):
            chunk = b"".join(islice(f, modes))
            data = np.fromstring(chunk, dtype=float, sep=" ").reshape(modes, ncols)
            assert np.all(np.isfinite(data))
            if index == levels:
                wavelength = data[:, 0].copy()
                assert np.all(np.diff(wavelength) < 0)
                factors = wavelength*n/(2*np.pi)
                h = half(wavelength)*n/(2*np.pi)
                lower, upper = np.max(factors-h), np.min(factors+h)
                center = np.median(factors)
            assert np.array_equal(wavelength, data[:, 0])
            assert np.all(data[:, 1] == data[0, 1])
            y = data[0, 1]
            neg += np.sum(data[:, 2:7] < 0)
            sums = (data[:, 2:]*inv[:, None]).sum(axis=0)
            if index in (1, 2, levels, levels//2) or 4 < y < 45:
                alt = [math.fsum(data[:, col]/n) for col in range(2, ncols)]
                err = max(err, np.max(abs(sums-alt)))
            theta, radial, axial, temp, pp = sums[:5]
            C, Q = sums[5:] if ncols == 9 else ("", "")
            if ncols == 9:
                prod = data[:, 4]*data[:, 3]
                cross2 = data[:, 7]**2+data[:, 8]**2
                bad += np.sum(cross2 > prod*(1+1e-7))
                if (prod > 0).any():
                    ratio = max(ratio, np.max(cross2[prod > 0]/prod[prod > 0]))
            rows.append(dict(map=key, index=index, y=y, zz=axial, tt=theta,
                             rr=radial, pp=pp, temp=temp, Cuv=C, Quv=Q,
                             zz_n1=data[0, 4], zz_n2_8=inv[1:8] @ data[1:8, 4],
                             zz_n9_64=inv[8:64] @ data[8:64, 4],
                             zz_high=inv[64:] @ data[64:, 4], zz_nyquist=data[-1, 4]/modes))
        assert not f.read().strip()
    rows.reverse()
    assert np.min(np.diff([r["y"] for r in rows])) > 0
    meta = dict(map=key, path=name(key), sha256=digest, bytes=path.stat().st_size,
                modes=modes, levels=levels, total=modes*levels,
                Re_median=center, Re_low=lower, Re_high=upper,
                max_rel_spread=np.max(abs(factors/center-1)), negative=neg,
                fsum_error=err, cross_invalid=bad, max_cross2_ratio=ratio)
    return meta, rows


def main(raw, out):
    maps, profiles = [], []
    for key in CODES:
        meta, rows = stream(raw, key)
        print(key, meta["Re_median"], meta["Re_high"]-meta["Re_low"],
              meta["negative"], meta["cross_invalid"], meta["fsum_error"], flush=True)
        maps.append(meta)
        profiles.extend(rows)
        write(out/"maps.csv", maps)
        write(out/"resolved.csv", profiles)


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
