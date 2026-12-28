"""Diagnostic cross-spectrum checks under two possible radial conventions.
These have no role in the axial variance bound.
"""
from itertools import islice
from pathlib import Path
import gzip
import re
import sys

import numpy as np

from maps import name
from reduce_maps import write


def main(raw, out):
    rows = []
    for key in ("C_co", "G_co"):
        with gzip.open(raw/name(key), "rb") as f:
            assert f.readline().strip().endswith(b"Cuv,Quv")
            modes, n = map(int, re.findall(rb"\d+", f.readline()))
            outer = None
            for i in range(n, 0, -1):
                data = np.fromstring(b"".join(islice(f, modes)), sep=" ").reshape(modes, 9)
                if outer is not None:
                    rows.append(compare(key, i+1, outer, data[:, 3]))
                outer = data
            rows.append(compare(key, 1, outer, np.zeros(modes)))
        z = [r for r in rows if r["map"] == key]
        print(key, sum(r["direct"] for r in z), sum(r["mean"] for r in z),
              max(r["direct_max_amplitude"] for r in z),
              sum(r["direct"] for r in z if 5 <= r["y"] <= 40), flush=True)
    write(out/"cross.csv", rows)


def compare(tag, i, data, lower_face):
    y = data[0, 1]
    power_r, power_z = data[:, 3], data[:, 4]
    squared = np.square(data[:, 7:9]).sum(axis=1)
    direct = squared > (1+1e-7)*power_z*power_r
    # Triangle inequality for averaging two Fourier amplitudes, then
    # Cauchy-Schwarz for the correlation with the axial mode.
    bound = .25*(np.sqrt(power_r)+np.sqrt(lower_face))**2
    avg = squared > (1+1e-7)*power_z*bound
    return dict(map=tag, index=i, y=y, modes=len(data), direct=int(sum(direct)),
                mean=int(sum(avg)), direct_max_amplitude=np.sqrt(squared[direct].max(initial=0)),
                mean_max_amplitude=np.sqrt(squared[avg].max(initial=0)))


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
