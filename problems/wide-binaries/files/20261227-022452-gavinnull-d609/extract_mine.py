"""Independent extraction: read the listed rows from the Zenodo 4435257 v1 main table
with astropy and write exact float values (repr of float64) to CSV; compare with sample.csv.
usage: python -I extract_mine.py catalog.fits.gz sample.csv out.csv
"""
import csv
import sys

import numpy as np
from astropy.io import fits

cat, sample, out = sys.argv[1:4]
rows = list(csv.DictReader(open(sample, newline="")))
cols = [c for c in rows[0].keys() if c not in ("row1", "bin_au")]
idx = np.array([int(r["row1"]) - 1 for r in rows])
with fits.open(cat, memmap=False) as h:
    d = h[1].data
    print("nrows", len(d))
    sub = {c: np.asarray(d[c][idx]) for c in cols + ["parallax_over_error1", "parallax_over_error2"]}
    print("dtypes", {c: str(sub[c].dtype) for c in cols})
nbad = 0
with open(out, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["row1", "bin_au"] + cols)
    for k, r in enumerate(rows):
        vals = []
        for c in cols:
            v = sub[c][k]
            if c.startswith("source_id"):
                s = str(int(v))
                if s != r[c]:
                    nbad += 1
            else:
                s = repr(float(v))
                if float(s) != float(r[c]):
                    nbad += 1
            vals.append(s)
        w.writerow([r["row1"], r["bin_au"]] + vals)
print("rows", len(rows), "mismatched cells vs sample.csv", nbad)
