"""Sensitivity of the Table 2 standardised anomalies (Gilbert & Holmes 2024) to processing choices.

Usage: python variants.py DAILY.csv
Grid: smoothing (centred/trailing 5-day mean, with or without linear infill),
climatology key (day-of-year vs calendar month-day, Feb 29 dropped), SD ddof (1 or 0).
Prints mean JJA-2023 z for baselines 1981-2010, 1991-2020, 1979-2022, and flags rows
that match all three printed values (-6.01, -4.99, -4.77) under round-to-nearest or
under truncation to two decimals.
"""
import sys
import itertools
import numpy as np
import pandas as pd

from recompute import load_daily, smooth

PAPER = {(1981, 2010): -6.01, (1991, 2020): -4.99, (1979, 2022): -4.77}


def key(idx, mode):
    if mode == "doy":
        return np.asarray(idx.dayofyear)
    return np.asarray(idx.month * 100 + idx.day)


def run(s):
    hits, trunc = [], []
    for how, mode, ddof in itertools.product(
            ["interp_centred", "interp_trailing", "raw_centred", "raw_trailing"],
            ["doy", "monthday"], [1, 0]):
        x = smooth(s, how)
        if mode == "monthday":
            x = x[~((x.index.month == 2) & (x.index.day == 29))]
        jja = x[(x.index.year == 2023) & x.index.month.isin([6, 7, 8])]
        row = []
        for (y0, y1) in PAPER:
            sel = x[(x.index.year >= y0) & (x.index.year <= y1)].dropna()
            g = sel.groupby(key(sel.index, mode))
            m, sd = g.mean(), g.std(ddof=ddof)
            k = key(jja.index, mode)
            z = (jja.values - m.reindex(k).values) / sd.reindex(k).values
            row.append(np.nanmean(z))
        ok = all(abs(r - p) < 0.005 for r, p in zip(row, PAPER.values()))
        # truncation toward zero: printed p means p - 0.01 < r <= p (for negative values)
        tr = all(p - 0.01 < r <= p for r, p in zip(row, PAPER.values()))
        hits.append(ok)
        trunc.append(tr)
        print(f"{how:15s} {mode:8s} ddof={ddof} | " + " ".join(f"{r:7.3f}" for r in row)
              + ("   <== matches all three (rounded)" if ok else "")
              + ("   <== matches all three (truncated)" if tr else ""))
    print("paper:                            | " + " ".join(f"{p:7.2f}" for p in PAPER.values()))
    print(f"rows matching all three: rounded {sum(hits)}, truncated {sum(trunc)}")


if __name__ == "__main__":
    run(load_daily(sys.argv[1]))
