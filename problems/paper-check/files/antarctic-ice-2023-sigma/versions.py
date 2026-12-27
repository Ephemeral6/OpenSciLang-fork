"""Compare two Sea Ice Index daily files (e.g. archived v3 and current v4) year by year.

Usage: python versions.py OLD.csv NEW.csv
Prints duplicate dates and dates observed in only one file, max/mean differences on the
dates observed in both files by period, and the source product named for each year.
"""
import re
import sys
import pandas as pd
from recompute import load_daily


def sources(path, year):
    t = pd.read_csv(path, skiprows=[1], skipinitialspace=True)
    t.columns = [c.strip() for c in t.columns]
    names = t[t["Year"] == year]["Source Data"].astype(str)
    out = {}
    for v in names:
        m = re.search(r"NSIDC-?0\d{3}\.\d{3}", v)
        key = m.group(0) if m else "?"
        out[key] = out.get(key, 0) + 1
    return out


def main():
    old, new = sys.argv[1], sys.argv[2]
    for name, path in (("old", old), ("new", new)):
        t = pd.read_csv(path, skiprows=[1], skipinitialspace=True, usecols=[0, 1, 2])
        print(f"{name}: {t.duplicated().sum()} duplicate dates")
    a, b = load_daily(old).dropna(), load_daily(new).dropna()
    diff = (b - a).dropna()
    for y0, y1 in [(1978, 2022), (2023, 2023), (2024, 2024)]:
        sel = lambda s: s[(s.index.year >= y0) & (s.index.year <= y1)]
        v = sel(diff)
        only_old = sel(a).index.difference(b.index)
        only_new = sel(b).index.difference(a.index)
        print(f"{y0}-{y1}: dates only in old {len(only_old)} {[str(d) for d in only_old.date[:3]]}, "
              f"only in new {len(only_new)} {[str(d) for d in only_new.date[:3]]}")
        if len(v):
            print(f"new-old {y0}-{y1}: n={len(v)} max|diff|={v.abs().max():.3f} mean={v.mean():+.3f}")
    for y in (2022, 2023):
        print(f"{y} sources: old {sources(old, y)}  new {sources(new, y)}")


if __name__ == "__main__":
    main()
