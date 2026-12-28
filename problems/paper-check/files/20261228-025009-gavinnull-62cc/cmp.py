"""Compare the 4-dataset mean of gmst_v5fae36.py with the authors' published annual series
(ClimateIndicator/data tag v2025.06.11, annual_averages.csv saved as DATADIR/author_annual.csv).
Usage: python -I cmp.py DATADIR   (gmst_v5fae36.py must be in the same directory as this script)
"""
import os, sys
import numpy as np
D = sys.argv[1]
# reuse the function definitions of gmst_v5fae36.py (everything before the main loop)
here = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(here, "gmst_v5fae36.py")).read().split("data = {n: load(n)")[0]
ns = {}
exec(src, ns)
per = {}
for n in ns["FILES"]:
    x, lat, yr, mo = ns["load"](n)
    per[n] = ns["rebase"](ns["annual"](ns["monthly_global"](x, lat, "cos"), yr, mo))
mean4 = {y: np.mean([per[n][y] for n in per]) for y in range(1850, 2025)}
au = np.genfromtxt(f"{D}/author_annual.csv", delimiter=",", skip_header=1)
au = {int(r[1]): r[3] for r in au}
d = np.array([mean4[y] - au[y] for y in range(1850, 2025)])
print(f"mine(4-mean) - author annual GMST, 1850-2024: max|d|={np.abs(d).max():.4f}, mean d={d.mean():+.4f}")
for y in (1850, 1900, 1950, 2000, 2016, 2023, 2024):
    print(y, f"mine {mean4[y]:.4f} author {au[y]:.3f}")
f = lambda a, y0, y1: np.mean([a[y] for y in range(y0, y1 + 1)])
for p in ((2015, 2024), (2005, 2014), (2005, 2024), (2011, 2020)):
    print(p, f"author-annual-avg {f(au, *p):.4f}  mine {f(mean4, *p):.4f}")
print("author 2015-24 minus 2005-14:", round(f(au, 2015, 2024) - f(au, 2005, 2014), 4))
print("author 2023-2016:", round(au[2023] - au[2016], 4))
