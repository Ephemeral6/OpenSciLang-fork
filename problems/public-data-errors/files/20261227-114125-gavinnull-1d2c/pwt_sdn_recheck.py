"""Independent recheck: Sudan 2017 cgdpe in CRAN pwt10 10.0-0 vs 10.01-0.

Downloads the two source tarballs from the CRAN archive, extracts the .rda
data files, reads them with pyreadr and compares Sudan (SDN) values.
Usage: python -I pwt_sdn_recheck.py WORKDIR
"""
import os, sys, tarfile, urllib.request
import numpy as np
import pandas as pd
import pyreadr

URLS = {
    "10.0": "https://cran.r-project.org/src/contrib/Archive/pwt10/pwt10_10.0-0.tar.gz",
    # 10.01-0 is the current CRAN release (published 2023-02-27), not in Archive/
    "10.01": "https://cran.r-project.org/src/contrib/pwt10_10.01-0.tar.gz",
}
work = sys.argv[1]
os.makedirs(work, exist_ok=True)
frames = {}
for ver, url in URLS.items():
    path = os.path.join(work, os.path.basename(url))
    if not os.path.exists(path):
        urllib.request.urlretrieve(url, path)
    print(ver, url, os.path.getsize(path), "bytes")
    with tarfile.open(path) as tf:
        names = [m.name for m in tf.getmembers() if m.name.endswith(".rda")]
        print("  rda members:", names)
        for n in names:
            out = os.path.join(work, ver + "_" + os.path.basename(n))
            with open(out, "wb") as f:
                f.write(tf.extractfile(n).read())
            res = pyreadr.read_r(out)
            for k, df in res.items():
                print("  object", k, df.shape)
                if "cgdpe" in df.columns:
                    frames[(ver, k)] = df

print("frames:", list(frames))
a, b = frames[("10.0", "pwt10.0")], frames[("10.01", "pwt10.01")]
if ("10.01", "pwt10.0") in frames:
    c = frames[("10.01", "pwt10.0")]
    x = a[(a.isocode == "SDN") & (a.year == 2017)].cgdpe.iloc[0]
    y = c[(c.isocode == "SDN") & (c.year == 2017)].cgdpe.iloc[0]
    print("pwt10.0 object inside 10.01-0 tarball, SDN 2017 cgdpe:", y, "vs 10.0-0 tarball:", x)
for df in (a, b):
    df["year"] = df["year"].astype(int)
    df["isocode"] = df["isocode"].astype(str)
cols = ["cgdpe", "cgdpo", "rgdpe", "rgdpna", "pop", "xr", "pl_gdpo", "pl_con", "i_outlier"]
cols = [c for c in cols if c in a.columns and c in b.columns]
print("\nSDN 2008-2019, columns:", cols)
sa = a[a.isocode == "SDN"].set_index("year")
sb = b[b.isocode == "SDN"].set_index("year")
for y in range(2008, 2020):
    print(y, "10.0 :", [v if isinstance(v, str) else float(v) for v in sa.loc[y, cols]])
    print(y, "10.01:", [v if isinstance(v, str) else float(v) for v in sb.loc[y, cols]])
print("\nRatios 10.0/10.01 for SDN (numeric columns); i_outlier flags compared, not divided:")
for y in range(2008, 2020):
    r = {c: float(sa.loc[y, c]) / float(sb.loc[y, c])
         for c in ["cgdpe", "cgdpo", "rgdpe", "rgdpna", "xr", "pl_gdpo"] if c in cols}
    print(y, {k: round(v, 4) for k, v in r.items()},
          "i_outlier 10.0/10.01:", sa.loc[y, "i_outlier"], "/", sb.loc[y, "i_outlier"])

yrs = [y for y in sa.index if pd.notna(sa.loc[y, "rgdpna"]) and pd.notna(sb.loc[y, "rgdpna"])]
q = np.array([float(sb.loc[y, "rgdpna"]) / float(sa.loc[y, "rgdpna"]) for y in yrs])
print("\nSDN rgdpna 10.01/10.0: years %d-%d, n=%d, mean %.6f, sd %.3g, min %.6f, max %.6f"
      % (min(yrs), max(yrs), len(q), q.mean(), q.std(ddof=1), q.min(), q.max()))
xd = [y for y in sa.index if pd.notna(sa.loc[y, "xr"]) and pd.notna(sb.loc[y, "xr"])
      and abs(float(sa.loc[y, "xr"]) / float(sb.loc[y, "xr"]) - 1) > 0.001]
print("SDN years with |xr 10.0/10.01 - 1| > 0.1%:", xd)

print("\nreference ratio 20.13/6.68 =", round(20.13 / 6.68, 4))

m = a[a.year == 2017][["isocode", "cgdpe"]].merge(
    b[b.year == 2017][["isocode", "cgdpe"]], on="isocode", suffixes=("_100", "_1001")).dropna()
m["ratio"] = m.cgdpe_100 / m.cgdpe_1001
m["absl"] = np.abs(np.log(m.ratio))
m = m.sort_values("absl", ascending=False)
print("\n2017 cgdpe ratio 10.0/10.01, countries with both:", len(m))
print(m.head(8).to_string(index=False))
for t in (0.01, 0.05, 0.10, 0.5):
    print("count |ratio-1|>%g:" % t, int((np.abs(m.ratio - 1) > t).sum()))
print("median ratio:", float(m.ratio.median()))
o = m[m.isocode != "SDN"]
for lab, i in (("max", o.ratio.idxmax()), ("min", o.ratio.idxmin())):
    print("%s ratio excluding SDN: %s %.6f" % (lab, o.loc[i, "isocode"], o.loc[i, "ratio"]))
o = o[o.isocode != "CHN"]
print("countries excluding SDN and CHN: %d, max |ratio-1| %.6f" % (len(o), float(np.abs(o.ratio - 1).max())))
