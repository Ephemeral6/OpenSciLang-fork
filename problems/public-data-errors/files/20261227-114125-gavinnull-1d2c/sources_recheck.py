"""Source checks for Sudan 2017 PWT revision: package dates, PWT 10.0 changelog,
WDI exchange rates and the ICP 2017 market exchange rate (World Bank API source 78).
Run after pwt_sdn_recheck.py (reuses the downloaded tarballs).
Usage: python -I sources_recheck.py WORKDIR   (needs pypdf)
"""
import io, json, re, sys, tarfile, urllib.request
from pypdf import PdfReader

w = sys.argv[1]
UA = {"User-Agent": "Mozilla/5.0 (verification script)"}


def get(url):
    with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=60) as r:
        return r.read()


print("== CRAN package DESCRIPTION dates and NEWS ==")
for t in ["pwt10_10.0-0.tar.gz", "pwt10_10.01-0.tar.gz"]:
    with tarfile.open(f"{w}/{t}") as tf:
        d = tf.extractfile("pwt10/DESCRIPTION").read().decode()
        print(t, [l for l in d.splitlines() if l.startswith(("Version", "Packaged", "Date/Publication"))])
        if "10.01" in t:
            print(tf.extractfile("pwt10/NEWS.md").read().decode()[:420])

print("== PWT 10.0 changelog: entries mentioning Sudan or China ==")
pdf = get("https://www.rug.nl/ggdc/docs/pwt100-changelog.pdf")
txt = " ".join(p.extract_text() or "" for p in PdfReader(io.BytesIO(pdf)).pages)
for e in re.split(r"- Update to PWT 10\.0:", re.sub(r"\s+", " ", txt))[1:]:
    if re.search(r"Sudan|CHN|China", e):
        print("*", e.strip()[:700])

print("== WDI, Sudan ==")
wdi = {}
for ind in ["PA.NUS.FCRF", "PA.NUS.ATLS"]:
    d = json.loads(get(f"https://api.worldbank.org/v2/country/SDN/indicator/{ind}?format=json&date=2008:2019"))
    wdi[ind] = {int(x["date"]): x["value"] for x in d[1]}
    print(ind, d[1][0]["indicator"]["value"], "lastupdated", d[0].get("lastupdated"),
          sorted(wdi[ind].items()))

print("== PA.NUS.FCRF vs xr in pwt10.0 (10.0-0 tarball), Sudan 2008-2019 ==")
import pyreadr
p0 = pyreadr.read_r(f"{w}/10.0_pwt10.0.rda")["pwt10.0"]
p0 = p0[p0.isocode.astype(str) == "SDN"]
xr = dict(zip(p0.year.astype(int), p0.xr.astype(float)))
for y in range(2008, 2020):
    v, p = wdi["PA.NUS.FCRF"].get(y), xr[y]
    print(y, "WDI", repr(v), "PWT10.0", repr(p),
          "IDENTICAL" if v == p else "rel.diff %.4g" % ((p - v) / v) if v else "WDI missing")

print("== ICP 2017 (WB API source 78), Sudan 2017, series SP.EXCHG.RATE.ICP ==")
d = json.loads(get("https://api.worldbank.org/v2/sources/78/country/SDN/series/SP.EXCHG.RATE.ICP/time/YR2017?format=json"))
print("lastupdated", d.get("lastupdated"))
rows = d["source"]["data"]
print("classifications returned:", len(rows), "null values:", sum(r["value"] is None for r in rows))
for r in rows:
    cl = [v for v in r["variable"] if v["concept"] == "Classification"][0]
    if r["value"] is not None:
        print(cl["id"], "|", cl["value"], "|", r["value"])
        if cl["id"] == "EXR":
            f17 = wdi["PA.NUS.FCRF"][2017]
            print("EXR / WDI official 2017 (%r) =" % f17, round(r["value"] / f17, 5))
