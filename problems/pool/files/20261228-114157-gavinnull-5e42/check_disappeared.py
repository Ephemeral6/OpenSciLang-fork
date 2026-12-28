"""Independent check of Mannerfelt et al. (2022, TC 16, 3249), Sect. 5.2 "disappeared glaciers".

Inputs (public, unmodified):
  SGI_1931.shp   from Zenodo 10.5281/zenodo.6675912, level_1-glacier_outlines-SGI_1931.zip (EPSG:21781)
  SGI_2016_glaciers.shp from GLAMOS inventory_sgi2016_r2020.zip (EPSG:2056)
  level_8-glacier_wise_results-glacier_wise_results.csv (same Zenodo record)
  optional: directory holding ch_swisstopo_CHENyx06a.tif (cdn.proj.org) as 4th argument
Usage: python -I check_disappeared.py SGI_1931.shp SGI_2016_glaciers.shp results.csv [GRID_DIR]
Libraries: shapely 2.2.0 (GEOS 3.14.1), pyproj 3.8.0, pyshp 3.2.0.
"""
import csv
import sys

import pyproj
import shapefile
from shapely import affinity
from shapely.geometry import shape
from shapely.ops import transform
from shapely.strtree import STRtree
from shapely.validation import make_valid

s31, s16, res = sys.argv[1:4]
grid = sys.argv[4] if len(sys.argv) > 4 else None
rows = {r["SGI"]: r for r in csv.DictReader(open(res, newline="", encoding="utf-8-sig"))}


def geoms(p):
    return [(sr.record[0], shape(sr.shape.__geo_interface__)) for sr in shapefile.Reader(p).iterShapeRecords()]


old, new = geoms(s31), [g for _, g in geoms(s16)]
print("polygons 1931/2016:", len(old), len(new), " CSV rows:", len(rows))
print("sum SGI2016 area km2:", round(sum(g.area for g in new) / 1e6, 3),
      " sum CSV end_area km2:", round(sum(float(r["end_area"]) for r in rows.values()) / 1e6, 3),
      " rows with ',' in sgi_2016_ids:", sum("," in r["sgi_2016_ids"] for r in rows.values()))
tree = STRtree(new)
if grid:
    pyproj.network.set_network_enabled(False)
    pyproj.datadir.append_data_dir(grid)
tr = pyproj.Transformer.from_crs("EPSG:21781", "EPSG:2056", always_xy=True, allow_ballpark=not grid)
print("transform:", tr.description, "| accuracy m:", tr.accuracy)

dt = {k: float(r["end_year"]) - float(r["start_year"]) for k, r in rows.items()}
rate = {k: float(r["dh"]) * float(r["start_area"]) / 1e9 for k, r in rows.items()}  # Eq. (3), km3/a
L85 = {k: -85 * v for k, v in rate.items()}                                         # loss, uniform 85 a
Ldt = {k: -dt[k] * v for k, v in rate.items()}                                      # loss, own period
blank = {k for k, r in rows.items() if not r["sgi_2016_ids"].strip()}
print("blank sgi_2016_ids == (end_area==0):", blank == {k for k, r in rows.items() if float(r["end_area"]) == 0})

for label, f in (("grid/pyproj", lambda g: transform(tr.transform, g)),
                 ("offset +2e6/+1e6", lambda g: affinity.translate(g, 2e6, 1e6))):
    q, near, ninv = {}, set(), 0
    for k, g in old:
        p = f(g)
        if not p.is_valid:
            ninv += 1
            p = make_valid(p)
        q[k] = max((new[i].intersection(p).area for i in tree.query(p)), default=0.0)
        if q[k] == 0 and any(new[i].distance(p) <= 7.9 for i in tree.query(p.buffer(7.9))):
            near.add(k)
    gone = {k for k in q if q[k] == 0}
    filled = {k for k in gone if float(rows[k]["gaps_percent"]) == 100}
    print(f"\n[{label}] invalid after transform: {ninv}")

    def rep(name, s):
        a = sum(float(rows[k]["start_area"]) for k in s) / 1e6
        v, w = sum(L85[k] for k in s), sum(Ldt[k] for k in s)
        print(f"  {name:22s} n={len(s):5d} A0={a:9.4f} km2 | 85a: {v:8.5f} km3 {100*v/sum(L85.values()):8.4f} % "
              f"| own dt: {w:8.5f} km3 {100*w/sum(Ldt.values()):8.4f} %")

    rep("all", set(rows))
    rep("blank 2016 id", blank)
    rep("q=0", gone)
    rep("blank but q>0", blank - gone)
    rep("q=0 but id present", gone - blank)
    rep("q=0, dist>7.9 m", gone - near)
    rep("q<=1 m2", {k for k in q if q[k] <= 1})
    rep("q=0, gaps<100%", gone - filled)
    rep("q=0 with B32-11/13 swap", gone ^ {"B32-11", "B32-13"})
    print(f"  near<=7.9 m: {len(near)}  gaps=100% in q=0: {len(filled)}  dh>0 in q=0: {sum(float(rows[k]['dh']) > 0 for k in gone)}")
    for k in ("A51e-11", "B52-36", "B32-11", "B32-13"):
        print(f"  {k}: q={q[k]:.5f} m2 blank={k in blank} near={k in near} dh={rows[k]['dh']}")
    md = lambda s: sum(rate[k] for k in s) * 1e9 / sum(float(rows[k]["start_area"]) for k in s)
    print(f"  area-weighted dh: all {md(rows):.4f} m/a, q=0 {md(gone):.4f} m/a, ratio {md(gone)/md(rows):.3f}")
