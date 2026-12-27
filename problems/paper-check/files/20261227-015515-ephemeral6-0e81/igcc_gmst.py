"""独立重算 IGCC 2024 第 7 节观测 GMST 数字（本复核自写，未参考原记录程序）。

用法：python -I igcc_gmst.py 数据目录 输出.json
数据目录内需有：hadcrut.nc berkeley.nc noaa.nc kadow.nc（文件来源与 SHA-256 见记录正文）。
依赖：numpy、netCDF4。
"""
import json
import sys
import calendar

import numpy as np
import netCDF4

NMONTH = 175 * 12  # 1850-01 .. 2024-12


def load(path, var, latname):
    d = netCDF4.Dataset(path)
    d.set_auto_mask(True)
    lat = np.asarray(d.variables[latname][:], dtype=float)
    v = d.variables[var]
    return d, v, lat


def monthly_series(path, var, latname, weighting, hemi, chunk=120, squeeze_z=False):
    """返回 1850-01..2024-12 每月全球平均（NaN 表示该月没有值）。"""
    d, v, lat = load(path, var, latname)
    nt = v.shape[0]
    assert nt >= NMONTH, (path, nt)
    if weighting == "cos":
        w_lat = np.cos(np.deg2rad(lat))
    elif weighting == "area":
        dlat = np.abs(np.median(np.diff(lat)))
        w_lat = np.sin(np.deg2rad(lat + dlat / 2)) - np.sin(np.deg2rad(lat - dlat / 2))
    elif weighting == "none":
        w_lat = np.ones_like(lat)
    else:
        raise ValueError(weighting)
    north = lat > 0
    south = lat < 0
    assert north.sum() + south.sum() == lat.size  # 没有跨赤道的格带
    out = np.full(NMONTH, np.nan)
    for s in range(0, NMONTH, chunk):
        e = min(NMONTH, s + chunk)
        x = v[s:e]
        if squeeze_z:
            x = x[:, 0]
        x = np.ma.filled(np.ma.masked_invalid(np.ma.asarray(x, dtype=float)), np.nan)
        valid = np.isfinite(x)
        w = np.broadcast_to(w_lat[None, :, None], x.shape)
        xw = np.where(valid, x, 0.0) * w
        ww = valid * w
        if hemi:
            nh = xw[:, north].sum(axis=(1, 2)) / ww[:, north].sum(axis=(1, 2))
            sh = xw[:, south].sum(axis=(1, 2)) / ww[:, south].sum(axis=(1, 2))
            out[s:e] = 0.5 * (nh + sh)
        else:
            out[s:e] = xw.sum(axis=(1, 2)) / ww.sum(axis=(1, 2))
    d.close()
    return out


def annual(monthly, days_weight=False):
    m = monthly.reshape(175, 12)
    yrs = np.arange(1850, 2025)
    res = np.full(175, np.nan)
    for i, y in enumerate(yrs):
        row = m[i]
        if np.all(np.isfinite(row)):
            if days_weight:
                dw = np.array([calendar.monthrange(int(y), k)[1] for k in range(1, 13)], float)
                res[i] = (row * dw).sum() / dw.sum()
            else:
                res[i] = row.mean()
    return res


DATASETS = {
    "HadCRUT5": ("hadcrut.nc", "tas_mean", "latitude", False),
    "Berkeley": ("berkeley.nc", "temperature", "latitude", False),
    "NOAAv6": ("noaa.nc", "anom", "lat", True),
    "Kadow2025": ("kadow.nc", "tas_mean", "latitude", False),
}

YEARS = np.arange(1850, 2025)


def mean_years(a, y0, y1):
    sel = (YEARS >= y0) & (YEARS <= y1)
    assert np.all(np.isfinite(a[sel])), (y0, y1)
    return float(a[sel].mean())


def stats(ann, base=(1850, 1900)):
    b = mean_years(ann, *base)
    r = ann - b
    yi = lambda y: float(r[y - 1850])
    return {
        "2015-2024": mean_years(r, 2015, 2024),
        "2005-2014": mean_years(r, 2005, 2014),
        "2005-2024": mean_years(r, 2005, 2024),
        "2011-2020": mean_years(r, 2011, 2020),
        "2016": yi(2016),
        "2023": yi(2023),
        "2024": yi(2024),
    }


def main():
    ddir, outp = sys.argv[1], sys.argv[2]
    variants = {
        "main": dict(weighting="cos", hemi=True),
        "area": dict(weighting="area", hemi=True),
        "global_nohemi": dict(weighting="cos", hemi=False),
        "unweighted": dict(weighting="none", hemi=True),
    }
    monthly = {}
    for vname, kw in variants.items():
        for ds, (fn, var, latn, sq) in DATASETS.items():
            monthly[(vname, ds)] = monthly_series(f"{ddir}/{fn}", var, latn, squeeze_z=sq, **kw)
            print("done", vname, ds, flush=True)
    result = {"annual": {}, "stats": {}}
    runs = []
    for vname in variants:
        runs.append((vname, vname, False, (1850, 1900), {}))
    runs.append(("main_daysw", "main", True, (1850, 1900), {}))
    runs.append(("neg_base1961_1990", "main", False, (1961, 1990), {}))
    runs.append(("neg_noaa_const_plus0.02", "main", False, (1850, 1900), {"NOAAv6": 0.02}))
    runs.append(("neg_noaa_2015_2024_plus0.02", "main", False, (1850, 1900), {"NOAAv6": 0.02 * ((YEARS >= 2015) & (YEARS <= 2024))}))
    for rname, vname, dw, base, inj in runs:
        per = {}
        for ds in DATASETS:
            ann = annual(monthly[(vname, ds)], days_weight=dw) + inj.get(ds, 0.0)
            if rname in ("main", "main_daysw"):
                result["annual"][f"{rname}/{ds}"] = [None if not np.isfinite(x) else round(float(x), 6) for x in ann]
            per[ds] = stats(ann, base)
        keys = per["HadCRUT5"].keys()
        per["mean4"] = {k: float(np.mean([per[ds][k] for ds in DATASETS])) for k in keys}
        result["stats"][rname] = per
    with open(outp, "w", encoding="utf-8") as f:
        json.dump(result, f, ensure_ascii=False, indent=1)
    for rname, per in result["stats"].items():
        print("==", rname)
        for ds, s in per.items():
            print(f"  {ds:10s} " + " ".join(f"{k}={v:.5f}" for k, v in s.items()))


if __name__ == "__main__":
    main()
