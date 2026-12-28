"""Independent recomputation of IGCC 2024 (Forster et al. 2025, ESSD 17, 2641) observed GMST numbers.

Method follows Supplement S7 lines 303-306: per month, latitude-weighted mean of available grid
points in each hemisphere, global = mean of the two hemispheres; annual mean needs 12 months;
each dataset rebased to its own 1850-1900 mean; final value = equal-weight mean of 4 datasets.
Usage: python -I gmst_v5fae36.py DATADIR
"""
import sys, calendar
import numpy as np
import netCDF4

D = sys.argv[1]
FILES = {
    "HadCRUT5": ("hadcrut5_mean.nc", "tas_mean", "latitude"),
    "NOAAv6": ("noaa_v6.nc", "anom", "lat"),
    "Berkeley": ("berkeley_LatLong1.nc", "temperature", "latitude"),
    "Kadow": ("kadow_mean.nc", "tas_mean", "latitude"),
}


def load(name):
    fn, var, latn = FILES[name]
    ds = netCDF4.Dataset(f"{D}/{fn}")
    x = ds.variables[var][:]
    if x.ndim == 4:
        x = x[:, 0]
    x = np.ma.masked_invalid(np.ma.asarray(x, dtype=float))
    lat = np.asarray(ds.variables[latn][:], dtype=float)
    t = ds.variables["time"]
    if name == "Berkeley":  # decimal years, mid-month
        yr = np.floor(np.asarray(t[:])).astype(int)
        mo = np.floor((np.asarray(t[:]) - yr) * 12).astype(int) + 1
    else:
        dts = netCDF4.num2date(t[:], t.units, getattr(t, "calendar", "standard"))
        yr = np.array([d.year for d in dts]); mo = np.array([d.month for d in dts])
    return x, lat, yr, mo


def monthly_global(x, lat, scheme):
    if scheme == "exact":  # exact band area (lat cells are equal width)
        dl = np.abs(lat[1] - lat[0]) / 2
        w = np.sin(np.radians(lat + dl)) - np.sin(np.radians(lat - dl))
    elif scheme == "flat":  # error injection: no latitude weighting
        w = np.ones_like(lat)
    else:
        w = np.cos(np.radians(lat))
    W = np.broadcast_to(w[None, :, None], x.shape)
    valid = ~np.ma.getmaskarray(x)
    xv = np.where(valid, np.ma.getdata(x), 0.0)
    Wv = np.where(valid, W, 0.0)

    def area_mean(sel):
        num = (xv[:, sel] * Wv[:, sel]).sum(axis=(1, 2))
        den = Wv[:, sel].sum(axis=(1, 2))
        return np.where(den > 0, num / np.where(den > 0, den, 1), np.nan)

    if scheme == "global":  # no hemispheric split
        return area_mean(np.ones_like(lat, bool))
    return 0.5 * (area_mean(lat > 0) + area_mean(lat < 0))


def annual(g, yr, mo, monthlen=False):
    out = {}
    for y in np.unique(yr):
        s = yr == y
        if s.sum() != 12 or np.isnan(g[s]).any():
            continue
        if monthlen:
            w = np.array([calendar.monthrange(int(y), int(m))[1] for m in mo[s]], float)
            out[int(y)] = float((g[s] * w).sum() / w.sum())
        else:
            out[int(y)] = float(g[s].mean())
    return out


def rebase(a):
    base = np.mean([a[y] for y in range(1850, 1901)])
    return {y: v - base for y, v in a.items()}


def pm(a, y0, y1):
    return np.mean([a[y] for y in range(y0, y1 + 1)])


def stats(a):
    return {
        "2015-2024": pm(a, 2015, 2024),
        "2005-2014": pm(a, 2005, 2014),
        "2005-2024": pm(a, 2005, 2024),
        "2011-2020": pm(a, 2011, 2020),
        "2016": a[2016], "2023": a[2023], "2024": a[2024],
    }


data = {n: load(n) for n in FILES}
results = {}
for variant in [("cos", False), ("exact", False), ("global", False), ("cos", True)]:
    scheme, ml = variant
    tag = f"{scheme}{'+monthlen' if ml else ''}"
    per = {}
    for n, (x, lat, yr, mo) in data.items():
        per[n] = rebase(annual(monthly_global(x, lat, scheme), yr, mo, ml))
    results[tag] = per
    print(f"\n### variant: {tag}")
    keys = list(stats(per["HadCRUT5"]).keys())
    S = {n: stats(per[n]) for n in per}
    print("dataset   " + " ".join(f"{k:>10}" for k in keys))
    for n in per:
        print(f"{n:9} " + " ".join(f"{S[n][k]:10.4f}" for k in keys))
    M = {k: np.mean([S[n][k] for n in per]) for k in keys}
    print(f"{'MEAN4':9} " + " ".join(f"{M[k]:10.4f}" for k in keys))
    print(f"{'rounded':9} " + " ".join(f"{round(M[k], 2):10.2f}" for k in keys))
    d = M["2015-2024"] - M["2005-2014"]
    print(f"decade step unrounded {d:.4f} -> {round(d, 2):.2f}; round-then-subtract "
          f"{round(M['2015-2024'], 2) - round(M['2005-2014'], 2):.2f}")
    d2 = M["2023"] - M["2016"]
    print(f"2023-2016 unrounded {d2:.4f} -> {round(d2, 2):.2f}; round-then-subtract "
          f"{round(M['2023'], 2) - round(M['2016'], 2):.2f}")
    print(f"2015-2024 minus 2011-2020: {M['2015-2024'] - M['2011-2020']:.4f}")
    r = [S[n]["2024"] for n in per]
    print(f"2024 range over datasets {min(r):.4f} .. {max(r):.4f}")
    print("2023-2016 per dataset: " + ", ".join(f"{n} {S[n]['2023'] - S[n]['2016']:.4f}" for n in per))

# Positive control: Met Office published HadCRUT5 global annual (1961-1990 anomalies, hemispheric mean)
mo_csv = np.genfromtxt(f"{D}/hadcrut5_global_annual.csv", delimiter=",", skip_header=1)
x, lat, yr, mo = data["HadCRUT5"]
mine = annual(monthly_global(x, lat, "cos"), yr, mo)
diffs = [mine[int(r[0])] - r[1] for r in mo_csv if int(r[0]) in mine]
print(f"\nControl HadCRUT5 vs Met Office annual csv: n={len(diffs)}, max|diff|={np.max(np.abs(diffs)):.5f}")
# Positive control: Kadow published global annual mean file (method unknown; report diff)
k = netCDF4.Dataset(f"{D}/kadow_global_annual.nc")
kv = np.asarray(k.variables["tas_mean"][:]).ravel()
x, lat, yr, mo = data["Kadow"]
for sch in ("cos", "global"):
    mk = annual(monthly_global(x, lat, sch), yr, mo)
    dk = [mk[1850 + i] - kv[i] for i in range(len(kv)) if 1850 + i in mk]
    print(f"Control Kadow ({sch}) vs Kadow global annual file: n={len(dk)}, max|diff|={np.max(np.abs(dk)):.5f}")
# Negative controls (error injection): each should move a headline number
x, lat, yr, mo = data["HadCRUT5"]
base = stats(rebase(annual(monthly_global(x, lat, "cos"), yr, mo)))
noW = monthly_global(x, lat, "flat")
inj = {
    "no lat weighting": stats(rebase(annual(noW, yr, mo))),
    "baseline 1850-1899": None,
    "baseline 1961-1990 (no rebase)": stats(annual(monthly_global(x, lat, "cos"), yr, mo)),
}
a = annual(monthly_global(x, lat, "cos"), yr, mo)
b = np.mean([a[y] for y in range(1850, 1900)])
inj["baseline 1850-1899"] = stats({y: v - b for y, v in a.items()})
print("\nError injection on HadCRUT5 (shift vs correct, 2015-2024 / 2024):")
for kname, s in inj.items():
    print(f"  {kname:32} {s['2015-2024'] - base['2015-2024']:+.4f} / {s['2024'] - base['2024']:+.4f}")
print("\nYears available:", {n: (min(rebase(annual(monthly_global(*data[n][:2], 'cos'), *data[n][2:]))),
                               max(rebase(annual(monthly_global(*data[n][:2], 'cos'), *data[n][2:])))) for n in data})
