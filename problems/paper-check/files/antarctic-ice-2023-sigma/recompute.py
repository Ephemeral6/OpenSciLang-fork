"""Recompute the Antarctic sea-ice numbers in Gilbert & Holmes (2024), Weather 79:46-51.

Inputs: NSIDC Sea Ice Index (G02135) daily southern-hemisphere extent CSV and the
NSIDC 1981-2010 daily climatology CSV.
Usage: python recompute.py DAILY.csv CLIM.csv [label]
Only numpy and pandas are used.
"""
import sys
import numpy as np
import pandas as pd


def load_daily(path):
    df = pd.read_csv(path, skiprows=[1], skipinitialspace=True, usecols=[0, 1, 2, 3])
    df.columns = ["y", "m", "d", "ext"]
    s = pd.Series(df["ext"].values.astype(float),
                  index=pd.to_datetime(dict(year=df.y, month=df.m, day=df.d)))
    s = s[~s.index.duplicated()]
    return s.asfreq("D")  # gaps (alternate days before 1987, Dec 1987-Jan 1988) become NaN


def smooth(s, how):
    if how == "interp_centred":      # linear infill, then centred 5-day mean
        return s.interpolate(limit_area="inside").rolling(5, center=True).mean()
    if how == "interp_trailing":     # linear infill, then trailing 5-day mean (NSIDC style)
        return s.interpolate(limit_area="inside").rolling(5).mean()
    if how == "raw_centred":         # mean of the available days in a centred window
        return s.rolling(5, center=True, min_periods=1).mean()
    if how == "raw_trailing":
        return s.rolling(5, min_periods=1).mean()
    raise ValueError(how)


def doy_key(idx):
    # NSIDC convention: day-of-year 1..366 (leap years shift by one after Feb 28)
    return idx.dayofyear


def clim_from(x, y0, y1):
    sel = x[(x.index.year >= y0) & (x.index.year <= y1)].dropna()
    g = sel.groupby(doy_key(sel.index))
    return g.mean(), g.std(ddof=1)


def zstats(x, mean, sd, year=2023):
    jja = x[(x.index.year == year) & (x.index.month.isin([6, 7, 8]))]
    k = doy_key(jja.index)
    z = (jja.values - mean.reindex(k).values) / sd.reindex(k).values
    z = pd.Series(z, index=jja.index)
    i = z.idxmin()
    return z.mean(), z.min(), i.date(), np.nanmean(sd.reindex(k).values), \
        (jja.values - mean.reindex(k).values).mean() / np.nanmean(sd.reindex(k).values)


def main():
    daily, climf = sys.argv[1], sys.argv[2]
    label = sys.argv[3] if len(sys.argv) > 3 else daily
    s = load_daily(daily)
    nc = pd.read_csv(climf, skiprows=1, skipinitialspace=True)
    nc.columns = [c.strip() for c in nc.columns]
    nmean = pd.Series(nc["Average Extent"].values, index=nc["DOY"].astype(int).values)
    nsd = pd.Series(nc["Std Deviation"].values, index=nc["DOY"].astype(int).values)
    print(f"== {label}: daily obs to {s.dropna().index.max().date()}")

    # Paper Table 2. Columns: mean daily z over JJA 2023 | min z (date) | mean sigma over JJA
    # | JJA-mean anomaly / mean sigma (alternative definition)
    print("\n[Table 2] baseline | smoothing | mean z | min z (date) | mean sd | anom/mean sd")
    print("  paper: NSIDC clim -5.86 (sd 0.41); 1981-2010 -6.01 (0.40); "
          "1991-2020 -4.99 (0.50); 1979-2022 -4.77 (0.51); min -7.15 on 2023-07-25")
    for how in ["interp_centred", "interp_trailing", "raw_centred", "raw_trailing"]:
        x = smooth(s, how)
        r = zstats(x, nmean, nsd)
        print(f"  NSIDC clim file | {how:15s} | {r[0]:6.2f} | {r[1]:6.2f} ({r[2]}) | {r[3]:.2f} | {r[4]:6.2f}")
        for y0, y1 in [(1981, 2010), (1991, 2020), (1979, 2022)]:
            m, sd = clim_from(x, y0, y1)
            r = zstats(x, m, sd)
            print(f"  {y0}-{y1}       | {how:15s} | {r[0]:6.2f} | {r[1]:6.2f} ({r[2]}) | {r[3]:.2f} | {r[4]:6.2f}")

    # Shape of the trough: daily z (centred 5-day mean vs NSIDC file), 21-29 July 2023
    w = smooth(s, "interp_centred")["2023-07-21":"2023-07-29"]
    k = doy_key(w.index)
    z = (w.values - nmean.reindex(k).values) / nsd.reindex(k).values
    print("  z, 21-29 Jul 2023 (centred, NSIDC file): "
          + " ".join(f"{t.day}:{v:.2f}" for t, v in zip(w.index, z)))

    # Own 1981-2010 climatology of the (trailing / centred) 5-day mean vs NSIDC file
    for how in ["interp_centred", "interp_trailing", "raw_trailing"]:
        m, sd = clim_from(smooth(s, how), 1981, 2010)
        dm = (m.reindex(nmean.index) - nmean).abs().max()
        ds = (sd.reindex(nsd.index) - nsd).abs().max()
        print(f"  own 1981-2010 clim ({how}) vs NSIDC file: max|d mean| {dm:.3f}, max|d sd| {ds:.3f}")

    # Climatological min / max (paper: 2.88 and 18.57 mn km2)
    print(f"\n[clim min/max] NSIDC file: min {nmean.min():.2f} (DOY {nmean.idxmin()}), "
          f"max {nmean.max():.2f} (DOY {nmean.idxmax()}); paper 2.88 / 18.57")
    for how in ["interp_centred", "interp_trailing"]:
        m, _ = clim_from(smooth(s, how), 1981, 2010)
        print(f"  own ({how}): min {m.min():.2f} (DOY {m.idxmin()}), max {m.max():.2f} (DOY {m.idxmax()})")

    # Table 1: JJA mean extent and anomaly vs 1981-2010 JJA mean
    print("\n[Table 1] paper: 2023 13.34/-2.34; 2022 14.75/-0.93; 2002 14.95/-0.73; "
          "2017 14.97/-0.71; 1986 15.00/-0.69")
    for how in ["daily_interp", "daily_raw", "interp_centred", "interp_trailing", "monthly_of_daily"]:
        if how == "daily_interp":
            x = s.interpolate(limit_area="inside")
        elif how == "daily_raw":
            x = s
        elif how == "monthly_of_daily":
            mm = s.interpolate(limit_area="inside").resample("MS").mean()
            mm = mm[mm.index.month.isin([6, 7, 8])]
            jja = mm.groupby(mm.index.year).mean()
        else:
            x = smooth(s, how)
        if how != "monthly_of_daily":
            xx = x[x.index.month.isin([6, 7, 8])].dropna()
            jja = xx.groupby(xx.index.year).mean()
        jja = jja[(jja.index >= 1979) & (jja.index <= 2023)]
        base = jja[(jja.index >= 1981) & (jja.index <= 2010)].mean()
        top = jja.sort_values().head(6)
        txt = "; ".join(f"{y} {v:.2f}/{v - base:+.2f}" for y, v in top.items())
        print(f"  {how:16s} base {base:.2f} | {txt}")

    # Monthly 2023 values and July anomaly (paper: Jun 11.0, Jul 13.5 (13.49, 15.2% below,
    # 'missing' 2.47), Aug 15.5)
    mm = s.interpolate(limit_area="inside").resample("MS").mean()
    jul = mm[mm.index.month == 7]
    jb = jul[(jul.index.year >= 1981) & (jul.index.year <= 2010)].mean()
    j23 = jul[jul.index.year == 2023].iloc[0]
    print(f"\n[monthly, mean of daily] 2023 Jun {mm['2023-06-01']:.2f} Jul {j23:.2f} "
          f"Aug {mm['2023-08-01']:.2f}; Jul 1981-2010 mean {jb:.2f}; "
          f"Jul anomaly {j23 - jb:.2f} ({100 * (j23 - jb) / jb:.1f}%)")
    print(f"  paper-internal: 13.49 at -15.2% implies clim {13.49 / 0.848:.2f}, gap "
          f"{13.49 / 0.848 - 13.49:.2f}; gap 2.47 implies {100 * 2.47 / (13.49 + 2.47):.1f}%")

    # January-March minimum 2022 and 2023 (paper: 1.79 in Feb 2023, 10% below 2022, which was < 2)
    for how in ["daily_raw", "interp_centred", "interp_trailing"]:
        x = s if how == "daily_raw" else smooth(s, how)
        out = []
        for y in (2022, 2023):
            xy = x[(x.index.year == y) & (x.index.month <= 3)]
            out.append((xy.min(), xy.idxmin().date()))
        print(f"  [Jan-Mar min] {how:15s} 2022 {out[0][0]:.3f} ({out[0][1]}), "
              f"2023 {out[1][0]:.3f} ({out[1][1]}), ratio-1 {100 * (out[1][0] / out[0][0] - 1):.1f}%")


if __name__ == "__main__":
    main()
