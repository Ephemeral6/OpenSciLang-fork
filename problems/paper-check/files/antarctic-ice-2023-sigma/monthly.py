"""Table 1 and the July-2023 numbers of Gilbert & Holmes (2024) from NSIDC monthly files.

Usage: python monthly.py S_06.csv S_07.csv S_08.csv [label]
(Sea Ice Index G02135 monthly southern extent files, one per month.)
"""
import sys
import pandas as pd


def load(path):
    t = pd.read_csv(path, skipinitialspace=True)
    t.columns = [c.strip() for c in t.columns]
    t = t[t["extent"] > 0]           # -9999 marks missing months
    return pd.Series(t["extent"].values, index=t["year"].values)


def main():
    jun, jul, aug = (load(p) for p in sys.argv[1:4])
    label = sys.argv[4] if len(sys.argv) > 4 else ""
    print(f"== monthly files {label}")
    df = pd.concat({"jun": jun, "jul": jul, "aug": aug}, axis=1).loc[1979:2023]
    print(f"2023: Jun {df.loc[2023, 'jun']:.2f} Jul {df.loc[2023, 'jul']:.2f} Aug {df.loc[2023, 'aug']:.2f} "
          "(paper: 11.0 / 13.5 (13.49) / 15.5)")
    for lab, y0, y1 in [("1981-2010", 1981, 2010), ("1979-2022", 1979, 2022), ("1991-2020", 1991, 2020)]:
        b = df.loc[y0:y1, "jul"].mean()
        a = df.loc[2023, "jul"] - b
        print(f"July {lab} mean {b:.3f}: 2023 anomaly {a:.3f} ({100 * a / b:.2f}%)"
              "  (paper: 15.2% below; 'missing' 2.47 vs 1981-2010)")
    jja = df.mean(axis=1)
    base = jja.loc[1981:2010].mean()
    top = jja.sort_values().head(6)
    print(f"[Table 1] JJA = mean of the three monthly extents; 1981-2010 base {base:.6f}")
    for y, v in top.items():
        print(f"  {y}: {v:.6f} ({v - base:+.6f})")
    print("  paper: 2023 13.34/-2.34; 2022 14.75/-0.93; 2002 14.95/-0.73; 2017 14.97/-0.71; 1986 15.00/-0.69")
    anom = jja - base
    others = anom.drop(2023)
    big = others.abs().idxmax()
    print(f"  largest positive anomaly {anom.idxmax()} {anom.max():+.3f}; "
          f"largest |anomaly| other than 2023: {big} {others[big]:+.3f}")
    print(f"  2023 anomaly / largest other negative anomaly ({others.idxmin()}): "
          f"{anom.loc[2023] / others.min():.2f}; "
          f"|2023 anomaly| / largest other |anomaly|: {abs(anom.loc[2023]) / abs(others[big]):.2f} "
          "(paper: 'negative anomaly ... twice as large as any other JJA')")
    n_below = int((jja < 15.5).sum())
    print(f"  JJA 1966 (15.5, Nimbus) would rank {n_below + 1} lowest among 1979-2023 "
          f"({n_below} years below 15.5; paper: '16th')")


if __name__ == "__main__":
    main()
