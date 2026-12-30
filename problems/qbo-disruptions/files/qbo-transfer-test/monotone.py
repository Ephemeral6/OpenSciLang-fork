"""Finite dominance tests, in units of 1e-10 m/s on the displayed table."""
from decimal import Decimal
from itertools import combinations
from pathlib import Path
import sys
from profiles import SG, read, write


SCALE = 10**10
M1, LATE, M2 = "2015-12", "2016-01", "2019-12"
AXES = [("B",), ("T",), ("B","T"), ("B","D"), ("B","D","W"),
        ("top","bottom","D"), ("u30","u50","W","D")]


def coords(r):
    x = {k: int(Decimal(r[k])*SCALE) for k in ("B", "T", "u30", "u40", "u50")}
    x.update(D=x["T"]-x["B"], W=-x["u40"], top=x["u30"]-x["u40"], bottom=x["u50"]-x["u40"])
    return x


def margin(a, b, keys):
    return min(b[k]-a[k] for k in keys)


def test(folder, out):
    parts = {}
    for field in ("eligible", "issue"):
        parts[field] = {m: {} for m in (M1, LATE, M2)}
        for r in read(folder/"primary.csv"):
            m, name = r["month"], r["station"]
            if m in parts[field] and name != SG and r[field] == "1":
                parts[field][m][name] = coords(r)
    details, summary, reach, grids = [], [], [], []
    for field, data in parts.items():
        janset = sorted(data[LATE])
        n = len(janset)
        for m, rows in data.items():
            for name, values in rows.items():
                grids.append(dict(pool=field, month=m, station=name, **{k:v/SCALE for k,v in values.items()}))
        for keys in AXES:
            tag = "+".join(keys)
            graphs = []
            for allow in range(n+1):
                best = [0, 0]
                possible = 0
                min_total = []
                for omitted in combinations(janset, n-allow):
                    counts, quantiles = [], []
                    info = dict(pool=field, axes=tag, allowed_jan=allow, unflagged=" ".join(omitted))
                    for m in [M1, M2]:
                        targets = data[m]
                        need = len(targets)//2+1
                        if omitted:
                            critical = sorted((max(margin(x, data[LATE][s], keys) for s in omitted), name)
                                              for name, x in targets.items())
                            possible_names = [name for val, name in critical if val < 0]
                            z = critical[need-1][0]
                            quantiles.append(z)
                            info["margin"+m[:4]] = z/SCALE
                        else:
                            possible_names = list(targets)
                        counts.append(len(possible_names))
                        if allow == n//2 and keys == ("B","D"):
                            info["stations"+m[:4]] = " ".join(possible_names)
                    ok = int(all(v > len(data[m])//2 for v, m in zip(counts, (M1, M2))))
                    possible += ok
                    best = [max(a, b) for a, b in zip(best, counts)]
                    if omitted:
                        min_total.append(quantiles+[max(quantiles)])
                    if allow == n//2:
                        info.update(first=counts[0], second=counts[1], both=ok)
                        details.append(info)
                row = dict(pool=field, axes=tag, n15=len(data[M1]), n16=n, n19=len(data[M2]),
                           allowed_jan=allow, max_dec15=best[0], max_dec19=best[1],
                           both_possible=possible)
                reach.append(row)
                graphs.append(row)
                if allow == n//2:
                    chosen = row
                    thresholds = [min(v) for v in zip(*min_total)]
            first = next(r["allowed_jan"] for r in graphs if r["max_dec15"] > len(data[M1])//2)
            second = next(r["allowed_jan"] for r in graphs if r["max_dec19"] > len(data[M2])//2)
            both = next(r["allowed_jan"] for r in graphs if r["both_possible"])
            assert both >= max(first, second)
            summary.append(dict(**chosen, jan_needed15=first, jan_needed19=second,
                                jan_needed_both=both, margin15=thresholds[0]/SCALE,
                                margin19=thresholds[1]/SCALE, joint_margin=thresholds[2]/SCALE))
            print(field, tag, chosen["n15"], n, chosen["n19"], chosen["max_dec15"],
                  chosen["max_dec19"], "need", first, second, both, "margins",
                  [v/SCALE for v in thresholds])
    # Both Dec lists are retained for every four-station witness under B,D.
    for r in details:
        for key in ("stations2015", "stations2019"):
            r.setdefault(key, "")
    write(out/"frontier.csv", summary)
    write(out/"reach.csv", reach)
    write(out/"witnesses.csv", details)
    write(out/"scores.csv", grids)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    test(Path(sys.argv[1]), Path(sys.argv[2]))
