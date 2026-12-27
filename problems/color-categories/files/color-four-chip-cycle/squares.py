"""Four-chip WCS audit, standard library. WCS archive stays local.
Use the wcs.py and bounds.py from the cited color-switch-counts record.
The optional --source argument gives the folder of those two files.
"""
import argparse
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from statistics import mean
import sys

from four import cost, statistics4, witness


def rectangles(table, step):
    for r, s in zip("BCDEFGH", "CDEFGHI"):
        for x in range(1, 21 if step == 20 else 41):
            y = (x-1+step) % 40 + 1
            corners = [(r,x), (r,y), (s,y), (s,x)]
            cells = [table[p] for p in corners]
            common = set.intersection(*(set(c) for c in cells))
            if len(common) >= 10:
                yield "-".join(f"{row}{col}" for row,col in corners), cells, common


def metrics(cells, cohort, check):
    a = [Counter(cell[p] for p in cohort) for cell in cells]
    base, g, b, side, _ = statistics4(a)
    observed = sum(sum(cells[i][p] != cells[i-1][p] for p in cohort) for i in range(4))
    n = len(cohort)
    assert base == sum(sum((a[i]-a[i-1]).values()) for i in range(4))
    assert observed >= base + g
    if check:
        assert cost(witness(a)) == base + g
    return dict(n=n, base=base, extra=g, observed=observed, excess=observed-base,
                side_required=int(g > max(0, b)), simple_bound=max(0, b))


COUNT = ["rectangles", "participations", "positive", "side_required", "tight_positive",
         "zero_with_excess", "base", "extra", "observed", "excess"]
RATE = ["frequency", "base_rate", "extra_rate", "observed_rate", "excess_rate"]


def summarize(rows):
    if not rows:
        return {k: 0 for k in COUNT}
    return dict(rectangles=len(rows), participations=sum(r["n"] for r in rows),
                positive=sum(r["extra"] > 0 for r in rows),
                side_required=sum(r["side_required"] for r in rows),
                tight_positive=sum(0 < r["extra"] == r["excess"] for r in rows),
                zero_with_excess=sum(0 == r["extra"] < r["excess"] for r in rows),
                frequency=mean(F(int(r["extra"] > 0)) for r in rows),
                **{k: sum(r[k] for r in rows) for k in ("base","extra","observed","excess")},
                **{k+"_rate": mean(F(r[k], 4*r["n"]) for r in rows)
                   for k in ("base","extra","observed","excess")})


def report(tag, languages, rows):
    valid = [r for r in languages if r["rectangles"]]
    print(tag, "languages", len(valid), "positive in", sum(r["positive"]>0 for r in valid))
    print("totals", {k: sum(r[k] for r in valid) for k in COUNT})
    print("equal-language means", {k: float(mean(r[k] for r in valid)) for k in RATE})
    print("gap histogram", sorted(Counter(r["extra"] for r in rows).items()))
    print("cohort sizes", min(r["n"] for r in rows), max(r["n"] for r in rows))
    if tag == "strict_1":
        print("excluded", [r["language"] for r in languages if not r["rectangles"]])
        print("used participants", sum(r["used"] for r in valid))
        for k in ("extra", "side_required", "excess"):
            print("max", k, max(rows, key=lambda r: r[k]))
        print("tight positive", [r for r in rows if r["extra"] == r["excess"] > 0][:3])


def analyze(archive, relaxed, steps, parse_archive):
    groups = {s: ([], []) for s in steps}
    for i, name, stats, table in parse_archive(archive, range(1,111), relaxed):
        for step in steps:
            # 0 denotes step 1 with no invalid or absent response at any corner.
            used, rows = set(), []
            for chips, cells, cohort in rectangles(table, step or 1):
                if not step and len(cohort) != stats["speakers"]:
                    continue
                values = metrics(cells, cohort, step == 1)
                rows.append(dict(language=i, chips=chips, **values))
                used.update(cohort)
            summary = dict(language=i, name=name, speakers=stats["speakers"], used=len(used),
                           **summarize(rows))
            groups[step][0].append(summary)
            groups[step][1].extend(rows)
    for step, (langs, rows) in groups.items():
        tag = ("relaxed" if relaxed else "strict") + "_" + str(step)
        report(tag, langs, rows)
    return groups[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--source", type=Path, default=Path(__file__).resolve().parents[1]/"color-switch-counts")
    parser.add_argument("--languages", type=Path)
    parser.add_argument("--rectangles", type=Path)
    parser.add_argument("--controls", action="store_true")
    args = parser.parse_args()
    if not __debug__ or not (args.source/"wcs.py").is_file() or not (args.source/"bounds.py").is_file():
        sys.exit("Run without -O and supply the folder of the two earlier WCS scripts.")
    sys.path.insert(0, str(args.source.resolve()))
    from wcs import controls, parse_archive, write_csv
    controls()
    steps = [1, 0, 2, 5, 10, 20] if args.controls else [1]
    langs, rows = analyze(args.archive, False, steps, parse_archive)
    if args.languages:
        write_csv(args.languages, langs)
    if args.rectangles:
        write_csv(args.rectangles, rows)
    if args.controls:
        analyze(args.archive, True, [1], parse_archive)


if __name__ == "__main__":
    main()
