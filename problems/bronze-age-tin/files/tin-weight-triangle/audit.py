"""python -B audit.py "Supplemental Data Table.xlsx" NEW_OUTPUT_DIRECTORY"""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import sys

from source import LETTERS, read, standardized, thresholds, write
from triangle import WEIGHTS, best, cells, controls, label, planes


def joined(rows, js):
    return "|".join(rows[j]["A"] for j in js)


def triangle(rows, out):
    header = ["Museum #", "Group", "206/204", "above19", "Te_zero"]
    for mode in WEIGHTS:
        header.extend([mode, mode+"_ids"])
    header += ["same_fraction", "mixed_fraction", "same_rounded"]
    table, polygons = [], []
    for i, nbs in enumerate(planes(rows, ("EFG", "H", LETTERS[8:]))):
        r = rows[i]
        points = []
        for w in WEIGHTS.values():
            js = best(nbs, w)
            points.extend([label(rows, i, js), joined(rows, js)])
        area = Counter()
        for js, poly, a in cells(nbs):
            status = label(rows, i, js)
            area[status] += a
            vertices = " ".join("/".join(map(str, v)) for v in poly)
            polygons.append([r["A"], r["B"], joined(rows, js), status, str(a), vertices])
        assert sum(area.values()) == 1
        table.append([r["A"], r["B"], r["E"], int(r["E"] > 19), int(r["T"] == 0),
                      *points, str(area["S"]), str(area["T"]), f'{float(area["S"]):.8f}'])
    write(out, "neighbors.csv", header, table)
    write(out, "regions.csv", ["Museum #", "Group", "neighbor_ids", "status",
                               "area_fraction", "vertices_Pb_Sn_elements"], polygons)
    for k, mode in enumerate(WEIGHTS):
        print(mode, Counter((x[5]+x[5+2*k]) for x in table),
              "ID set changed", sum(x[6] != x[6+2*k] for x in table))
    print("Positive-area mixed", sum(F(x[-2]) > 0 for x in table))
    for g in ["all", "P1"]:
        a = [F(x[-3]) for x in table if g == "all" or x[1] == g]
        print(g, "N, =0, <0.1, >=0.9, =1, mean", len(a), a.count(0),
              sum(v < F(1, 10) for v in a), sum(v >= F(9, 10) for v in a),
              a.count(1), float(sum(a)/len(a)))
    return table


def controls_by_column(rows, out, base):
    modes = {"omitTe": ("EFG", "H", LETTERS[8:].replace("T", "")),
             "omitPbConc": ("EFG", "H", LETTERS[8:].replace("X", "")),
             "only206": ("E", "H", LETTERS[8:])}
    data = []
    for name, blocks in modes.items():
        for i, nbs in enumerate(planes(rows, blocks)):
            status = [label(rows, i, best(nbs, w)) for w in WEIGHTS.values()]
            data.append([rows[i]["A"], rows[i]["B"], name, *status])
        print(name, "S by mode", [sum(v[k] == "S" for v in data[-len(rows):])
                                    for k in range(3, 7)], "equal changed from main",
              sum(x[3] != y[5] for x, y in zip(data[-len(rows):], base)))
    write(out, "sensitivity.csv", ["Museum #", "Group", "variant", *WEIGHTS], data)


def main(path, destination):
    controls()
    all_rows = read(path)
    rows = [r for r in all_rows if r["B"] != "Unknown"]
    out = Path(destination)
    out.mkdir(parents=True, exist_ok=False)
    thresholds(all_rows, out)
    for cohort in (all_rows, rows):
        write(out, f"standardized{len(cohort)}.csv",
              ["Museum #", "Group", "code_id", "code_group", "methods_id", "methods_group"],
              standardized(cohort))
    results = triangle(rows, out)
    controls_by_column(rows, out, results)


if __name__ == "__main__":
    main(*sys.argv[1:])
