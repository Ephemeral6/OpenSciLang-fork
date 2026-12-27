"""Read only the pinned Price et al. worksheet. Python >=3.9, standard library.
Data: https://doi.org/10.5281/zenodo.7072821 v1, CC BY 4.0.
No network, no macros or formula evaluation.
"""
import csv
from collections import Counter
from decimal import Decimal as D
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

SHA = "b1c3db9b477b09c8c7c2cdec7cbcef9cec8c19073746d275c926d22a32cf42de"
FIELDS = ("Museum #", "Group", "Form", "Fraction", "206/204", "207/204",
          "208/204", "124/116", *"Mn Co Ni Cu Zn As Nb Ag Cd In Sb Te Ta W Au Pb Bi U".split())
LETTERS = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"


def read(path):
    if sha256(Path(path).read_bytes()).hexdigest() != SHA:
        raise ValueError("Expected Supplemental Data Table.xlsx at commit 346b49ce.")
    with ZipFile(path) as z:
        book = ET.fromstring(z.read("xl/workbook.xml"))
        assert [s.get("name") for s in book.findall(".//{*}sheet")] == ["Sheet1"]
        strings = ["".join(n.itertext()) for n in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        sheet = ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
    assert not sheet.findall(".//{*}f")
    values = {}
    for c in sheet.findall(".//{*}c"):
        v = c.findtext("{*}v")
        if v is None:
            continue
        assert c.get("t", "n") in ("s", "n")
        values[c.get("r")] = strings[int(v)] if c.get("t") == "s" else D(v)
    assert set(values) == {f"{c}{n}" for c in LETTERS for n in range(1, 107)}
    assert tuple(values[c+"1"] for c in LETTERS) == FIELDS
    rows = [dict(zip(LETTERS, (values[f"{c}{n}"] for c in LETTERS))) for n in range(2, 107)]
    assert len({r["A"] for r in rows}) == 105
    assert all(isinstance(r[c], D) and r[c].is_finite() for r in rows for c in LETTERS[4:])
    assert all(r[c] > 0 for r in rows for c in LETTERS[4:] if c not in "HT")
    assert min(r["T"] for r in rows) == 0
    return rows


def write(out, name, header, rows):
    with (out/name).open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def thresholds(rows, out):
    print("Group N >19 =19 <19")
    for g in sorted({r["B"] for r in rows}):
        v = [r["E"] for r in rows if r["B"] == g]
        print(g, len(v), sum(x > 19 for x in v), v.count(19), sum(x < 19 for x in v))
    labeled = [r for r in rows if r["B"] != "Unknown"]
    pos = sorted((r["E"], r["A"]) for r in labeled if r["B"] == "P1")
    neg = sorted((r["E"], r["A"]) for r in labeled if r["B"] != "P1")
    edges = sorted(set(v for v, _ in pos+neg))
    print("Distinct labeled ratios", len(edges))
    for upper, direction in ((True, ">"), (False, "<=")):
        fits = []
        for a, b in zip([D("-Infinity")]+edges, edges+[D("Infinity")]):
            miss = sum((v > a) != upper for v, _ in pos)
            extra = sum((v > a) == upper for v, _ in neg)
            fits.append((miss+extra, a, b, miss, extra))
        k = min(fits)[0]
        print(direction, "[lo, hi), misses, extras", [line for line in fits if line[0] == k])
        # k vertex-disjoint contradictory pairs certify at least k errors for ANY cutoff.
        selected = list(zip(pos[:k], neg[-k:])) if upper else list(zip(pos[-k:], neg[:k]))
        assert len(selected) == k and all((a <= b if upper else a >= b)
                                           for (a, _), (b, _) in selected)
        if upper:
            groups = {r["A"]: r["B"] for r in labeled}
            write(out, "pairs.csv", ["P1_id", "P1_ratio", "other_id", "other_group", "other_ratio"],
                  ((i, a, j, groups[j], b) for (a, i), (b, j) in selected))


def standardized(rows):
    """Both documented 4-variable inputs before any embedding. Exact squared distances."""
    columns = {}
    for c in "EFGHX":
        v = [F(r[c]) for r in rows]
        n = len(v)
        var = (sum(t*t for t in v)-sum(v)**2/n)/(n-1)
        assert var > 0
        columns[c] = [[(x-y)**2 / var for y in v] for x in v]
    output = []
    for i, row in enumerate(rows):
        result = []
        for spec in ("EFGH", "EGHX"):
            ds = [(sum(columns[c][i][j] for c in spec), j)
                  for j in range(len(rows)) if j != i]
            best = min(ds)[0]
            near = [j for d, j in ds if d == best]
            assert len(near) == 1, "tied original-space nearest neighbors"
            nb = rows[near[0]]
            result.extend([nb["A"], nb["B"]])
        output.append([row["A"], row["B"], *result])
    print("N, neighbor ID changes, neighbor Group changes", len(rows),
          sum(x[2] != x[4] for x in output), sum(x[3] != x[5] for x in output))
    for k in (3, 5):
        print("same, different, Unknown", Counter(
            "U" if "Unknown" in (x[1], x[k]) else "S" if x[1] == x[k] else "D" for x in output))
    return output
