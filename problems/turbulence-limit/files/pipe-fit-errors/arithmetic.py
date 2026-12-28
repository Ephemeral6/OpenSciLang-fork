"""Arithmetic checks on S. Pirozzoli, JFM 989 A5 (2024), Table 2.
Column order: y+, coefficient A, absolute SE(A), relative SE(A) in percent,
then the same three entries for B. Preserve the number of printed places.
"""
import csv
from decimal import Decimal
from fractions import Fraction as F
from pathlib import Path
import sys

DATA = [
    ["1", "0.281", "0.00257", "0.915", "0.396", "0.0101", "2.56"],
    ["15", "12.0", "0.0808", "0.672", "14.2", "0.319", "2.25"],
    ["50", "10.6", "0.105", "0.985", "20.4", "0.413", "2.03"],
    ["100", "11.1", "0.133", "1.20", "25.2", "0.526", "2.09"],
    ["200", "12.3", "0.185", "1.51", "31.2", "0.729", "1.51"],
    ["400", "13.3", "0.307", "2.31", "37.8", "1.21", "3.21"],
]


def write(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def box(s, units=F("0.5")):
    value = Decimal(s)
    h = F(Decimal(1).scaleb(value.as_tuple().exponent))*units
    return F(value)-h, F(value)+h


def compare(x, s, p, units=F("0.5")):
    a, b = box(x, units)
    l, h = box(s, units)
    u, v = box(p, units)
    assert min(a, l, u) > 0
    L, H = 100*l/b, 100*h/a
    return dict(coefficient=x, se=s, printed=p, direct=float(100*F(s)/F(x)),
                implied_low=float(L), implied_high=float(H), exact_low=str(L), exact_high=str(H),
                printed_low=float(u), printed_high=float(v),
                compatible=int(max(u, L) <= min(v, H)),
                se_if_percent_low=float(a*u/100), se_if_percent_high=float(b*v/100),
                coef_if_percent_low=float(100*l/v), coef_if_percent_high=float(100*h/u))


def main(out):
    assert compare("4.00", "0.050", "1.25")["compatible"] == 1
    assert compare("4.00", "0.050", "1.00")["compatible"] == 0
    rows = []
    for places in (F("0.5"), F(1)):
        for row in DATA:
            for label, j in [("A", 1), ("B", 4)]:
                c = compare(*row[j:j+3], places)
                rows.append(dict(units=float(places), y=row[0], term=label, **c))
                if not c["compatible"]:
                    print(row[0], label, places, c)
    write(out/"arithmetic.csv", rows)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
