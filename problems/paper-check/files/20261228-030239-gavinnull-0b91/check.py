"""Recompute the 2018 PLoS One Table 1 percentages and the text proportions.

Usage: python -I check.py extract_out.txt
Reads the ROW lines of the first Table 1 (PMC6197663) written by extract.py.
"""
import re
import sys
from decimal import Decimal, ROUND_HALF_UP

lines = open(sys.argv[1], encoding="utf-8").read().split("=" * 20)[1].splitlines()
rows = [l.split("\t")[1:] for l in lines if l.startswith("ROW\t")]

groups, cur = {}, [None, None]
for r in rows[1:]:
    r = (r + ["", "", "", ""])[:4]
    for side in (0, 1):
        name, val = r[2 * side], r[2 * side + 1]
        m = re.fullmatch(r"(\d+)\(([\d.]+)\)", val.replace(" ", ""))
        if name and not val:
            cur[side] = name
            groups[name] = []
        elif m:
            groups[cur[side]].append((name, int(m.group(1)), m.group(2)))


def rnd(x, nd=2):
    return str(Decimal(x).quantize(Decimal(1).scaleb(-nd), rounding=ROUND_HALF_UP))


n_rows = 0
mism = []
for g, items in groups.items():
    tot = sum(n for _, n, _ in items)
    print(f"{g}: {len(items)} rows, sum = {tot}")
    for name, n, pct in items:
        n_rows += 1
        exact = Decimal(n) * 100 / Decimal(708)
        ok = rnd(exact) == pct
        print(f"  {name}: {n}/708 = {exact:.4f}% -> {rnd(exact)} reported {pct} {'OK' if ok else 'MISMATCH'}")
        if not ok:
            mism.append((g, name, n, pct, f"{exact:.4f}"))
print("data rows:", n_rows)
print("mismatches (half-up rounding to 2 dp):", mism)

print("8312 - 2901 =", 8312 - 2901)
print("708/5411 =", f"{Decimal(708) * 100 / 5411:.4f}%")
for n, rep in ((1432, "26.46"), (1101, "20.35"), (9, "0.17"), (1528, None)):
    v = Decimal(n) * 100 / 5411
    print(f"{n}/5411 = {v:.4f}% -> {rnd(v)} reported {rep}")
print("8172/8312 =", f"{Decimal(8172) * 100 / 8312:.4f}%", " 140/8312 =", f"{Decimal(140) * 100 / 8312:.4f}%")
print("696+12 =", 696 + 12, " 12/708 =", f"{Decimal(12) * 100 / 708:.4f}%")
