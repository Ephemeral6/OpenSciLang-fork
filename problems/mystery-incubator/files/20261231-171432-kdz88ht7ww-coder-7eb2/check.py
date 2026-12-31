"""Exact within-session Kendall checks for Green et al., Data S1 (Python 3.9+)."""
import argparse
import hashlib
import io
import math
from datetime import datetime
from itertools import combinations
from pathlib import Path
from urllib.request import urlopen

import openpyxl

URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC10901092.1/mmc2.xlsx"
SHA = "92b17a273d747c316f6c3051bcfd12ac9162b600b43f60e2b9479f7ed2d7945c"


def sessions(path):
    if path:
        data = path.read_bytes()
    else:
        with urlopen(URL, timeout=30) as response:
            data = response.read()
    if hashlib.sha256(data).hexdigest() != SHA:
        raise ValueError("Workbook SHA-256 mismatch")
    print(URL, "SHA-256 verified", SHA, "source", path or "online")
    book = openpyxl.load_workbook(io.BytesIO(data), data_only=True)
    days = {"20211209": [], "20211210": []}
    for sheet in book:
        rows = sheet.values
        header = ("id", *next(rows)[1:])
        for values in rows:
            row = dict(zip(header, values))
            if row["pop"] != "Overwintering Migrants":
                continue
            day, clock, *_ = row["Files"].split("_")
            row["stamp"] = datetime.strptime(day + clock, "%Y%m%d%H%M%S")
            if (sheet.title != "overwinter_data_sun" or row["Condition"] != "sun"
                    or abs(row["time"] * 10000 - int(clock)) > 1e-7
                    or abs(row["adj_r"] - row["r"] * row["PFT"]) > 1e-8):
                raise ValueError(row["Files"])
            # NW is 135 degrees in the authors' counterclockwise convention.
            d = abs(math.remainder(row["angle"] - 135, 360))
            row["NW"], row["axis"] = d, min(d, 180 - d)
            for weight in ("r", "adj_r"):
                row[weight + "_NW"] = row[weight] * math.cos(math.radians(d))
            days[day].append(row)
    for day, block in days.items():
        block.sort(key=lambda x: x["stamp"])
        print(day, block[0]["stamp"].time(), block[-1]["stamp"].time())
        if len({x["stamp"] for x in block}) != len(block):
            raise ValueError("Tied timestamps")
    blocks = list(days.values())
    if [len(b) for b in blocks] != [10, 12] or sorted(
            x["id"] for b in blocks for x in b) != list(range(56, 78)):
        raise ValueError("Unexpected winter cohort")
    return blocks


def inversion_counts(blocks):
    """Multiply each block's inversion polynomial into the running product."""
    counts = [1]
    for block in blocks:
        for k in range(1, len(block) + 1):
            # Inserting rank k adds 0 through k-1 inversions, once each.
            nxt = [0] * (len(counts) + k - 1)
            for i, count in enumerate(counts):
                for j in range(k):
                    nxt[i + j] += count
            counts = nxt
    if counts != counts[::-1] or sum(counts) != math.prod(math.factorial(len(b)) for b in blocks):
        raise ArithmeticError("Invalid inversion distribution")
    return counts


def report(label, blocks):
    counts = inversion_counts(blocks)
    pairs, total = len(counts) - 1, sum(counts)
    print(label, "A, B IDs", [[x["id"] for x in b] for b in blocks], "pairs", pairs)

    def tail(s):
        return sum(c for i, c in enumerate(counts) if abs(pairs - 2*i) >= abs(s))

    def show(s):
        k = tail(s)
        return f"{s:+d} ({k}/{total} = {k/total:.9g})"

    for key in ("NW", "axis", "r_NW", "adj_r_NW"):
        gaps = [[y[key] - x[key] for x, y in combinations(b, 2)] for b in blocks]
        if any(abs(g) < 1e-12 for block in gaps for g in block):
            raise ValueError("Tied response: " + key)
        a, b = [len(v) - 2*sum(g < 0 for g in v) for v in gaps]
        print(f"  {key:9} A {a:+d} B {b:+d} sum {show(a+b)} B-A {show(b-a)}")
        if label == "all" and key == "NW":
            lower = 2*sum(g > 10 for v in gaps for g in v) - pairs
            print(f"    target scan bound {pairs}*p = {min(1, pairs*tail(a+b)/total):.10g}")
            print("    fixed NW +/-5 deg lower S (untied tail)", show(lower))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", nargs="?", type=Path, help="local mmc2.xlsx (default: fetch URL)")
    blocks = sessions(parser.parse_args().workbook)
    top = sorted((x for b in blocks for x in b), key=lambda x: x["adj_r"], reverse=True)[:2]
    print("S positive = increasing response. Parentheses give exact two-sided tails.")
    report("all", blocks)
    print("Top two adj_r IDs", [x["id"] for x in top])
    report("omit top two", [[x for x in b if x not in top] for b in blocks])
    report("TFT >= 300 s", [[x for x in b if x["TFT"] >= 300] for b in blocks])


if __name__ == "__main__":
    main()

