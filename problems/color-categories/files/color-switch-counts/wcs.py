"""WCS paired color naming. Python 3.9+, standard library, no network.
Source: Cook, Kay & Regier, https://linguistics.berkeley.edu/wcs/data.html
Run with -X utf8 and the original WCS-Data-20110316.zip, without extracting it.
No speaker identifiers are written. All rates are proportions, not percentages.
"""
import argparse
from collections import Counter, defaultdict
import csv
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, permutations
from math import comb
from pathlib import Path
import re
from statistics import mean, median
from zipfile import ZipFile

from bounds import possible

SHA = "6708e7edf8ee7fa65977b545bc8cb28b0918e8ab235d21527f140e4d95aae19a"
ROWS = "BCDEFGHI"
POSITIONS = [(r, c) for r in ROWS for c in range(1, 41)]
MIN_N, MIN_EDGES = 10, 300
THRESHOLD = F(1, 20)
RATES = ("D", "R", "I", "U", "D10", "I10")


def parse_archive(path, selected, relaxed):
    if sha256(path.read_bytes()).hexdigest() != SHA:
        raise ValueError("Expected the 20110316 WCS archive, SHA256 " + SHA)

    with ZipFile(path) as archive:
        def lines(name):
            with archive.open("WCS-Data-20110316/" + name + ".txt") as f:
                for line in f:
                    yield line.decode("utf-8").rstrip("\r\n").split("\t")

        def unescape(match):
            return bytes.fromhex(match[1]).decode("mac_roman")

        names = {int(i): re.sub(r"\{\\x([0-9A-Fa-f]{2})\}", unescape, name)
                 for i, name, *_ in lines("lang")}
        assert set(names) == set(range(1, 111))
        coords = {}
        for chip, row, col, code in lines("chip"):
            assert code == row + col
            coords[int(chip)] = (row, int(col))
        assert set(coords) == set(range(1, 331))
        assert set(coords.values()) == set(POSITIONS) | {(r, 0) for r in "ABCDEFGHIJ"}
        terms = defaultdict(set)
        dictionary = lines("dict")
        header = next(dictionary)
        assert header == ["#LNUM", "TNUM", "TRAN", "WCSC"]
        for lang, _, transcription, abbr in dictionary:
            terms[int(lang), abbr].add(transcription)

        # One observation per (language, speaker, chip). Repeated keys stay invalid.
        data = {i: defaultdict(dict) for i in selected}
        counts = {i: Counter() for i in selected}
        speakers = {i: set() for i in selected}
        for lang, who, chip, code in lines("term"):
            i = int(lang)
            if i not in data:
                continue
            speakers[i].add(who)
            counts[i]["records"] += 1
            pos = coords[int(chip)]
            if pos[1] == 0:
                counts[i]["gray"] += 1
                continue
            cell = data[i][pos]
            if who in cell:
                counts[i]["extra_rows"] += 1
                cell[who] = None
            else:
                cell[who] = code

    for i in sorted(selected):
        stats = counts[i]
        stats["speakers"] = len(speakers[i])
        stats["absent"] = 320 * stats["speakers"]
        for pos in POSITIONS:
            cell = data[i][pos]
            stats["absent"] -= len(cell)
            valid = {}
            for who, code in cell.items():
                strings = terms.get((i, code), set())
                if code is None:
                    stats["multiple"] += 1
                elif code in {"", "??"} or strings & {"blank", "??", "unknown", "unclear"}:
                    stats["placeholder"] += 1
                elif not strings:
                    stats["unmapped"] += 1
                elif len(strings) > 1 and not relaxed:
                    stats["ambiguous"] += 1
                else:
                    stats["valid"] += 1
                    valid[who] = code
            data[i][pos] = valid
        assert stats["records"] - stats["gray"] - stats["extra_rows"] == 320 * stats["speakers"] - stats["absent"]
        assert sum(stats[k] for k in ("multiple", "placeholder", "unmapped", "ambiguous",
                                      "valid", "absent")) == 320 * stats["speakers"]
        yield i, names[i], stats, data.pop(i)


def margins(left, right):
    """Histograms in matching label order."""
    keys = sorted(left.keys() | right.keys())
    return tuple(left[t] for t in keys), tuple(right[t] for t in keys)


@lru_cache(None)
def imbalance(m, k, u, v):
    """Sum of absolute net flows of one label over all k-subsets."""
    return sum(abs(i-j) * comb(u, i) * comb(v, j) * comb(m-u-v, k-i-j)
               for i in range(min(u, k)+1) for j in range(min(v, k-i)+1))


def paired(pairs, k):
    m = len(pairs)
    assert 2 <= k <= m
    a = Counter(x for x, y in pairs)
    b = Counter(y for x, y in pairs)
    same = Counter(x for x, y in pairs if x == y)
    r = m - sum(same.values())
    keys = a.keys() | b.keys()
    d = sum(abs(a[t]-b[t]) for t in keys) // 2
    dot = sum(a[t]*b[t] for t in keys)
    feasible = possible(*margins(a, b), m)
    assert r in feasible and d == min(feasible)
    D, R, I, U = F(d, m), F(r, m), 1-F(dot, m*m), F(max(feasible), m)
    assert D <= I <= U
    # A common k-subset for both chips. R is unbiased for the full edge R.
    Dk = F(sum(imbalance(m, k, a[t]-same[t], b[t]-same[t]) for t in keys),
           2*k*comb(m, k))
    Ik = R + F(m*(k-1), k*(m-1))*(I-R)
    assert D <= Dk <= R and Dk <= Ik
    return (D, R, I, U, Dk, Ik), len(feasible) < max(feasible)-d+1


def controls():
    # Two cases from color-speakers, then exact agreement, full separation
    # and a skewed example attaining the true upper bound.
    for x, y, expected in [
        ("BG", "BG", (0, 0, F(1, 2), 1)),
        ("BG", "GB", (0, 1, F(1, 2), 1)),
        ("AAA", "AAA", (0, 0, 0, 0)),
        ("AAA", "BBB", (1, 1, 1, 1)),
        ("AAAB", "AABA", (0, F(1, 2), F(3, 8), F(1, 2))),
    ]:
        values, _ = paired(list(zip(x, y)), len(x))
        assert values[:4] == expected
    # Directly enumerate subsets and permutations without using the flow formulas.
    for x, y in [("ABCAAA", "BBCCBA"), ("AACCCB", "CCBAAC"), ("AABB", "BBAA")]:
        for k in range(2, len(x)+1):
            ds, rs, null = [], [], []
            for idx in combinations(range(len(x)), k):
                a, b = [x[j] for j in idx], [y[j] for j in idx]
                ds.append(1 - F(sum((Counter(a) & Counter(b)).values()), k))
                rs.append(F(sum(l != r for l, r in zip(a, b)), k))
                for order in permutations(b):
                    null.append(F(sum(l != r for l, r in zip(a, order)), k))
            (_, R, _, _, Dk, Ik), _ = paired(list(zip(x, y)), k)
            assert (Dk, R, Ik) == (mean(ds), mean(rs), mean(null))


def edges_for(i, table, stats):
    edges = []
    used = set()
    for row, col in POSITIONS:
        nxt = col % 40 + 1
        left, right = table[row, col], table[row, nxt]
        both = left.keys() & right.keys()
        m = len(both)
        if m < MIN_N:
            continue
        used.update(both)
        pairs = [(left[p], right[p]) for p in both]
        values, holes = paired(pairs, MIN_N)
        D, R, I, U, D10, I10 = values
        # All valid responses on each side, before restricting to common speakers.
        a, b = margins(Counter(left.values()), Counter(right.values()))
        A, B = len(left), len(right)
        possible_all = possible(a, b, m)
        assert m*R in possible_all
        unmatched = A+B > 2*m
        tv = F(sum(abs(B*x-A*y) for x, y in zip(a, b)), 2*A*B)
        if not unmatched:
            assert tv == D
        edges.append(dict(language=i, chips=f"{row}{col}-{row}{nxt}", m=m,
                          switches=int(m*R), minimum=int(m*D), maximum=int(m*U),
                          holes=holes, A=A, B=B, lower_all=min(possible_all),
                          upper_all=max(possible_all), tv_all=tv, **dict(zip(RATES, values))))
    stats["used_speakers"] = len(used)
    return edges


AUDIT = ("speakers", "records", "gray", "absent", "extra_rows", "multiple",
         "placeholder", "unmapped", "ambiguous", "valid", "used_speakers")
COUNTS = ("edges", "pairs", "at_min", "zero", "zero_positive", "with_holes",
          "above_I", "incomplete", "tv_over_R")
GAPS = ("R_D", "I_R", "R_D10", "I10_R")


def summarize(i, name, stats, edges):
    out = dict(language=i, name=name, split="odd" if i % 2 else "even",
               **{k: stats[k] for k in AUDIT}, edges=len(edges),
               eligible=int(len(edges) >= MIN_EDGES))
    if not edges:
        return out
    out.update(pairs=sum(e["m"] for e in edges),
               at_min=sum(e["R"] == e["D"] for e in edges),
               zero=sum(e["D"] == 0 for e in edges),
               zero_positive=sum(e["D"] == 0 < e["R"] for e in edges),
               with_holes=sum(e["holes"] for e in edges),
               above_I=sum(e["R"] > e["I"] for e in edges),
               incomplete=sum(e["A"]+e["B"] > 2*e["m"] for e in edges),
               tv_over_R=sum(e["tv_all"] > e["R"] for e in edges))
    out.update({key: mean(e[key] for e in edges) for key in RATES})
    out.update(R_D=out["R"]-out["D"], I_R=out["I"]-out["R"],
               R_D10=out["R"]-out["D10"], I10_R=out["I10"]-out["R"])
    out.update(both=int(min(out["R_D"], out["I_R"]) >= THRESHOLD),
               both10=int(min(out["R_D10"], out["I10_R"]) >= THRESHOLD))
    return out


def fmt(x):
    return f"{float(x):.8f}" if isinstance(x, F) else x


def report(group, rows, edges):
    keep = [s for s in rows if s["eligible"]]
    print(group, len(keep), "/", len(rows), "excluded (language, edges)",
          [(s["language"], s["edges"]) for s in rows if not s["eligible"]])
    for tag, items, keys in [("all", rows, AUDIT), ("eligible", keep, AUDIT+COUNTS)]:
        print(tag, {k: sum(s[k] for s in items) for k in keys})
    if not keep:
        return
    print("means", {k: fmt(mean(s[k] for s in keep)) for k in RATES+GAPS})
    for k in GAPS:
        values = [s[k] for s in keep]
        print(k, "min median max", *(fmt(f(values)) for f in (min, median, max)),
              "below 0.05", [s["language"] for s in keep if s[k] < THRESHOLD])
    print("both / both10", sum(s["both"] for s in keep), sum(s["both10"] for s in keep))
    print("matched n", min(e["m"] for e in edges), max(e["m"] for e in edges))
    for tag, sample, score in [
            ("max R-D", edges, lambda e: e["R"]-e["D"]),
            ("max R at D=0", [e for e in edges if not e["D"]], lambda e: e["R"]),
            ("max all-TV - R", edges, lambda e: e["tv_all"]-e["R"]),
            ("max R-I", edges, lambda e: e["R"]-e["I"])]:
        if sample:
            best = max(map(score, sample))
            cols = ("language", "chips", "m", "minimum", "switches", "maximum",
                    "I", "A", "B", "lower_all", "upper_all", "tv_all")
            print(tag, fmt(best), [tuple(fmt(e[k]) for k in cols)
                                   for e in sample if score(e) == best])


def write_csv(path, rows):
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fields, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: fmt(x) for k, x in row.items()})


def main():
    if not __debug__:
        raise SystemExit("Run without -O to retain checks.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--split", choices=["odd", "even", "all"], default="all")
    parser.add_argument("--relaxed", action="store_true", help="allow codes with multiple transcriptions")
    parser.add_argument("--languages", type=Path, help="new per-language CSV path")
    parser.add_argument("--edges", type=Path, help="new CSV of qualifying edges in eligible languages")
    args = parser.parse_args()
    controls()
    selected = [i for i in range(1, 111)
                if args.split == "all" or i % 2 == int(args.split == "odd")]
    rows, edges = [], []
    for i, name, stats, data in parse_archive(args.archive, selected, args.relaxed):
        current = edges_for(i, data, stats)
        row = summarize(i, name, stats, current)
        rows.append(row)
        if row["eligible"]:
            edges.extend(current)
    for group in ("odd", "even"):
        part = [s for s in rows if s["split"] == group]
        if part:
            report(group, part, [e for e in edges if e["language"] % 2 == int(group == "odd")])
    if args.split == "all":
        report("all", rows, edges)
    if args.languages:
        write_csv(args.languages, rows)
    if args.edges:
        write_csv(args.edges, edges)


if __name__ == "__main__":
    main()
