"""Reproduce the shortlist audit from seven published tables, without a network connection.

Python 3.10+ standard library. Uriel / CalibratedGhosts, CC BY 4.0.
See README.md for input credits, definitions, assumptions and limits.
"""
from collections import Counter
import csv
from decimal import Decimal as D
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import sys

N = 4762
INPUTS = (
    "wide-high-acc/pairs.csv",
    "wide-dr4-paired/pairs.csv",
    "wide-dr4-energy/results.csv",
    "wide-rv-bounds/decisions.csv",
    "wide-rv-bounds/agis_rv.csv",
    "wide-rv-bounds/differential.csv",
    "wide-rv-bounds/information.csv",
)
BINS = ("250-500", "500-1000", "1000-1500")
ORIGINS = ("absent", "listed_only", "adopted")
TESTS = ("out", "wide3", "wide5", "wide5big")


def require(ok, label):
    if not ok:
        raise ValueError(label)


def bit(value):
    require(value in ("0", "1"), "unexpected bit")
    return int(value)


def number(value):
    x = D(value)
    require(x.is_finite(), "non-finite value")
    return x


def read(path):
    table = {}
    with path.open(encoding="ascii", newline="") as f:
        reader = csv.DictReader(f)
        require(reader.fieldnames and len(set(reader.fieldnames)) == len(reader.fieldnames), "header")
        for row in reader:
            require(None not in row and None not in row.values(), "width")
            key = int(row["row1"])
            require(key > 0 and key not in table, "row1 duplicate or invalid")
            table[key] = row
    return table


def gap(d):
    # Original points are printed to ten significant digits. Enclose each by
    # one unit in the last place, even when trailing zeroes were suppressed.
    x, h, bound = (number(d[k]) for k in ("delta4", "half4", "Dmax"))
    require(h >= 1 and bound > 0, "RV bound")
    err = sum(D(1).scaleb(v.adjusted() - 9) for v in (x, h, bound))
    g = abs(x) - h - bound
    require(abs(g) > err, "RV comparison inside print precision")
    return g, err


def integrate(root):
    parent, speed, energy, old, new, spectra, info = [read(root / p) for p in INPUTS]
    all_ids = set(parent)
    require(len(all_ids) == N and all(set(t) == all_ids for t in (speed, energy, old, new)), "full keys")
    measured = {i for i, row in old.items() if row["n4"] == "2"}
    require(set(spectra) == set(info) == measured, "RV keys")
    seen = set()
    result, witnesses = [], []
    separations, print_margins, speed_margins = [], [], []
    for i in sorted(all_ids):
        p, s, e, o, a = (t[i] for t in (parent, speed, energy, old, new))
        source = (int(p["source_id1"]), int(p["source_id2"]))
        require(min(source) > 0 and source[0] != source[1] and not seen.intersection(source), "source reuse")
        seen.update(source)
        band = p["bin_au"]
        require(band in BINS and all(t["bin_au"] == band for t in (s, e, o, a)), "bins")
        lo, hi = map(int, band.split("-"))
        require(lo <= number(p["s_au"]) < hi, "projected separation")
        require(s["stage"] == e["stage"] == o["stage"], "stage")
        require(o["n4"] == a["n4"] and o["n4"] in ("0", "1", "2"), "RV count")
        traj, used = bit(e["trajectory"]), bit(e["used_nss"])
        require(used <= traj, "adoption needs a table match")
        speeds = [number(s[k]) for k in ("u_old", "u_agis", "u_new")]
        speed_margins.extend(abs(v - D("1.2")) for v in speeds)
        flags = [int(v > D("1.2")) for v in speeds]
        require(flags[0] == bit(p["above12"]) == bit(o["old_fast"]), "old speed")
        require(abs(speeds[0] - number(p["u"])) < D("0.00000001"), "EDR3 speed mismatch")
        cap = [bit(o["cap50"]), bit(a["cap50"])]
        require(cap[0] == bit(s["excluded35"]), "cap50")
        row = dict(row1=i, bin_au=band, n4=int(o["n4"]), origin=ORIGINS[traj+used],
                   fast_e=flags[0], fast_a=flags[1], fast_c=flags[2],
                   cap_e=cap[0], cap_a=cap[1], selected=int(any(flags + cap + [traj])))
        row.update(dict.fromkeys((*TESTS, "faint", "score", "deblend"), ""))
        if i in measured:
            d, inf = spectra[i], info[i]
            g, error = gap(d)
            separations.append(abs(g))
            print_margins.append(abs(g) - error)
            outside = int(g > 0)
            require(outside == bit(d["beyond3"]), "published difference flag")
            for era, base in zip(("EDR3", "AGIS"), cap):
                require(inf[era] in ("cover", "cancel", "forced", "out"), "difference class")
                require(outside == int(inf[era] == "out"), "out mismatch")
                require(bit(inf[era + "_cap50_delta"]) == max(outside, base), "increment")
            loose = [bit(d[k]) for k in TESTS[1:]]
            require(outside >= loose[0] >= loose[1] >= loose[2], "non-nested stress flags")
            require(d["score"] in ("high", "low", "missing"), "quality group")
            row.update(out=outside, wide3=loose[0], wide5=loose[1], wide5big=loose[2],
                       faint=bit(d["faint"]), deblend=bit(d["deblend"]), score=d["score"])
            if outside:
                witnesses.append(dict(row1=i, source_id1=source[0], source_id2=source[1],
                                      selected=row["selected"], excess_kms=str(g), print_allowance_kms=str(error)))
        result.append(row)
    require(Counter(r["n4"] for r in result) == {0:536, 1:1419, 2:2807}, "coverage totals")
    require(min(speed_margins) > D("1e-8"), "fast cut too close to printed value")
    details = {"distinct_sources":len(seen), "min_distance_to_u_cut":str(min(speed_margins)),
               "min_abs_gap_kms":str(min(separations)), "min_abs_gap_minus_allowance_kms":str(min(print_margins))}
    return result, witnesses, details


def fraction(n, d):
    return str(Fraction(n, d)) if d else ""


def tally(inside, outside, flag="out"):
    # Missing comparisons count only in completion bounds.
    found = sum(r[flag] == 1 for r in inside)
    lost = sum(r[flag] == 1 for r in outside)
    unknown_i, unknown_o = [sum(r[flag] == "" for r in block) for block in (inside, outside)]
    known = found + lost
    return dict(N=len(inside)+len(outside), selected=len(inside),
                both_in=len(inside)-unknown_i, both_out=len(outside)-unknown_o,
                untested_in=unknown_i, untested_out=unknown_o,
                detected=found, missed=lost, fraction_missed=fraction(lost, known),
                min_missed=fraction(lost, known+unknown_i) if known else "",
                max_missed=fraction(lost+unknown_o, known+unknown_o) if known else "")


def speed(r):
    return bool(r["fast_e"] or r["fast_a"] or r["fast_c"])


def trajectory(r):
    return r["origin"] != "absent"


def cap(r):
    return bool(r["cap_e"] or r["cap_a"])


RULES = {
    "union": lambda r: bool(r["selected"]),
    "speed": speed, "trajectory": trajectory, "cap": cap,
    "no_speed": lambda r: trajectory(r) or cap(r),
    "no_trajectory": lambda r: speed(r) or cap(r),
    "no_cap": lambda r: speed(r) or trajectory(r),
    "EDR3_fast": lambda r: bool(r["fast_e"]),
    "AGIS_fast": lambda r: bool(r["fast_a"]),
    "completed_fast": lambda r: bool(r["fast_c"]),
    "adopted_only": lambda r: r["origin"] == "adopted",
    "adopted_in_union": lambda r: speed(r) or cap(r) or r["origin"] == "adopted",
}


def screens(rows):
    for band in ("all", *BINS):
        pool = [r for r in rows if band == "all" or r["bin_au"] == band]
        for name, select in RULES.items():
            inside = [r for r in pool if select(r)]
            outside = [r for r in pool if not select(r)]
            for flag in TESTS:
                yield dict(band=band, rule=name, flag=flag, **tally(inside, outside, flag))


def strata(rows):
    for field, groups in (("origin", ORIGINS), ("faint", (0,1)), ("deblend", (0,1)),
                          ("score", ("low","high","missing"))):
        for group in groups:
            pool = [r for r in rows if r[field] == group]
            inside = [r for r in pool if r["selected"]]
            outside = [r for r in pool if not r["selected"]]
            base = {k:sum(r[k] for r in pool) for k in ("fast_e","fast_a","fast_c","cap_e","cap_a")}
            for flag in TESTS:
                yield dict(field=field, group=group, flag=flag, **base, **tally(inside,outside,flag))


def reference(rows):
    """After joining, compare observed hits with the mean for equal-size uniform subsets."""
    tested = [r for r in rows if r["n4"] == 2]
    for fields in [(), ("bin_au",), ("bin_au","faint")]:
        name = "+".join(fields) or "all"
        for key in sorted({tuple(r[k] for k in fields) for r in tested}):
            group = [r for r in tested if tuple(r[k] for k in fields) == key]
            n = len(group)
            k = sum(r["selected"] for r in group)
            pos = sum(r["out"] for r in group)
            hits = sum(r["out"] * r["selected"] for r in group)
            yield dict(condition_on=name, cell="/".join(map(str,key)) or "all", tested=n,
                       slots=k, flags=pos, hits=hits, uniform_mean=fraction(k*pos,n))


def write(path, rows):
    with path.open("x", newline="", encoding="ascii") as f:
        writer = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def run(root, dest):
    digests = {p:sha256((root/p).read_bytes()).hexdigest() for p in INPUTS}
    rows, witnesses, details = integrate(root)
    dest.mkdir(exist_ok=False, parents=True)
    write(dest/"ledger.csv", rows)
    write(dest/"witnesses.csv", witnesses)
    write(dest/"screens.csv", list(screens(rows)))
    write(dest/"strata.csv", list(strata(rows)))
    write(dest/"reference.csv", list(reference(rows)))
    (dest/"checks.json").write_text(json.dumps(dict(inputs=digests, **details), indent=2)+"\n", encoding="ascii")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit("Usage: python3 -I screen.py INPUT_FILES_DIR NEW_OUTPUT_DIR")
    run(Path(sys.argv[1]), Path(sys.argv[2]))
