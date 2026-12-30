"""Second reader and direct calendar aggregation for the transfer test."""
from collections import Counter, defaultdict
from math import cos, radians, log10
from statistics import fmean
from pathlib import Path
from time import monotonic
from zipfile import ZipFile
import csv
import re
import sys

LEVEL = re.compile(rb"^[12].{8}([ 0-9-]{6})(.).{24}([ 0-9-]{5}) ([ 0-9-]{5})")
INDEX = [f"{y}-{m:02d}" for y in range(1990, 2026) for m in range(1, 13)]
MODES = ("main", "middle", "tight", "only00", "only12", "days15", "paired", "ends")
TARGETS = ["2015-12", "2019-12"]
SG = "SNM00048698"
TOL = 1e-10


def read_file(p):
    with p.open(encoding="utf8") as f:
        return list(csv.DictReader(f))


def piece(z):
    """Split the byte stream into reports independently of declared sizes."""
    buf = b""
    while chunk := z.read(1 << 20):
        parts = (buf+chunk).split(b"\n#")
        buf = parts.pop()
        for part in parts:
            yield part.lstrip(b"#")
    if buf:
        yield buf.lstrip(b"#")


def load(path, code):
    station = defaultdict(dict)
    qc = Counter()
    with ZipFile(path/(code+"-data.txt.zip")) as z, z.open(z.namelist()[0]) as src:
        for item in piece(src):
            header, levels = item.split(b"\n", 1)
            name, y, mm, dd, hour, release, size = header.split()[:7]
            assert name.decode() == code
            if not 1990 <= int(y) <= 2025:
                continue
            qc["reports"] += 1
            if int(hour) not in (0, 12):
                continue
            qc["scheduled"] += 1
            lines = levels.splitlines()
            assert len(lines) == int(size), (header, len(lines))
            values = {}
            for line in lines:
                if not line.startswith((b"1", b"2")):
                    continue
                m = LEVEL.match(line)
                assert m is not None, line
                p, flag, direction, speed = m.groups()
                p = int(p)/100
                if p < 30 or p > 50:
                    continue
                qc["blank" if flag == b" " else flag.decode()] += 1
                d, v = int(direction), int(speed)
                if min(d, v) < 0:
                    qc["qa_removed" if -8888 in (d, v) else "missing"] += 1
                    continue
                assert d <= 360 and v < 99999 and p not in values
                qc["valid_levels"] += 1
                values[p] = cos(radians(90+d))*v*.1
            if 30 not in values or 50 not in values:
                continue
            qc["endpoints"] += 1
            ps = sorted(values)
            j = next(i for i, x in enumerate(ps) if x >= 40)
            at = ps[j] == 40
            a, b = ps[j if at else j-1], ps[j]
            def middle(hi, lo):
                return (values[hi]*log10(lo/40)+values[lo]*log10(40/hi))/log10(lo/hi)
            est = values[40] if at else middle(a, b)
            mode = len(values) > 2
            narrow = round(100*(b-a)) <= 500
            qc["tight"] += int(narrow)
            qc["intermediate"] += int(mode)
            qc["exact40"] += int(at)
            date = f"{int(y)}-{int(mm):02d}"
            key = (int(dd), int(hour))
            assert key not in station[date]
            station[date][key] = (values[50], est, values[30], mode, narrow, middle(30, 50))
    return station, qc


def monthly(dat, mode):
    valid = [(day, a, h if mode == "ends" else b, c)
             for (day, hour), (a, b, c, mid, narrow, h) in dat.items()
             if (mode != "middle" or mid) and (mode != "tight" or narrow)
             and (mode != "paired" or (day, 12-hour) in dat)
             and (mode != "only00" or hour == 0) and (mode != "only12" or hour == 12)]
    sums = defaultdict(list)
    for row in valid:
        sums[row[0]].append(row[1:])
    n = len(sums)
    if n < (15 if mode == "days15" else 10):
        return n, None
    return n, tuple(fmean(fmean(line[i] for line in group) for group in sums.values()) for i in range(3))


def classify(uv, idx):
    if uv[idx] is None or idx < 3 or idx+1 >= len(uv):
        return False, False, False, False, False, False
    a, b, c = uv[idx]
    western = b > TOL
    issue = western and None not in uv[idx-3:idx]
    scored = issue and uv[idx+1] is not None
    basic = western and a-b > 1.1+TOL and c-b > 1.1+TOL
    trend = False
    if issue:
        bound = 7.3+4*b-uv[idx-3][1]+3*TOL
        trend = 3*a > bound and 3*c > bound
    direct = uv[idx+1]
    follow = direct is not None and min(direct[0], direct[2]) > TOL and direct[1] < -TOL
    return western, issue, scored, basic, trend, follow


def run(data, results, out):
    qc = {r["station"]: r for r in read_file(results/"quality.csv")}
    assert len(qc) == 67
    original = {(a["station"], a["month"]): a for a in read_file(results/"primary.csv")}
    listed = {(r["station"], r["mode"], r["month"]):(int(r["b_hit"]), int(r["t_hit"]))
              for r in read_file(results/"flags.csv")}
    net = {(r["mode"], r["cohort"], r["month"]):r for r in read_file(results/"networks.csv")}
    counts = defaultdict(Counter)
    tests = []
    start = monotonic()
    for num, (c, prior) in enumerate(qc.items(), 1):
        raw, independent = load(data, c)
        for key in ("reports", "scheduled", "blank", "A", "B", "qa_removed", "missing",
                    "valid_levels", "exact40", "endpoints", "intermediate", "tight"):
            assert independent[key] == int(prior[key]), (c, key)
        delta = 0.0
        for mode in MODES:
            months = [monthly(raw[t], mode) for t in INDEX]
            winds = [u for d, u in months]
            flags = [classify(winds, i) for i in range(len(winds))]
            common = all(flags[INDEX.index(t)][2] for t in TARGETS)
            for i, (west, issue, elig, b, tr, follow) in enumerate(flags):
                month = INDEX[i]
                tag = (c, mode, month)
                assert (b, tr) == listed.pop(tag, (0, 0)), (tag, b, tr)
                if mode == "main":
                    prev = original[c, month]
                    assert months[i][0] == int(prev["days"])
                    assert (winds[i] is None) == (prev["u40"] == "")
                    assert (west, issue, elig, b, tr) == tuple(
                        int(prev[k]) for k in ["current", "issue", "eligible", "b_hit", "t_hit"])
                    if winds[i] is not None:
                        err = max(abs(x-float(prev[key])) for x, key in
                                  zip(winds[i], ("u50", "u40", "u30")))
                        delta = max(delta, err)
                        assert err < 5.1e-11
                    if elig:
                        assert int(prev["next_triplet"]) == follow
                if c == SG or not 3 <= i < len(INDEX)-1:
                    continue
                for key in (("external", "both_dec") if common else ("external",)):
                    counter = counts[mode, key, month]
                    counter["total"] += 1
                    counter["available"] += winds[i] is not None
                    counter["already_nonpositive"] += (winds[i] is not None and not west)
                    for name, ok in [("current", west), ("issue", issue), ("eligible", elig)]:
                        counter[name] += ok
                        counter[name+"_b"] += ok and b
                        if name != "current":
                            counter[name+"_t"] += ok and tr
                    counter["both"] += b and tr and elig
                    counter["local_next"] += elig and follow
                    counter["local_b"] += elig and b and follow
                    counter["local_t"] += elig and tr and follow
        tests.append(dict(station=c, seen=independent["reports"], verified_months=len(winds),
                          valid=sum(original[c, m]["u40"] != "" for m in INDEX),
                          largest_abs_delta=delta))
        if num % 5 == 0:
            print(num, round(monotonic()-start, 2), flush=True)
    assert not listed
    for tag, ref in net.items():
        for k, x in ref.items():
            if k in ("mode", "cohort", "month", "target"):
                continue
            if k.endswith("_vote"):
                n = counts[tag][k.split("_")[0]]
                wanted = str(int(counts[tag][k[:-5]] > n//2)) if n >= 5 else ""
            else:
                wanted = str(counts[tag][k])
            assert x == wanted, (tag, k, x, wanted)
    out.mkdir(exist_ok=True, parents=True)
    with (out/"validation.csv").open("w", encoding="utf8", newline="") as dst:
        writer = csv.DictWriter(dst, fieldnames=list(tests[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(tests)
    print(len(qc), len(original), len(net), max(t["largest_abs_delta"] for t in tests))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    run(*map(Path, sys.argv[1:4]))
