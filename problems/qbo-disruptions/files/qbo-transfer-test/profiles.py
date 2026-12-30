"""Process the frozen 67-station IGRA 2.2 inventory, retaining monthly data only."""
from collections import Counter, defaultdict
from hashlib import sha256
from math import fsum, sin, radians, log
from pathlib import Path
from time import monotonic
from zipfile import ZipFile
import csv
import re
import sys

SG = "SNM00048698"
MONTHS = tuple(f"{y:04d}-{m:02d}" for y in range(1990, 2026) for m in range(1, 13))
MODES = ("main", "middle", "tight", "only00", "only12", "days15", "paired", "ends")
WINDOW = ("2019-11", "2019-12", "2020-01")
MIN_DAYS = {k: 15 if k == "days15" else 10 for k in MODES}


def read(f):
    with f.open(encoding="utf8") as src:
        return list(csv.DictReader(src))


def write(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for r in rows:
            writer.writerow({k: format(v, ".17g") if isinstance(v, float) else v for k, v in r.items()})


def stations(root):
    ref = read(root/"sites.csv")
    assert len(ref) == len({r["station"] for r in ref}) == 67
    assert all(re.fullmatch("[A-Z]{2}M[0-9]{8}", r["station"]) for r in ref)
    assert ref[0]["station"] == SG
    return ref


def wind(degrees, tenths):
    if degrees % 180 == 0:
        return 0.0
    return -tenths/10*sin(radians(degrees))


def interp(a, va, b, vb):
    assert a <= 4000 <= b
    if a == b:
        return va
    w = log(4000/a)/log(b/a)
    return (1-w)*va+w*vb


def layer(levels):
    if not {3000, 5000} <= levels.keys():
        return None
    u = {p: wind(*v) for p, v in levels.items()}
    a = max(p for p in u if p <= 4000)
    b = min(p for p in u if p >= 4000)
    return u[5000], interp(a, u[a], b, u[b]), u[3000], b-a


def parse(src, code, prior_window):
    full = sha256()
    old = sha256()
    count, flags, sources = Counter(), Counter(), Counter()
    records = defaultdict(dict)
    with ZipFile(src) as z:
        assert z.namelist() == [code+"-data.txt"]
        with z.open(code+"-data.txt") as f:
            for h in f:
                assert h[0] == 35 and h[1:12].decode() == code
                n = int(h[32:36])
                if not b"1990" <= h[13:17] <= b"2025":
                    for _ in range(n):
                        next(f)
                    continue
                m = h[13:17].decode()+"-"+h[18:20].decode()
                hh, dd = int(h[24:26]), int(h[21:23])
                data = [next(f) for _ in range(n)]
                block = h+b"".join(data)
                full.update(block)
                if m in WINDOW:
                    old.update(block)
                count["reports"] += 1
                if hh not in (0, 12):
                    continue
                srcname = h[37:45].decode().strip() or "blank"
                sources[srcname] += 1
                count["scheduled"] += 1
                levels = {}
                conflict = False
                for row in data:
                    if row[:1] not in (b"1", b"2"):
                        continue
                    p = int(row[9:15])
                    if not 3000 <= p <= 5000:
                        continue
                    flags[row[15:16].decode()] += 1
                    d, s = int(row[40:45]), int(row[46:51])
                    if -8888 in (d, s):
                        count["qa_removed"] += 1
                    elif -9999 in (d, s):
                        count["missing"] += 1
                    elif not 0 <= d <= 360 or not 0 <= s < 99999:
                        count["invalid"] += 1
                    else:
                        count["valid_levels"] += 1
                        if p in levels:
                            count["duplicates"] += 1
                            if (d, s) != levels[p]:
                                conflict = True
                        levels[p] = (d, s)
                count["conflicting"] += int(conflict)
                if (dd, hh) in records[m]:
                    count["duplicate_times"] += 1
                    records[m][dd, hh] = None
                else:
                    records[m][dd, hh] = None if conflict else layer(levels)
    assert set(records) <= set(MONTHS)
    assert set(flags) <= {" ", "A", "B"}, flags
    assert old.hexdigest() == prior_window, (code, "old three-month window has changed")
    for month, rec in records.items():
        for v in rec.values():
            if v is not None:
                count["endpoints"] += 1
                count["exact40"] += int(v[3] == 0)
                count["tight"] += int(v[3] <= 500)
                count["intermediate"] += int(v[3] < 2000)
    assert sum(flags.values()) == sum(count[k] for k in ["qa_removed", "missing", "invalid", "valid_levels"])
    fields = ("reports scheduled qa_removed missing invalid valid_levels duplicates "
              "conflicting duplicate_times endpoints exact40 tight intermediate").split()
    audit = dict(station=code, **{k: count[k] for k in fields},
                 blank=flags[" "], A=flags["A"], B=flags["B"],
                 sources=" ".join(f"{name}={v}" for name, v in sorted(sources.items())),
                 selected_sha256=full.hexdigest())
    return records, audit


def average(rec, mode):
    byday = defaultdict(list)
    mask = exact = middle = tight = 0
    for (day, hour), result in sorted(rec.items()):
        if result is None:
            continue
        a, b, c, width = result
        if mode == "middle" and width == 2000:
            continue
        if mode == "tight" and width > 500:
            continue
        if (mode == "only00" and hour) or (mode == "only12" and not hour):
            continue
        if mode == "paired" and rec.get((day, 12-hour)) is None:
            continue
        if mode == "ends":
            b = interp(3000, c, 5000, a)
        mask += 1
        exact += int(width == 0)
        middle += int(width < 2000)
        tight += int(width <= 500)
        byday[day].append((a, b, c))
    days = len(byday)
    y = dict(days=days, launches=mask, middle=middle, exact40=exact, tight=tight)
    values = ("", "", "")
    if days >= MIN_DAYS[mode]:
        values = tuple(fsum(fsum(p[j] for p in obs)/len(obs) for obs in byday.values())/days
                       for j in range(3))
    y.update(zip(("u50", "u40", "u30"), values))
    return y


def run(data, ref, cache):
    start = monotonic()
    stats = []
    for j, info in enumerate(stations(ref), 1):
        code = info["station"]
        records, row = parse(data/(code+"-data.txt.zip"), code, info["window_sha256"])
        stats.append(row)
        samples = [dict(mode=k, month=m, **average(records[m], k)) for k in MODES for m in MONTHS]
        write(cache/(code+".csv"), samples)
        print(j, code, row["endpoints"], round(monotonic()-start, 2), flush=True)
    write(cache/"quality.csv", stats)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    run(*map(Path, sys.argv[1:4]))
