"""Reconstruct 30-50 hPa winds from IGRA v2.2. Standard library only.
Data: Durre et al. (2016), NOAA NCEI, https://doi.org/10.7289/V5X63K0Q
Nominal 00 and 12 UTC, dates in 1990-2025. The hash covers the study interval,
so later data appended to the period-of-record files do not affect the check.
"""
import argparse
from bisect import bisect_left
from calendar import monthrange
from collections import Counter, defaultdict
import csv
from datetime import date
from hashlib import sha256
from math import fsum, log, radians, sin
from pathlib import Path
from random import Random
from statistics import fmean
from zipfile import ZipFile

SITES = {
    "SNM00048698": "8ecee6c825cce950ae5dd98ec89939af9e8560e818a42c4c620505e7dd74629c",
    "MYM00096413": "ea2fc3e2298466d0e838a4975cf3cd0c51ee8b469da435f53c634bfcfcc76520",
}
LEVELS = (50, 45, 40, 35, 30)
HOURS = (0, 12)
DATES = [f"{y}-{m:02d}" for y in range(1990,2026) for m in range(1,13)]
SPECIAL = ["2015-12","2016-01","2016-02","2016-03","2019-10","2019-11","2019-12","2020-01"]
NEED = 15


def u(direction, decimeters):
    if not (0 <= direction <= 360 and decimeters >= 0):
        return None
    if direction in (0, 180, 360):
        return 0.
    return -decimeters * sin(radians(direction)) / 10


def wind(profile, p, linear=False):
    """Return u and the full bracketing width in Pa. No extrapolation."""
    if p in profile:
        return profile[p], 0
    all_p = sorted(profile)
    j = bisect_left(all_p, p)
    if j == 0 or j == len(all_p):
        raise ValueError("No bracket")
    a, b = all_p[j-1:j+1]
    t = (p-a)/(b-a) if linear else log(p/a)/log(b/a)
    return profile[a] * (1-t) + profile[b] * t, b-a


def inspect(records, audit):
    levels = defaultdict(list)
    for r in records:
        if r[:1] not in (b"1", b"2"):
            continue
        p = int(r[9:15])
        if not 3000 <= p <= 5000:
            continue
        flag = r[15:16].decode("ascii").strip() or "blank"
        assert flag in {"blank", "A", "B"}
        audit["PFLAG_"+flag] += 1
        speed = u(int(r[40:45]), int(r[46:51]))
        if speed is None:
            audit["missing_or_invalid"] += 1
            continue
        if levels[p]:
            audit["repeated_pressure"] += 1
        levels[p].append(speed)
    prof = {p:fmean(values) for p, values in levels.items()}
    ends = 3000 in prof and 5000 in prof
    # Exploratory single-level recovery. Keep valid brackets even when the
    # sounding fails the primary two-endpoint requirement.
    detail = dict(has30=int(3000 in prof), has50=int(5000 in prof), complete=int(ends))
    for h in (45,40):
        level = 100*h
        if prof and min(prof) <= level <= max(prof):
            val, gap = wind(prof, level)
            detail["available"+str(h)] = val
            detail["width"+str(h)] = gap/100
        else:
            detail["available"+str(h)] = detail["width"+str(h)] = None
    if not ends:
        audit["no_endpoints"] += 1
        return None, detail
    rec = {}
    for h in LEVELS:
        rec["u"+str(h)], gap = wind(prof, 100*h)
        if h not in (30,50):
            rec["gap"+str(h)] = gap/100
            rec["linear"+str(h)] = wind(prof, 100*h, linear=True)[0]
    rec["coarse45"] = wind({p: prof[p] for p in (3000,5000)},4500)[0]
    assert min(rec["u30"],rec["u50"])-1e-12 <= rec["coarse45"] <= max(rec["u30"],rec["u50"])+1e-12
    return rec, detail


def profiles(root, site):
    rows = defaultdict(dict)
    reported = defaultdict(dict)
    seen, audit, digest = set(), Counter(), sha256()
    with ZipFile(root/(site+"-data.txt.zip")) as archive, archive.open(site+"-data.txt") as f:
        while True:
            h = f.readline()
            if not h:
                break
            assert h[0:1] == b"#" and h[1:12].decode() == site
            count, year = int(h[32:36]), int(h[13:17])
            if not 1990 <= year <= 2025:
                for _ in range(count):
                    f.readline()
                continue
            records = [f.readline() for _ in range(count)]
            digest.update(h)
            digest.update(b"".join(records))
            audit["profiles"] += 1
            hour = int(h[24:26])
            if hour not in HOURS:
                continue
            d = date(year,int(h[18:20]),int(h[21:23])).isoformat()
            if (d,hour) in seen:
                raise ValueError(f"Repeated date and hour at {site} on {d}")
            seen.add((d,hour))
            audit["scheduled"] += 1
            rec, reported[d][hour] = inspect(records,audit)
            if rec is not None:
                audit["used"] += 1
                rows[d][hour] = rec
    if digest.hexdigest() != SITES[site]:
        raise ValueError(f"{site}: the 1990-2025 subset changed, check archive vintage and line endings")
    return rows, audit, reported


def days(m):
    y, k = map(int, m.split("-"))
    return [m+f"-{i:02d}" for i in range(1, monthrange(y,k)[1]+1)]


def valid(xs):
    return [x for x in xs if x is not None]


def avg(xs, minimum=1):
    xs = valid(xs)
    return fmean(xs) if len(xs) >= minimum else None


def summarize(site, month, data):
    dated = [data.get(d, {}) for d in days(month)]
    recs = [record for pair in dated for record in pair.values()]

    def daily(field, predicate=lambda pair, hour: True):
        return [avg([s[field] for hour,s in pair.items() if predicate(pair,hour)]) for pair in dated]

    row = dict(site=site, month=month, soundings=len(recs),
               days=sum(bool(pair) for pair in dated))
    for p in LEVELS:
        row[f"u{p}"] = avg(daily(f"u{p}"), NEED)
    for p in (45,40,35):
        code = "gap"+str(p)
        row["direct"+str(p)] = sum(rec[code] == 0 for rec in recs)
        row["linear"+str(p)] = avg(daily("linear"+str(p)), NEED)
    row["coarse45"] = avg(daily("coarse45"), NEED)
    row["per_launch45"] = avg([s["u45"] for s in recs]) if row["days"] >= NEED else None
    for label, keep in [
        ("utc00",lambda pair,h:h==0), ("utc12",lambda pair,h:h==12),
        ("paired",lambda pair,h:len(pair)==2),
        ("gap10",lambda pair,h:pair[h]["gap45"]<=10),
        ("gap5",lambda pair,h:pair[h]["gap45"]<=5),
        ("exact",lambda pair,h:pair[h]["gap45"]==0),
    ]:
        v = daily("u45",keep)
        row[label+"_days"] = len(valid(v))
        row[label+"_45"] = avg(v,NEED)
    for p in (40,45):
        row["split"+str(p)] = (int(row["u50"]>0 and row["u30"]>0 and row["u"+str(p)]<0)
                               if row["days"] >= NEED else None)
    return row

def uncertainty(month, data):
    # Same circular blocks for both sites and levels. One entry per calendar
    # day, including missing days. For November each draw is six 5-day blocks.
    dates = days(month)
    length = len(dates)
    series = {}
    for site in data:
        for h in (45,40):
            series[site, h] = [avg([rec["u"+str(h)] for rec in data[site].get(d,{}).values()]) for d in dates]
    dist = {key:[] for key in series}
    rng = Random(20261227)
    for _ in range(10000):
        starts = [rng.randrange(length) for _ in range((length+4)//5)]
        draw = [(i+j)%length for i in starts for j in range(5)][:length]
        for key,v in series.items():
            if (a:=avg([v[j] for j in draw],NEED)) is not None:
                dist[key].append(a)
    result = []
    for key, v in series.items():
        skip = valid([avg(v[:i]+v[i+5:],NEED) for i in range(length-4)])
        samples = sorted(dist[key])
        n = len(samples)
        enough = len(valid(v)) >= NEED
        result.append(dict(site=key[0], month=month, level=key[1], days=len(valid(v)),
                           mean=avg(v, NEED), negative_days=sum(x<0 for x in valid(v)),
                           deletions=len(skip), delete_min=min(skip) if skip else None,
                           delete_max=max(skip) if skip else None,
                           draws=n, lower=samples[(25*n-1)//1000] if enough and n else None,
                           upper=samples[(975*n-1)//1000] if enough and n else None))
    return result


def paired_sites(data, month):
    a,b = list(data.values())
    out = dict(month=month)
    hours = [(d,h) for d in days(month) for h in HOURS if h in a.get(d,{}) and h in b.get(d,{})]
    out["common_hours"] = len(hours)
    out["days"] = len(set(d for d,h in hours))
    for site, by_day in data.items():
        for level in (45,40):
            daily = [avg([by_day[day][h]["u"+str(level)] for d,h in hours if day==d])
                     for day in days(month)]
            out[f"{site}_{level}"] = avg(daily,NEED)
    return out


def coverage(site, month, reported):
    out = dict(site=site, month=month)
    by_day = [reported.get(day,{}) for day in days(month)]
    for h in (45,40):
        key = "available"+str(h)
        pairs = [[s[key] for s in pair.values() if s[key] is not None] for pair in by_day]
        paired = [avg(v) for v in pairs if len(v)==2]
        one = [v[0] for v in pairs if len(v)==1]
        vals = [val for v in pairs for val in v]
        pre = "level"+str(h)+"_"
        summary = dict(profiles=len(vals), days=len(one+paired), two_days=len(paired),
                       day_mean=avg(one+paired, NEED), paired_mean=avg(paired,NEED),
                       single_day_mean=avg(one), launch_mean=avg(vals) if len(one+paired)>=NEED else None)
        out.update({pre+k:v for k,v in summary.items()})
    return out


def tipping(site, data, reported):
    # November 2019 only. Source has one header for each of the two hours daily.
    dates = days("2019-11")
    assert all(set(reported[d]) == set(HOURS) for d in dates)
    for name,by_day,field in [("primary",data,"u45"),("level",reported,"available45")]:
        hours = [{h:s[field] for h,s in by_day.get(d,{}).items() if s[field] is not None}
                 for d in dates]
        pairs = [r for r in hours if len(r)==2]
        single = [r for r in hours if len(r)==1]
        daily = [avg(r.values()) for r in hours]
        print(site,name,"single / both",len(single),len(pairs),
              "day means",avg(daily),avg([avg(r.values()) for r in single]),
              avg([avg(r.values()) for r in pairs]))
        if single and all(d is not None for d in daily):
            print("matched hours", [avg([r[h] for r in pairs]) for h in HOURS])
            absent = len(single)
            bound = -2*fsum(daily)/absent
            tip = -fsum(v for r in hours for v in r.values())/absent
            print("missing mean for zero",tip,"max increment to reach zero",bound,
                  "complete days exceeding it",sum(abs(v[0]-v[12])>bound for v in pairs))
            print("five-day maximum (mean, first day)",max((avg(daily[:i]+daily[i+5:]),i+1)
                                                         for i in range(len(dates)-4)))


def compare(kit, rows):
    with kit.open(encoding="utf-8") as f:
        reference = {r["month"]:r for r in csv.DictReader(f)}
    assert sorted(reference) == DATES
    for site in SITES:
        usable = [r for r in rows if r["site"]==site and r["days"]>=NEED]
        print(site,"months",len(usable),"direct45",sum(r["direct45"] for r in usable))
        for p in (45,40):
            print("split",p,[r["month"] for r in usable if r["split"+str(p)]])
        if site != "SNM00048698":
            continue
        for p in LEVELS:
            label = "fine30_10" if p == 30 else f"U{p}_10"
            vals = [(r["u"+str(p)],int(reference[r["month"]][label])/10) for r in usable]
            diffs = [x-y for x,y in vals]
            print("level",p,"bias",fmean(diffs),"MAE",fmean(map(abs,diffs)),
                  "opposite signs",[r["month"] for r, (a,b) in zip(usable,vals) if a*b<0])


def write(folder, name, rows):
    with (folder/name).open("x", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k:f"{v:.8f}" if isinstance(v,float) else v for k,v in row.items()})


def checks():
    assert [u(d,100) for d in (0,90,180,270,360)] == [0.,-10.,0.,10.,0.]
    assert u(90,-8888) is None and u(-9999,0) is None
    assert abs(wind({4000:-2,5000:2},4500,True)[0]) < 1e-12
    assert abs(wind({3200:0,5000:2},4000)[0]-1) < 1e-12
    assert wind({4000:1,4500:-7,5000:5},4500) == (-7,0)
    assert avg([2.,-3.,None],3) is None
    try:
        wind({4000:0,5000:2},3000)
    except ValueError:
        return
    raise AssertionError("Unbracketed level should have failed")


def run(root, kit, out):
    checks()
    data, rows, counts = {}, [], []
    extra, daily = [], []
    for site in SITES:
        data[site], audit, reported = profiles(root, site)
        extra.extend(coverage(site,m,reported) for m in DATES)
        tipping(site,data[site],reported)
        for day in days("2019-11"):
            for hour in HOURS:
                daily.append(dict(site=site,date=day,hour=hour,**reported[day][hour]))
        print(site,dict(audit),flush=True)
        counts.append(dict(site=site, **{k:audit[k] for k in
            ["profiles","scheduled","used","no_endpoints","PFLAG_blank","PFLAG_A",
             "PFLAG_B","missing_or_invalid","repeated_pressure"]}))
        rows.extend(summarize(site, m, data[site]) for m in DATES)
    compare(kit,rows)
    diagnostic = [r for m in SPECIAL for r in uncertainty(m, data)]
    common = [paired_sites(data,m) for m in DATES]
    if out:
        out.mkdir()
        write(out,"profiles.csv",rows)
        write(out,"stability.csv",diagnostic)
        write(out,"aligned.csv",common)
        write(out,"counts.csv",counts)
        write(out,"single_level.csv",extra)
        write(out,"november.csv",daily)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("root",type=Path)
    ap.add_argument("kit",type=Path)
    ap.add_argument("out",type=Path)
    args = ap.parse_args()
    if not __debug__:
        ap.error("Run without -O")
    run(args.root,args.kit,args.out)
