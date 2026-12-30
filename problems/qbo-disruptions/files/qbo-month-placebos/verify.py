"""Check every yes and no answer independently, without importing the search."""
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
from collections import defaultdict
from bisect import bisect_left
from time import monotonic
import sys
import csv


def read(path):
    with path.open(encoding="utf8") as f:
        return list(csv.DictReader(f))


def inputs(folder, field):
    allrows = read(folder/"primary.csv")
    raw = defaultdict(dict)
    months = defaultdict(dict)
    for r in allrows:
        if r["station"] != "SNM00048698":
            raw[r["station"]][int(r["month"].replace("-", ""))] = r
    assert len(raw) == 66
    for code, record in raw.items():
        time = sorted(record)
        assert len(time) == 432
        def point(k):
            return record[time[k]]
        for k in range(3, len(time)-1):
            r = point(k)
            full = all(point(j)["u40"] for j in range(k-3, k+1+int(field=="eligible")))
            if not full or F(r["u40"]) <= 0:
                assert r[field] == "0"
                continue
            assert r[field] == "1"
            u = F(r["u40"])
            months[time[k]][code] = (F(r["u30"]), F(r["u50"]), -u, (F(point(k-3)["u40"])-u)/3)
    return {m:[(name, d[name]) for name in sorted(d)]
            for m,d in sorted(months.items()) if len(d)>=5}


def bits(a):
    while a:
        yield (a & -a).bit_length()-1
        a &= a-1


def incidence(data, delta):
    # Sweep each coordinate, retaining the suffix that qualifies.
    lengths = {k:len(v) for k,v in data.items()}
    rows = [r[1] for v in data.values() for r in v]
    N = len(rows)
    allbits = (1<<N)-1
    high = [allbits]*N
    for j in range(4):
        values = [r[j] for r in rows]
        ids = sorted(range(N),key=values.__getitem__)
        sorted_values = [values[i] for i in ids]
        suf = [0]*(N+1)
        for i in range(N-1,-1,-1):
            suf[i] = suf[i+1] | (1<<ids[i])
        for i,v in enumerate(values):
            high[i] &= suf[bisect_left(sorted_values, v-delta)]
    reverse = [0]*N
    for i,row in enumerate(high):
        for u in bits(row):
            reverse[u] |= 1<<i
    start, masks = {}, {}
    a = 0
    for m,n in lengths.items():
        start[m] = a
        masks[m] = ((1<<n)-1)<<a
        a += n
    return high,reverse,start,masks


def maximal(rows):
    # Remove a set only if a larger surviving set already contains it.
    kept = []
    for s in sorted(rows, key=lambda x:(-x.bit_count(), x)):
        if all((s&v)!=s for v in kept):
            kept.append(s)
    return kept


def exclusion(left, right, domains):
    # Intersect allowed target sets with all possible nontrigger choices
    # within each blocking month. Keep inclusion-maximal sets at its end.
    k, l = left.bit_count()//2+1, right.bit_count()//2+1
    def large(s):
        return (s&left).bit_count()>=k and (s&right).bit_count()>=l
    keep = [left|right]
    peak = 0
    for bans in domains:
        need = (len(bans)+1)//2
        next_sets = set()
        for active in keep:
            # A silent row bans every target point it dominates.
            choices = [active & ~r for r in bans if large(active & ~r)]
            if len(choices)<need:
                continue
            if choices.count(active)>=need:
                next_sets.add(active)
                continue
            options = {active:0}
            for j, allowed in enumerate(sorted(choices,key=int.bit_count)):
                nx = {}
                for old, cnt in options.items():
                    reduced = old & allowed
                    if reduced == old:
                        nx[old] = max(nx.get(old,0),cnt+1)
                    else:
                        if large(reduced):
                            nx[reduced] = max(nx.get(reduced,0),cnt+1)
                        nx[old] = max(nx.get(old,0),cnt)
                options = {s:n for s,n in nx.items() if n+len(choices)-j-1>=need}
                peak = max(peak,len(options))
            next_sets.update(options)
        keep = maximal(next_sets)
        if not keep:
            return True, peak
    return False, peak


def check(data, raw, field, tag, delta):
    high, reverse, offset, masks = incidence(data, delta)
    test = read(raw/(field+"_"+tag+".csv"))
    assert len(test) == len(data)*(len(data)-1)//2
    peak, n, largest = 0, 0, 0
    for row, (p,q) in zip(test, combinations(data.keys(), 2)):
        assert int(row["one"]) == p and int(row["two"]) == q
        if int(row["feasible"]):
            assert not row["blockers"]
            enc = int(row["chosen"])
            assert 0 < enc < (1<<(len(data[p])+len(data[q])))
            a = (enc & ((1<<len(data[p]))-1)) << offset[p]
            b = (enc >> len(data[p])) << offset[q]
            assert a.bit_count() == len(data[p])//2+1 and b.bit_count() == len(data[q])//2+1
            trigger = 0
            for j in bits(a|b):
                trigger |= high[j]
            for m, mask in masks.items():
                if m not in (p,q):
                    assert 2*(trigger & mask).bit_count() <= len(data[m]), (field,tag,p,q,m)
            n += 1
        else:
            assert int(row["chosen"]) == 0 and row["blockers"]
            blockers = list(map(int,row["blockers"].split()))
            assert len(set(blockers)) == len(blockers)
            assert p not in blockers and q not in blockers
            largest = max(largest,len(blockers))
            # Local bit positions reduce the integer widths in the DP.
            left = (1<<len(data[p]))-1
            right = ((1<<len(data[q]))-1)<<len(data[p])
            def convert(z):
                return ((z>>offset[p])&left) | (((z>>offset[q])<<len(data[p]))&right)
            domains = [[convert(reverse[j]) for j in bits(masks[b])] for b in blockers]
            domains.sort(key=lambda d: -sum(r.bit_count() for r in d)/len(d))
            no, size = exclusion(left, right, domains)
            assert no, (field, tag, p, q, blockers)
            peak = max(peak,size)
    return dict(pool=field, test=tag, checked=len(test), accepted=n, rejected=len(test)-n,
                largest_blocker_list=largest, peak_states=peak)


def run(source, folder, output):
    cases = []
    start = monotonic()
    g = 10_084_189_155
    for field in ["eligible", "issue"]:
        data = inputs(source, field)
        for tag, d in [("zero", F(0)), ("five_cm", F(1,10)),
                       ("open", F(g-1,30_000_000_000)), ("closed", F(g,30_000_000_000))]:
            res = check(data,folder,field,tag,d)
            cases.append(res)
            print(res,round(monotonic()-start,2),flush=True)
    output.mkdir(exist_ok=True, parents=True)
    with (output/"checked.csv").open("w",encoding="utf8", newline="") as f:
        w = csv.DictWriter(f,fieldnames=list(cases[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(cases)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    run(*map(Path, sys.argv[1:4]))
