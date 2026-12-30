"""Exact majority probabilities and a finite bound for every odd vote count >=5."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb, lcm
from pathlib import Path
import sys

from describe import read, write

SIZES = tuple(range(2, 9))
BINS = {m: comb(10, m) for m in SIZES}


def load(folder, files, o):
    normal = read(folder/f"origin{o}.csv")
    reverse = read(folder/f"hist{o}.csv")
    assert len(normal) == len(reverse) == 79*7
    checks = {}
    if o == 1:
        for m in (5, 8):
            data = read(files/f"color-add-speaker/t{10-m}.csv")
            for r in data:
                if int(r["m"]) == m:
                    checks[int(r["id"]), m] = r
    tables, regions, alerts = {}, {}, {}
    max_mean = 0
    for a, b in zip(normal, reverse):
        for key, value in a.items():
            if key.startswith(("mean_", "error_")):
                max_mean = max(max_mean, abs(float(value)-float(b[key])))
            else:
                assert value == b[key], (o, a["id"], key, value, b[key])
        i, m = int(a["id"]), int(a["m"])
        assert int(a["origin"]) == o and (i, m) not in tables
        if o == 1 and m in (5, 8):
            ref = checks[i, m]
            for key in ("splits", "edge", "ring", "both"):
                assert a[key] == ref[key]
        d = BINS[m]
        u = [int(z) for z in b["distribution"].split()]
        assert len(u) == d+1 and min(u) >= 0 and sum(u) == int(a["sets"])
        assert sum(j*v for j, v in enumerate(u)) == int(a["both"])
        assert sum(j*j*v for j, v in enumerate(u)) == int(a["squares"])
        assert u[0] == int(a["none"]) and u[-1] == int(a["all"])
        assert sum(u[d//2+1:]) == int(a["majority"])
        tables[i, m] = u
        alerts[i, m] = int(a["near_edge"])+int(a["near_ring"])
        regions[i] = a["area"]
    assert len(regions) == 79 and max_mean < 1e-15
    return tables, regions, alerts, max_mean


@lru_cache(None)
def vote_values(d, count):
    """Numerators over denominator d**count, conditional on one ten-set."""
    assert count >= 1 and count % 2
    half = count//2
    arr = [sum(comb(count, j)*g**j*(d-g)**(count-j)
               for j in range(half+1, count+1)) for g in range(d+1)]
    assert all(v+w == d**count for v, w in zip(arr, reversed(arr)))
    assert arr[0] == 0 and arr[-1] == d**count
    return arr


def vote(h, count):
    d = len(h)-1
    return F(sum(x*y for x, y in zip(h, vote_values(d, count))), sum(h)*d**count)


def combine(tables, alerts, persons):
    sizes = {i: sum(tables[i, 2]) for i in persons}
    full = lcm(*sizes.values())
    agg, worst = {}, {}
    for m in SIZES:
        a = [0]*(BINS[m]+1)
        risk = 0
        for i in persons:
            assert sum(tables[i, m]) == sizes[i]
            scale = full//sizes[i]
            risk += scale*alerts[i, m]
            for j, y in enumerate(tables[i, m]):
                a[j] += scale*y
        assert sum(a) == full*len(persons)
        agg[m] = a
        worst[m] = F(risk, sum(a))
    return agg, worst


def certificate(h, m, details=None, origin=None, start=5):
    """Compare 6 to m in one pool by integrating the signed survival on a common grid."""
    assert m != 6 and sum(h[6]) == sum(h[m])
    D = lcm(BINS[6], BINS[m])
    norm = sum(h[m])
    jumps = {}
    for size, sign in [(6, 1), (m, -1)]:
        d = BINS[size]
        for g in range(d//2+1, d+1):
            x = (2*g-d)*(D//d)
            jumps[x] = jumps.get(x, 0) + sign*(h[size][g]-h[size][d-g])
    # psi(x/D) = primitive/denom for the selected base ballot.
    assert start in (5, 7)
    denom = 16*D**5 if start == 5 else 32*D**7
    tail = sum(jumps.values())
    previous = area = 0
    best, at = None, 0
    for x, change in sorted(jumps.items()):
        if start == 5:
            primitive = 15*x*D**4-10*x**3*D**2+3*x**5
        else:
            primitive = 35*x*D**6-35*x**3*D**4+21*x**5*D**2-5*x**7
        area += (primitive-previous)*tail
        bound = F(area, 2*norm*primitive)
        if best is None or bound < best:
            best, at = bound, F(x, D)
        if details is not None:
            details.append(dict(origin=origin, other=m, x=x, D=D, tail=tail, norm=norm,
                                integral_numerator=area, primitive=primitive, bound=bound))
        previous = primitive
        tail -= change
    assert tail == 0 and previous == denom//2
    assert F(area, norm*denom) == vote(h[6], start)-vote(h[m], start)
    return best, at


def analyse(folder, files, out):
    out.mkdir(exist_ok=True, parents=True)
    vote_rows, comparison, proof, summary = [], [], [], []
    for o in (1, 2, 3, 4):
        t, regions, alerts, error = load(folder, files, o)
        ids = sorted(regions)
        h, bad = combine(t, alerts, ids)
        winners = {}
        for m in SIZES:
            a, d = h[m], BINS[m]
            atom = F(a[d//2], sum(a)) if d % 2 == 0 else F(0)
            strict = F(sum(a[d//2+1:]), sum(a))
            row = dict(origin=o, m=m, d=d, half=atom, strict=strict,
                       weak=strict+atom, infinite=strict+atom/2,
                       alert_rosters=bad[m])
            for z in (1, 3, 5, 7, 9, 15, 31, 101):
                row["v"+str(z)] = vote(a, z)
            vote_rows.append(row)
        for name in ("v1", "v3", "v5", "strict", "weak", "infinite"):
            w = sorted(vote_rows[-7:], key=lambda r: r[name], reverse=True)
            assert w[0][name]-w[1][name] > 2*max(bad.values())
            winners[name] = w[0]["m"]
        assert winners["v1"] == 5
        assert all(winners[k] == 6 for k in ("v5", "strict", "weak", "infinite"))
        low = []
        for m in SIZES:
            if m == 6:
                continue
            lower, x = certificate(h, m, proof, o)
            pert = bad[6]+bad[m]
            assert lower > pert
            low.append(lower-pert)
            comparison.append(dict(origin=o, other=m, gap1=vote(h[6], 1)-vote(h[m], 1),
                                   gap3=vote(h[6], 3)-vote(h[m], 3),
                                   gap5=vote(h[6], 5)-vote(h[m], 5),
                                   lower=lower, point=str(x), perturb=pert,
                                   safe=lower-pert))
        # These are sensitivity checks. A nonpositive lower bound is inconclusive.
        subsets = [("all", ids)] + [("except_"+r, [i for i in ids if regions[i] != r])
                                     for r in sorted(set(regions.values()))]
        subsets.extend(("without_"+str(j), [i for i in ids if i != j]) for j in ids)
        for key, sub in subsets:
            data, err = combine(t, alerts, sub)
            values = {"v"+str(z): [vote(data[m], z) for m in SIZES] for z in (1, 3, 5, 7)}
            lower = min(certificate(data, m)[0]-err[6]-err[m] for m in SIZES if m != 6)
            seven = min(certificate(data, m, start=7)[0]-err[6]-err[m] for m in SIZES if m != 6)
            winners_sub = {name: " ".join(str(m) for m, v in zip(SIZES, arr) if v == max(arr))
                           for name, arr in values.items()}
            summary.append(dict(origin=o, group=key, n=len(sub), **winners_sub,
                                lower=lower, lower7=seven, gap5=values["v5"][4]-values["v5"][3],
                                gap7=values["v7"][4]-values["v7"][3],
                                max_mean_change=error))
        print(o, winners, "safe bound", float(min(low)), "max difference", error)
    write(out, "votes", vote_rows)
    write(out, "margins", comparison)
    write(out, "prefix", proof)
    write(out, "subsets", summary)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    analyse(*map(Path, sys.argv[1:4]))
