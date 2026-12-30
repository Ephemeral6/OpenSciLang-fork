"""Integer enclosures for a majority vote with the ten-person roster redrawn."""
from collections import Counter
from fractions import Fraction as Q
from math import comb
from pathlib import Path
import csv
import sys

SIZES = range(2, 9)
LANGUAGES = 79
END = 27700


def save(folder, name, rows):
    folder.mkdir(exist_ok=True, parents=True)
    with (folder/(name+".csv")).open("w", encoding="utf8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: format(v, ".15g") if isinstance(v, float) else v
                             for k, v in row.items()})


def read(folder, o):
    data = {}
    with (folder/f"origin{o}.csv").open(encoding="utf8") as src:
        for row in csv.DictReader(src):
            i, m, n = [int(row[k]) for k in ("id", "m", "n")]
            assert int(row["origin"]) == o and (i, m) not in data
            d, g = int(row["splits"]), int(row["both"])
            f = int(row["near_edge"])+int(row["near_ring"])
            assert d == comb(n, 10)*comb(10, m) and 0 <= g <= d and f >= 0
            values = (Q(max(0, g-f), d), Q(g, d), Q(min(d, g+f), d))
            assert values[0] > Q(1, 2) or values[-1] < Q(1, 2)
            data[i, m] = (row["language"], values)
    ids = sorted({i for i, m in data})
    assert len(ids) == LANGUAGES and set(data) == {(i, m) for i in ids for m in SIZES}
    return ids, data


def direct(p, b):
    a, d = p.numerator, p.denominator
    t = 2*b+1
    return Q(sum(comb(t, j)*a**j*(d-a)**(t-j) for j in range(b+1, t+1)), d**t)


def profile(ids, data, high, low, mode):
    """Unnormalized signed histogram. Use mode=-1 for the worst contrast."""
    signed = Counter()
    for i in ids:
        for sign, m in ((1, high), (-1, low)):
            p = data[i, m][1][1+mode*sign]
            x = 2*p-1
            assert x
            signed[abs(x)] += sign*(1 if x > 0 else -1)
    return dict(sorted((x, count) for x, count in signed.items() if count))


def short_prefix(weights, b):
    """Exact clipping integrals at a small vote count."""
    last = area = Q(0)
    tail, vals = sum(weights.values()), []
    for x, c in weights.items():
        at = direct((1+x)/2, b)-Q(1, 2)
        area += (at-last)*tail
        vals.append((x, area))
        tail -= c
        last = at
    assert not tail
    return vals


def error(b):
    return (b+1)*(b+2)//2


def traces(weights, unit, end):
    """Floor each positive increment in units 1/unit, omitting zero tails."""
    jump = [0]*(end+1)
    terminal = {}
    for x, c in weights.items():
        a, d = x.numerator, x.denominator
        v, w = d*d-a*a, d*d
        t = unit*a//(2*d)
        jump[0] += c*t
        s = t
        for j in range(1, end+1):
            if t == 0:
                break
            t = t*v*(2*j-1)//(w*2*j)
            jump[j] += c*t
            s += t
        terminal[x] = s
    acc, counts = 0, sum(abs(t) for t in weights.values())
    full = []
    for j, inc in enumerate(jump):
        acc += inc
        margin = counts*error(j)
        full.append((acc-margin, acc+margin))
    assert acc == sum(weights[x]*v for x, v in terminal.items())
    return full, terminal


def long_prefix(weights, terminal, end):
    """Group equal clipped gaps BEFORE applying the integer error bound."""
    tail, partial, norm = sum(weights.values()), 0, 0
    out = []
    for x, c in weights.items():
        centre = partial+tail*terminal[x]
        margin = (norm+abs(tail))*error(end)
        out.append((x, centre-margin, centre+margin))
        tail -= c
        norm += abs(c)
        partial += c*terminal[x]
    assert tail == 0
    return out


def base_cases(ids, data, o):
    small = []
    for b in range(4):
        rates = {m: [sum(direct(data[i, m][1][k], b) for i in ids)/LANGUAGES
                     for k in range(3)] for m in SIZES}
        best = max(SIZES, key=lambda m: rates[m][1])
        second = max((m for m in SIZES if m != best), key=lambda m: rates[m][1])
        assert best == (5 if b < 2 or (o == 1 and b == 2) else 6)
        safe = min(rates[best][0]-rates[m][2] for m in SIZES if m != best)
        assert safe > 0
        for m in SIZES:
            small.append(dict(origin=o, votes=2*b+1, m=m, lower=float(rates[m][0]),
                              rate=float(rates[m][1]), upper=float(rates[m][2]),
                              best=best, runner_up=second, minimum_gap=float(safe)))
    return small


def envelope(ids, data, unit, bits, base, checks):
    """All finite indices for the exceptional comparison, then an infinite tail."""
    full = {}
    terminals = {}
    for mode in (-1, 0, 1):
        weights = profile(ids, data, 6, 5, mode)
        full[mode], terminals[mode] = traces(weights, unit, END)
        for b in range(4):
            v = short_prefix(weights, b)[-1][1]*unit
            assert full[mode][b][0] <= v <= full[mode][b][1]
    # Intervals are deliberately conservative, including for impossible
    # simultaneous perturbations. Certify both sides of the last switch.
    rows, windows = [], []
    scale = LANGUAGES*unit
    for b in range(END+1):
        min_gap = full[-1][b][0]
        max_gap = full[1][b][1]
        lo, hi = full[0][b]
        if b < 2 or b == END:
            assert max_gap < 0 and hi < 0
        else:
            assert min_gap > 0 and lo > 0
        rows.append((min_gap, max_gap, lo, hi))
    # Only store decisive witnesses and contiguous-range extrema.
    for a, b in [(0, 1), (2, 9), (10, 99), (100, 999), (1000, 9999),
                 (10000, END-2), (END-1, END-1), (END, END)]:
        s = rows[a:b+1]
        argmin = min(range(a, b+1), key=lambda k: rows[k][0])
        argmax = max(range(a, b+1), key=lambda k: rows[k][1])
        windows.append(dict(bits=bits, start=2*a+1, stop=2*b+1, count=len(s),
                            smallest_lower=rows[argmin][0], minimum_at=2*argmin+1,
                            largest_upper=rows[argmax][1], maximum_at=2*argmax+1,
                            scale=scale))
    # Negate the optimistic 6-minus-5 trace to prove 5 beats 6.
    weights = profile(ids, data, 5, 6, -1)
    tail = long_prefix(weights, terminals[1], END)
    assert all(a >= 0 for x, a, b in tail) and tail[-1][1] > 0
    assert tail[-1][1] >= -rows[-1][1]
    for x, lo, hi in tail:
        checks.append(dict(bits=bits, gap=str(x), lo=lo, hi=hi, scale=scale))
    base.append(dict(origin=3, winner=5, other=6, votes=2*END+1, bits=bits,
                     points=len(tail), zeros=sum(lo == hi == 0 for x, lo, hi in tail),
                     minimum=float(min(lo for x, lo, hi in tail)/scale),
                     endpoint_lower=tail[-1][1]/scale))
    return rows, windows


def run(folder, out):
    checks, base, windows, local, limits, early, inputs = [], [], [], [], [], [], []
    for o in range(1, 5):
        ids, data = read(folder, o)
        early += base_cases(ids, data, o)
        for m in SIZES:
            vals = [data[i, m][1][1] for i in ids]
            limits.append(dict(origin=o, m=m, above=sum(p > Q(1, 2) for p in vals),
                               equal=sum(p == Q(1, 2) for p in vals),
                               smallest_margin=float(min(abs(2*p-1) for p in vals))))
            for i in ids:
                who, pp = data[i, m]
                inputs.append(dict(origin=o, id=i, language=who, m=m, low=str(pp[0]),
                                   nominal=str(pp[1]), high=str(pp[2])))
        # 6 dominates all rivals except 5 at origin 3, from 7 votes
        # (origin 1) or 5 votes (other origins).
        b = 3 if o == 1 else 2
        for m in SIZES:
            if m == 6 or (m == 5 and o == 3):
                continue
            weights = profile(ids, data, 6, m, -1)
            vals = short_prefix(weights, b)
            assert all(v >= 0 for x, v in vals) and vals[-1][1] > 0, (o, m)
            base.append(dict(origin=o, winner=6, other=m, votes=2*b+1, bits="exact",
                             points=len(vals), zeros=sum(v == 0 for x, v in vals),
                             minimum=float(min(v for x, v in vals)/LANGUAGES),
                             endpoint_lower=float(vals[-1][1]/LANGUAGES)))
        if o == 3:
            last = None
            for bits in (80, 120):
                unit = 1 << bits
                z, spans = envelope(ids, data, unit, bits, base, checks)
                windows.extend(spans)
                if last is not None:
                    scale = 1 << 40
                    for prior, new in zip(last, z):
                        assert prior[0]*scale <= new[0] <= new[1] <= prior[1]*scale
                        assert prior[2]*scale <= new[2] <= new[3] <= prior[3]*scale
                last = z
                for b in [0, 1, 2, 3, 4, 9, 49, 499, 4999, 9999, 14999, 19999, 24999,
                          END-5, END-4, END-3, END-2, END-1, END]:
                    lo, hi, x, y = z[b]
                    local.append(dict(bits=bits, votes=2*b+1, minimum=lo, maximum=hi,
                                      nominal_lo=x, nominal_hi=y, scale=unit*LANGUAGES))
                print(bits, "6-5, worst bounds at last two vote counts",
                      [[t/(unit*LANGUAGES) for t in row] for row in z[-2:]])
    assert len(early) == 112 and len(base) == 25
    for name, table in [("input_rates", inputs), ("short", early), ("limits", limits),
                        ("certificates", base), ("switch", local), ("windows", windows),
                        ("tail", checks)]:
        save(out, name, table)
    print("short", len(early), "prefix certificates", len(base), "tail rows", len(checks))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    run(Path(sys.argv[1]), Path(sys.argv[2]))
