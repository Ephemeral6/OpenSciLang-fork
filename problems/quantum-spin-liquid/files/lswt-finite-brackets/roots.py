"""Find rational brackets in a scaled coordinate. Only proven signs move endpoints."""
from pathlib import Path
import csv
import sys
from flint import arb as R, ctx
from series import neel, stripe

DIGITS = 22
UNIT = 10**DIGITS
SPINS = [1, 2, 3, 4, 5, 6, 10, 20, 40, 100, 200]  # twice the spin
SEARCH = (760, 44, 9, 20, 13)
CHECK = (1040, 56, 13, 26, 24)


def constants(side, twice):
    assert side in ("N", "C") and twice >= 1
    z = R(twice)
    L0 = R.pi()*((z+R(1)/2).sqrt() if side == "N" else z+1)
    base = 4*(-L0).exp()
    scale = base*L0 if side == "N" else base.sqrt()
    return base, scale


def sample(side, twice, tick, setting):
    prec, k, q, r, blocks = setting
    assert ctx.prec == prec
    base, scale = constants(side, twice)
    shift = R(tick)/UNIT*scale
    e = base*(1+shift)
    loss = neel(e, k, q, r) if side == "N" else stripe(e, blocks)
    return e, R(twice)/2-loss, shift


def locate(side, twice):
    a, b = 0, (2 if side == "N" else 16)*UNIT
    ctx.prec = SEARCH[0]
    def value(x):
        return sample(side, twice, x, SEARCH)[1]
    assert value(a) < 0 < value(b)
    calls = 2
    while b-a > 1:
        c = (a+b)//2
        z = value(c)
        calls += 1
        if z > 0:
            b = c
        elif z < 0:
            a = c
        else:
            raise ArithmeticError((side, twice, c, z))
    return a, b, calls


def show(x):
    return x.str(38, radius=True)


def confirm(side, twice, a, b, calls):
    assert b == a+1 and a > 0
    values = []
    for setting in SEARCH, CHECK:
        ctx.prec = setting[0]
        lo = sample(side, twice, a, setting)
        hi = sample(side, twice, b, setting)
        assert 0 < lo[0] < hi[0] <= R(1)/2
        assert lo[1] < 0 < hi[1] and lo[2] > 0
        values.append((lo, hi))
    for old, new in zip(*values):
        assert all(x.overlaps(y) for x, y in zip(old, new))
    lo, hi = values[-1]
    base, scale = constants(side, twice)
    eps = lo[0].union(hi[0])
    rel = lo[2].union(hi[2])
    assert eps > base and eps.rad() < eps*R("1e-21")
    return dict(side=side, twice_spin=twice, digits=DIGITS, a=a, b=b, evaluations=calls,
                leading=show(base), scale=show(scale), distance=show(eps),
                relative_excess=show(rel), m_low=show(lo[1]), m_high=show(hi[1]),
                coarse_low=show(values[0][0][1]), coarse_high=show(values[0][1][1]))


def save(out, name, rows):
    out.mkdir(parents=True, exist_ok=True)
    with (out/(name+".csv")).open("w", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def run(out):
    boxes = []
    for side in "N", "C":
        for twice in SPINS:
            a, b, calls = locate(side, twice)
            row = confirm(side, twice, a, b, calls)
            boxes.append(row)
            print(side, twice, a, R(row["distance"]).str(12),
                  R(row["relative_excess"]).str(8), flush=True)
    save(out, "roots", boxes)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all checks")
    run(Path(sys.argv[1]))
