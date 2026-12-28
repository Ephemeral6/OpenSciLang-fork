"""Lower bounds from a prefix of positive modes, with rational rounding.
This pass does not use the floating point modal totals to form any bound.
"""
from decimal import Decimal
from fractions import Fraction as F
import gzip
from itertools import islice
from pathlib import Path
import re
import sys

from maps import CODES, name
from compare import read, reference
from reduce_maps import write

PI_LO = F("3.141592653589793238462643383279")
PI_HI = PI_LO+F(1, 10**30)
UNIT = 10**15
EPS_R, EPS_H = F(5, 10**5), F(5, 10**8)


def edges(token):
    d = Decimal(token.decode())
    e = F(Decimal(1).scaleb(d.as_tuple().exponent))/2
    return F(d)-e, F(d)+e


def floor_prefix(tokens):
    s = 0
    sums = []
    for n, tok in enumerate(tokens, 1):
        lo, _ = edges(tok)
        s += (max(lo, F(0))*UNIT)//n
        sums.append(s)
    return sums


def selected(file, want):
    # Read selected radial cells a second time, pairing row number with
    # mode and taking fields 1 and 5 straight from the printed decimal text.
    with gzip.open(file, "rb") as f:
        assert f.readline().lower().split(b",")[4] == b"u"
        modes, levels = map(int, re.findall(rb"\d+", f.readline()))
        indices = sorted(want, reverse=True)
        previous = levels+1
        for j in indices:
            skip = (previous-j-1)*modes
            for _ in islice(f, skip):
                pass
            fields = [s.split() for s in islice(f, modes)]
            assert len(fields) == modes and len({r[1] for r in fields}) == 1
            yield j, fields
            previous = j


def main(raw, dns, prior, out):
    assert floor_prefix([b"2.00000000000000000", b"6.00000000000000000"]) == [2*UNIT-1, 5*UNIT-2]
    peak = {v["map"]: int(v["index"]) for v in read(out/"peaks.csv")}
    worst = {v["map"]: int(v["worst_index"]) for v in read(out/"align.csv")
             if v["match"] == "same_index"}
    rows = []
    for tag in CODES:
        data, table, scale = reference(prior, dns, tag)
        Rp = F(scale["exact_max"])+EPS_R
        Rt = F(table[1])+EPS_R
        for j, fields in selected(raw/name(tag), {peak[tag], worst[tag]}):
            wave = [edges(row[0]) for row in fields]
            Rl = max(n*v[0] for n, v in enumerate(wave, 1))/(2*PI_HI)
            Rh = min(n*v[1] for n, v in enumerate(wave, 1))/(2*PI_LO)
            assert Rl <= Rh and 5 < F(fields[0][1].decode()) < 40
            # Exclude Nyquist. Round every term down to a multiple of 1e-15.
            sums = floor_prefix([row[4] for row in fields[:-1]])
            for key, h, upper in [("node", F(data[j-1][3]), Rp),
                                   ("summary_peak", F(table[5]), Rt)]:
                limit = (h+EPS_H)*(upper/Rl)**2
                bound = (limit*UNIT)//1
                first = next((i for i, s in enumerate(sums, 1) if s > bound), None)
                k = first or len(sums)
                gap = F(sums[k-1], UNIT)-limit
                end = F(sums[-1], UNIT)-limit
                assert (first is not None) == (end > 0)
                rows.append(dict(map=tag, index=j, y=float(fields[0][1]), comparison=key,
                                 scale_low=float(Rl), scale_high=float(Rh),
                                 first_exceed=first or "", checked_to=len(sums),
                                 partial_lower=float(F(sums[k-1], UNIT)),
                                 threshold_upper=float(limit), prefix_gap=float(gap),
                                 end_gap=float(end), end_units=sums[-1],
                                 exact_limit=str(limit)))
        print(tag, [(v["index"], v["comparison"], v["first_exceed"]) for v in rows
                    if v["map"] == tag and v["first_exceed"]], flush=True)
    write(out/"bounds.csv", rows)


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
