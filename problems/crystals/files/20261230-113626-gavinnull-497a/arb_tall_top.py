#!/usr/bin/env python3
"""Arb recheck of the worst tall boxes listed ("top box:" lines) in the output
of compact3.py tall.  Box endpoints are recovered as exact dyadic rationals
(a on a 1/64 grid, b on a 1/32 grid, m = q*ahi/8).
Usage: python3 arb_tall_top.py tall_1.3.txt H1 procs"""
import re, sys
from fractions import Fraction as F
from multiprocessing import Pool
import recheck_arb as R


def snap(x, den):
    return F(round(x * den), den)


def parse(path):
    boxes = []
    for line in open(path):
        if 'top box:' not in line:
            continue
        v = [float(t) for t in re.findall(r'[-0-9.]+', line.split('bound')[1])]
        alo, ahi = snap(v[1], 64), snap(v[2], 64)
        blo, bhi = snap(v[3], 64), snap(v[4], 64)       # b endpoints: 1/32 grid or a-endpoints
        q = round(v[5] / float(ahi / 8))
        boxes.append((v[0], alo, ahi, blo, bhi, q * ahi / 8, (q + 1) * ahi / 8))
    return boxes


def one(args):
    H1, (flt, alo, ahi, blo, bhi, mlo, mhi) = args
    W, own, lay = R.tall(R.AF(H1), *[R.AF(x) for x in (alo, ahi, blo, bhi, mlo, mhi)])
    return float(R.up(W)), flt, bool(R.up(W) < 17.22), [str(x) for x in (alo, ahi, blo, bhi, mlo, mhi)]


if __name__ == '__main__':
    H1 = F(sys.argv[2])
    boxes = parse(sys.argv[1])
    with Pool(int(sys.argv[3])) as p:
        res = p.map(one, [(H1, b) for b in boxes])
    for arbW, flt, ok, box in res:
        print(f"box a [{box[0]}, {box[1]}] b [{box[2]}, {box[3]}] m [{box[4]}, {box[5]}]: "
              f"float {flt:.8f}  Arb {arbW:.10f} (rounded)  below 17.22: {ok}")
    print("RESULT:", "ALL BELOW 17.22" if all(r[2] for r in res) else "FAILED")
