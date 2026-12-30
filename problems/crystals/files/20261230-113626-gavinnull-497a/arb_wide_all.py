#!/usr/bin/env python3
"""Arb recheck of every a-box of the wide case (same boxes as compact3.py).
Usage: python3 arb_wide_all.py B0 procs"""
import sys
from fractions import Fraction as F
from multiprocessing import Pool
import recheck_arb as R


def boxes():
    out, a = [], F(47, 64)                  # 0.734375
    while a < 2:
        out.append((a, a + F(1, 128))); a += F(1, 128)
    while a < 6:
        out.append((a, a + F(1, 32))); a += F(1, 32)
    out.append((F(6), None))
    return out


def one(args):
    B0, alo, ahi = args
    W, own, cos = R.wide(R.AF(B0), R.AF(alo), None if ahi is None else R.AF(ahi))
    return float(R.up(W)), str(alo), str(ahi), bool(R.up(W) < 17.22)


if __name__ == '__main__':
    B0 = F(sys.argv[1])
    with Pool(int(sys.argv[2])) as p:
        res = p.map(one, [(B0, lo, hi) for lo, hi in boxes()])
    bad = [r for r in res if not r[3]]
    w = max(res)
    print(f"Arb wide b >= {sys.argv[1]}: {len(res)} boxes, max bound {w[0]:.10f} "
          f"(rounded) at a in [{w[1]}, {w[2]}], boxes not below 17.22: {len(bad)}")
    print("RESULT:", "ALL BOXES BELOW 17.22" if not bad else "FAILED")
