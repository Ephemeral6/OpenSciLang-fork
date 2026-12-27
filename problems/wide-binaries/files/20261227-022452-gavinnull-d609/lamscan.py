"""For each excluded row: increase lambda geometrically (x1.05) from 1.1 until a verified witness
appears; report the witness L (an upper bound on the critical lambda) and the last lambda that was
rigorously excluded. usage: python -I lamscan.py sample.csv out.json R V rows_csv"""
import csv
import json
import os
import sys
from fractions import Fraction as Fr
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import feas

sample, outj, R, V, rows = sys.argv[1:6]
R = int(R); V = Fr(V)
keep = [int(x) for x in rows.split(",")]
data = {int(r["row1"]): r for r in csv.DictReader(open(sample, newline=""))}

def one(row):
    P = feas.Pair(data[row])
    lam = Fr(11, 10)
    last_N = None
    for k in range(80):
        lam = lam * Fr(21, 20)
        st, w, nodes = feas.solve(P, R, lam, V, 4000, True)
        if st == "N":
            last_N = lam
        if st == "W":
            return dict(row=row, lam_tried=float(lam), last_excluded=float(last_N) if last_N else 1.1,
                        witness_L=w[1]["L"], witness_r=w[1]["r"])
    return dict(row=row, fail=True)

with Pool(16) as p:
    res = p.map(one, keep, chunksize=1)
json.dump(res, open(outj, "w"))
for r in res:
    print(r)
