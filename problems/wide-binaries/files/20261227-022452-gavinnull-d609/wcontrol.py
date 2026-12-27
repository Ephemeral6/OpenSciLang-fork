"""Negative controls on stored witnesses.
For each witness in out.json: (0) must verify at the run's lambda; (1) lambda = L*(1-1e-6) must fail;
(2) all deviations from the catalogue scaled so that the exact cost is 1.0001 R^2 must fail.
usage: python -I wcontrol.py sample.csv out.json
"""
import csv
import json
import math
import sys
from collections import Counter
import os
from fractions import Fraction as Fr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import feas

sample, outj = sys.argv[1:3]
rows = {int(r["row1"]): r for r in csv.DictReader(open(sample, newline=""))}
o = json.load(open(outj))
R = Fr(o["R"]); lam = Fr(o["lam"]); V = None if o["V"] == "None" else Fr(o["V"])
c = Counter()
for r in o["results"]:
    if r["status"] != "W":
        continue
    P = feas.Pair(rows[r["row"]])
    h = [float.fromhex(x) for x in r["pt"]]
    pt = (h[0], h[1], (h[2], h[3]), (h[4], h[5]), h[6], h[7])
    ok0, info = feas.verify_witness(P, pt, R, lam, V)
    c["base_ok"] += ok0
    if info == "cost" or not ok0:
        continue
    L = Fr(info["L"])
    ok1, _ = feas.verify_witness(P, pt, R, L * (1 - Fr(1, 10**6)), V)
    c["lam_below_L_fails"] += (not ok1)
    cost = Fr(info["cost"])
    s1, s2 = P.s
    if cost > 0:
        k = math.sqrt(float(R * R * Fr(10001, 10000) / feas.exact_cost(P, pt)))
        k = k * (1 + 1e-12)
        def sc(x, x0):
            return float(Fr(x0) + (Fr(x) - Fr(x0)) * Fr(k))
        q = (sc(pt[0], s1.p), sc(pt[1], s2.p),
             (sc(pt[2][0], s1.mu[0]), sc(pt[2][1], s1.mu[1])),
             (sc(pt[3][0], s2.mu[0]), sc(pt[3][1], s2.mu[1])),
             float(Fr(pt[4]) * Fr(k)), float(Fr(pt[5]) * Fr(k)))
        try:
            ok2, why = feas.verify_witness(P, q, R, Fr(10**9), V)
        except Exception:
            ok2, why = False, "exc"
        c["pushed_out_fails"] += (not ok2)
        c["pushed_out_reason_cost"] += (why == "cost")
    c["n"] += 1
print(dict(c))
