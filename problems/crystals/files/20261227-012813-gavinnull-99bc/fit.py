"""Least-squares fit of the relaxed stacking energies (polytypes.tsv, column E_best) to
E = E0 + sum_{k=1..K} J_k c_k, where c_k is the mean of s_i s_(i+k) over the periodic Hagg sequence s (+1/-1).
HCP is s = +-+-... (c1 = -1), FCC is s = ++++ (c1 = +1).  usage: python fit.py polytypes.tsv K"""
import csv, sys
import numpy as np

rows = list(csv.DictReader(open(sys.argv[1], encoding="utf-8"), delimiter="\t"))
K = int(sys.argv[2])
E = np.array([float(r["E_best"]) for r in rows])
s = [np.array([1 if c == "+" else -1 for c in r["hagg"]]) for r in rows]
X = np.array([[1.0] + [float(np.mean(v * np.roll(v, -k))) for k in range(1, K + 1)] for v in s])
coef, *_ = np.linalg.lstsq(X, E, rcond=None)
res = E - X @ coef
print(f"stackings {len(rows)}, K = {K}")
print("E0 = %.10f" % coef[0] + "".join(f"  J{k} = {coef[k]:+.4e}" for k in range(1, K + 1)))
print(f"max |residual| = {np.abs(res).max():.2e}, rms = {np.sqrt(np.mean(res ** 2)):.2e}")
