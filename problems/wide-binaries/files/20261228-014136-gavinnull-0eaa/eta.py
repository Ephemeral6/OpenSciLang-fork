"""Mixture lower bound eta from fixed model inputs (same LP as bands.py).
usage: python -I eta.py P12 F1 F2 F3   (F_i = model CDF at the observed medians
of 250-500, 500-1000, 1000-1500 au; P12 = model P(u>1.2))."""
import os
import sys

import numpy as np
from scipy.optimize import linprog

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bands import median_qband, p_window

OBS = [(1297, 27, 0.523392876621), (2308, 84, 0.557634217793), (1157, 36, 0.541540960188)]


def inf_eta(P12, Fm, a, drop=None):
    # variables: eta, x1, x2, x3 (= eta*G(m_i)), y (= eta*G(1.2))
    order = np.argsort([m for _, _, m in OBS])
    A, ub = [], []
    def row(d):
        r = np.zeros(5)
        for j, v in d.items():
            r[j] = v
        return r
    idx = [1 + i for i in order]
    A.append(row({idx[0]: -1})); ub.append(0)
    for p, q in ((idx[0], idx[1]), (idx[1], idx[2]), (idx[2], 4), (4, 0)):
        A.append(row({p: 1, q: -1})); ub.append(0)
    for i, ((n, k, m), fm) in enumerate(zip(OBS, Fm)):
        if drop != ("median", i):
            qlo, qhi = median_qband(n, a)
            A.append(row({0: -fm, 1 + i: 1})); ub.append(qhi - fm)
            A.append(row({0: fm, 1 + i: -1})); ub.append(fm - qlo)
        plow, pup = p_window(n, k, a)
        A.append(row({0: 1 - P12, 4: -1})); ub.append(pup - P12)
        A.append(row({0: -(1 - P12), 4: 1})); ub.append(P12 - plow)
    res = linprog(c=row({0: 1}), A_ub=np.array(A), b_ub=np.array(ub),
                  bounds=[(0, 1)] * 5, method="highs")
    return res.x


if __name__ == "__main__":
    P12 = float(sys.argv[1])
    Fm = [float(v) for v in sys.argv[2:5]]
    for label, a in (("individual a=1/40", 1 / 40), ("Bonferroni a=1/240", 1 / 240)):
        x = inf_eta(P12, Fm, a)
        eta, y = x[0], x[4]
        # two-constraint closed form: inner-bin median lower end + middle-bin k
        qlo1 = median_qband(OBS[0][0], a)[0]
        plow2 = p_window(OBS[1][0], OBS[1][1], a)[0]
        cf = (plow2 + qlo1 - P12 - Fm[0]) / (1 - P12 - Fm[0])
        print(f"{label}: LP inf eta = {eta*100:.5f}%  closed form {cf*100:.5f}%"
              f"  mass of G above 1.2 = {(eta - y) / eta:.4f}")
        xd = inf_eta(P12, Fm, a, drop=("median", 0))
        print(f"   control: drop 250-500 median constraint -> {xd[0]*100:.5f}%")
