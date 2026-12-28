"""Observed n, k, median per bin from wide-high-acc pairs.csv; projection-only
prediction bands, verdicts and the mixture lower bound eta (linear program).

usage: python -I bands.py pairs.csv P12
  P12 = high-precision P(u>1.2) from proj.py (used for the k bands and the LP).
Model CDF: proj.tail_one on a grid 0.48..0.62 (step 0.005; 2^18 points x 16
scrambles) plus a cubic spline; directly evaluated at the three observed medians.
"""
import csv
import os
import sys
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq, linprog
from scipy.stats import beta, binom

import proj

BINS = ["250-500", "500-1000", "1000-1500"]


def observed(path):
    us = {b: [] for b in BINS}
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            us[row["bin_au"]].append(float(row["u"]))
    out = []
    for b in BINS:
        u = np.sort(np.array(us[b]))
        n = len(u)
        med = u[n // 2] if n % 2 else 0.5 * (u[n // 2 - 1] + u[n // 2])
        out.append((b, n, int(np.sum(u > 1.2)), med))
    return out


def median_qband(n, a):
    """Band for F(sample median) in CDF space."""
    if n % 2:
        r = (n + 1) // 2
        return beta.ppf(a, r, n - r + 1), beta.ppf(1 - a, r, n - r + 1)
    h = n // 2
    return beta.ppf(a, h, h + 1), beta.ppf(1 - a, h + 1, h)


def p_window(n, k, a):
    """p range in which lo(n,p) <= k <= hi(n,p), lo/hi = binom.ppf(a), binom.ppf(1-a).
    k <= hi  <=>  P(K >= k) > a ;  lo <= k  <=>  P(K <= k) >= a."""
    plow = brentq(lambda p: binom.sf(k - 1, n, p) - a, 1e-12, 1 - 1e-12, xtol=1e-15)
    pup = brentq(lambda p: binom.cdf(k, n, p) - a, 1e-12, 1 - 1e-12, xtol=1e-15)
    return plow, pup


def main():
    path, P12 = sys.argv[1], float(sys.argv[2])
    obs = observed(path)
    pool = Pool(16)
    M, NS = 18, 16
    grid = np.round(np.arange(0.48, 0.6201, 0.005), 6)
    xs = list(grid) + [m for _, _, _, m in obs] + [1.0, 2 ** 0.5]
    tasks = [(x, 0.999, M, 1000 + i) for x in xs for i in range(NS)]
    vals = np.array(pool.starmap(proj.tail_one, tasks)).reshape(len(xs), NS)
    Tm, Tse = vals.mean(1), vals.std(1, ddof=1) / np.sqrt(NS)
    ng = len(grid)
    spl = CubicSpline(grid, 1.0 - Tm[:ng])
    F = lambda x: float(spl(x))
    Finv = lambda q: brentq(lambda x: F(x) - q, grid[0], grid[-1], xtol=1e-12)
    print(f"grid {grid[0]}..{grid[-1]} step 0.005, m={M}, {NS} scrambles;"
          f" max scramble se on grid = {Tse[:ng].max():.1e}")

    med_model = Finv(0.5)
    print(f"model median = {med_model:.6f}")
    print(f"P(u>1.2) used = {P12:.9e}")
    for x, t, se in zip(xs[-2:], Tm[-2:], Tse[-2:]):
        print(f"T({x:.10f}) = {t:.6e} +- {se:.1e}")
    Fm = []
    for j, (b, n, k, m) in enumerate(obs):
        Fd = 1.0 - Tm[ng + j]
        Fm.append(Fd)
        print(f"{b}: n={n} k={k} median={m:.12f} F(median)={Fd:.6f}"
              f" +- {Tse[ng + j]:.1e} (spline {F(m):.6f})")

    for label, a in (("individual a=1/40", 1 / 40), ("Bonferroni a=1/240", 1 / 240)):
        print(f"--- {label}")
        for (b, n, k, m), fm in zip(obs, Fm):
            qlo, qhi = median_qband(n, a)
            mlo, mhi = Finv(qlo), Finv(qhi)
            mv = "low" if fm < qlo else ("high" if fm > qhi else "in")
            klo, khi = int(binom.ppf(a, n, P12)), int(binom.ppf(1 - a, n, P12))
            kv = "low" if k < klo else ("high" if k > khi else "in")
            ptail = binom.sf(k - 1, n, P12)
            print(f"{b}: median band {mlo:.4f}-{mhi:.4f} -> {mv};"
                  f" k band {klo}-{khi} -> {kv}; P(K>={k})={ptail:.3e}")

    # mixture: H = (1-eta) F + eta G, same continuous G for all bins (Bonferroni)
    a = 1 / 240
    order = np.argsort([m for _, _, _, m in obs])        # increasing medians
    # variables: eta, x_0, x_1, x_2 (= eta*G(m_i)), y (= eta*G(1.2))
    A, ub = [], []
    def row(**kw):
        r = np.zeros(5)
        for key, v in kw.items():
            r[int(key[1:])] = v
        return r
    # ordering 0 <= x_o0 <= x_o1 <= x_o2 <= y <= eta
    idx = [1 + i for i in order]
    A.append(row(**{f"v{idx[0]}": -1})); ub.append(0)
    A.append(row(**{f"v{idx[0]}": 1, f"v{idx[1]}": -1})); ub.append(0)
    A.append(row(**{f"v{idx[1]}": 1, f"v{idx[2]}": -1})); ub.append(0)
    A.append(row(**{f"v{idx[2]}": 1, "v4": -1})); ub.append(0)
    A.append(row(v4=1, v0=-1)); ub.append(0)
    for i, ((b, n, k, m), fm) in enumerate(zip(obs, Fm)):
        qlo, qhi = median_qband(n, a)
        # (1-eta) fm + x_i in [qlo, qhi]
        A.append(row(**{"v0": -fm, f"v{1+i}": 1})); ub.append(qhi - fm)
        A.append(row(**{"v0": fm, f"v{1+i}": -1})); ub.append(fm - qlo)
        plow, pup = p_window(n, k, a)
        # p = (1-eta) P12 + eta - y  in [plow, pup]
        A.append(row(v0=1 - P12, v4=-1)); ub.append(pup - P12)
        A.append(row(v0=-(1 - P12), v4=1)); ub.append(P12 - plow)
        print(f"{b}: Bonferroni p window ({plow:.6e}, {pup:.6e}]")
    res = linprog(c=row(v0=1), A_ub=np.array(A), b_ub=np.array(ub),
                  bounds=[(0, 1)] * 5, method="highs")
    eta = res.x[0]
    print(f"LP status={res.status} inf eta = {eta*100:.4f}%")
    slack = np.array(ub) - np.array(A) @ res.x
    print("tight constraint rows (slack<1e-9):", np.where(slack < 1e-9)[0].tolist())
    for e_try in (0.030, 0.031):
        r2 = linprog(c=np.zeros(5), A_ub=np.array(A), b_ub=np.array(ub),
                     bounds=[(e_try, e_try)] + [(0, 1)] * 4, method="highs")
        print(f"eta={e_try}: feasible={r2.status == 0}")
    pool.close()


if __name__ == "__main__":
    main()
