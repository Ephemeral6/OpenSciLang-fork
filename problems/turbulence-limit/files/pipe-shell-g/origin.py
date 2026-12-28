"""Extrapolation diagnostic and alternative real-inner-product scoring."""
from pathlib import Path
import sys
import numpy as np
from compare import read
from fetch import ORDER
from shell import save


def main(out):
    ref = {r["case"]: r for r in read(out/"reference.csv")}
    tests = read(out/"comparisons.csv")
    modes = read(out/"modes.csv")
    rows, checks = [], []
    for case in ORDER:
        subset = [r for r in modes if r["case"] == case]
        beta = next(float(r["beta"]) for r in tests if r["case"] == case and r["fit"] == "other5")
        d, h = [float(ref[case][k]) for k in ("d","dU")]
        rows.append(dict(case=case, delta_mean=h, difference=d, beta=beta, proxy=beta*h,
                         residual=d-beta*h, same_sign=int(h*d > 0)))
        for name, a, b in (("theta4", "m_z","n_theta"), ("z4","n_theta","m_z")):
            select = [r for r in subset if int(r[a]) == 0 and 1 <= int(r[b]) <= 4]
            assert len(select) == 4
            X = np.array([[float(r["u_"+part]), float(r["q_"+part])]
                          for r in select for part in ("real","imag")])
            U, M = np.sum(X**2, axis=0)
            C = np.dot(X[:,0], X[:,1])
            assert C**2 <= U*M
            gain = (2*beta*C-beta**2*U)/M
            prior = next(float(r["reduction"]) for r in tests
                         if r["case"] == case and r["fit"] == "other5" and r["test"] == name)
            assert abs(gain-prior) < 2e-13
            checks.append(dict(case=case, test=name, beta=beta, U=U, M=M, C=C, gain=gain,
                               best_slope=C/U, best_gain=C**2/(U*M), diff=gain-prior))
    save(out/"origin.csv", rows)
    save(out/"inner.csv", checks)
    for tag in ("difference", "residual"):
        print(tag, np.sqrt(np.mean([t[tag]**2 for t in rows])))
    print("signs", sum(t["same_sign"] for t in rows), "G", rows[-1])
    print(*checks[-2:], sep="\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
