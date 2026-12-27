"""Part 3: does the 150-molecule O skeleton sit inside a public 175-molecule parent?
For each candidate parent, find the rigid motion that best maps the 150 O atoms of the representative onto
150 of the parent's O atoms (ICP with trimmed nearest-neighbour matching, many random starts), then report
how many representative O atoms lie within 0.3 / 0.6 A of a distinct parent O atom.
usage: python lineage.py REP.xyz PARENT1.xyz [PARENT2.xyz ...]"""
import sys
import numpy as np
from scipy.spatial import cKDTree
from scipy.optimize import linear_sum_assignment
from scipy.spatial.transform import Rotation
import w4p


def kabsch(P, Q):
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1, 1, d])
    Rm = Vt.T @ D @ U.T
    return Rm, qc - pc @ Rm.T


def icp(P, Q, Rm, t, iters=60, trim=0.8):
    tree = cKDTree(Q)
    for _ in range(iters):
        X = P @ Rm.T + t
        d, j = tree.query(X)
        keep = d <= np.quantile(d, trim)
        Rm, t = kabsch(P[keep], Q[j[keep]])
    X = P @ Rm.T + t
    C = np.linalg.norm(X[:, None] - Q[None], axis=2)
    r, c = linear_sum_assignment(C)
    return C[r, c], Rm, t


def main():
    rng = np.random.default_rng(7)
    P = w4p.read_xyz(sys.argv[1])[0][1][:, 0]
    for path in sys.argv[2:]:
        for k, (c, x) in enumerate(w4p.read_xyz(path)):
            Q = x[:, 0]
            best = None
            # start 0: identity (coordinates may be inherited); then random rotations about centroids
            starts = [np.eye(3)] + list(Rotation.random(300, random_state=rng).as_matrix())
            for s, Rm in enumerate(starts):
                t = np.zeros(3) if s == 0 else Q.mean(0) - P.mean(0) @ Rm.T
                d, Rm2, t2 = icp(P, Q, Rm, t)
                score = (d < 0.6).sum() - 1e-3 * d.mean()
                if best is None or score > best[0]:
                    best = (score, d, Rm2, t2)
            d = best[1]
            rot_angle = np.degrees(Rotation.from_matrix(best[2]).magnitude())
            print(f'{path}#{k} n={len(Q)}: matched within 0.3 A {(d < 0.3).sum()}, within 0.6 A {(d < 0.6).sum()}, '
                  f'median {np.median(d):.3f} A, best rotation {rot_angle:.2f} deg, shift {np.linalg.norm(best[3]):.3f} A')
            sys.stdout.flush()


if __name__ == '__main__':
    main()
