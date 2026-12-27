"""Independent rigorous per-bond bound at the reference couplings (center J).
GavinNull with Claude Opus 5.5, CC BY 4.0.  Usage: python vbound.py bonds_4x4.csv [--tamper]

Inherited (stated, not re-proved here): for a feasible normalized model,
||a'-J||_1 <= T0, and the second full-space energy of H(J) is > c.
Everything else (ground-state enclosure, response rows, residuals, iteration)
is computed here with exact integers / Fractions; floats only propose vectors.
"""

import sys
from fractions import Fraction as Q

import numpy as np
import scipy.sparse.linalg as sla

from vcore import BONDS, EPS, NB, G, Ground, Lattice, cg_perp, down, need, read_csv, ref_weights, sqrtup, up

T0 = {0: Q("0.006025"), 10: Q("0.001999"), 11: Q("0.001540")}
CUT = {0: Q("-8.9"), 10: Q("-7.1"), 11: Q("-7.1")}


def rows_at(lat, gs, a, chat, tamper=False):
    """Response rows y_i, z_i with exact residual bounds (m, n, r, d, price)."""
    n, v, D = gs.n, gs.v, gs.D
    psi = gs.vf
    Hm = lat.H([float(t) for t in a])
    C = np.array([float(t) for t in gs.C0])
    Wf = np.array([psi[lat.perm[r]] / 2 - psi / 4 - C[r] * psi for r in range(NB)]).T
    X = np.array([cg_perp(Hm, float(gs.rho), psi, Wf[:, r]) for r in range(NB)]).T
    chi = 2 * Wf.T @ X
    chi = (chi + chi.T) / 2
    af = np.array([float(t) for t in a])
    w = af.sum()
    Gm = np.linalg.inv(chi + 1.0)
    out = []
    K = 50
    for i in range(NB):
        y = Gm[:, i].copy()
        nz = af != 0
        # l1-optimal gauge y + t a (weighted median of -y/a)
        ratios = -y[nz] / af[nz]
        wts = np.abs(af[nz])
        o = np.argsort(ratios)
        cum = np.cumsum(wts[o])
        t = ratios[o][np.searchsorted(cum, cum[-1] / 2)]
        y = y + t * af
        Y = [int(round(x * 2**40)) for x in y]
        if tamper and i == 0:
            Y[5] += 100 * 2**40  # negative control: wrong response row y_0 (z stays consistent)
        z = X @ (np.array(Y, float) / 2**40)
        Z = np.array([int(round(x * 2**K * np.sqrt(float(n)))) for x in z], dtype=object)
        # exact residual of (H - rho) z0 - W0 y
        KZ = lat.Kop(gs.aint, Z)
        x = int(np.dot(v, lat.Kop(gs.aint, v)))
        E1 = KZ * n - x * Z
        S = np.zeros(lat.n, dtype=object)
        for r in range(NB):
            if Y[r]:
                S += Y[r] * (n * v[lat.perm[r]] - gs.p[r] * v)
        R = E1 * 2**40 - S * (2 * D * 2**K)
        r0 = sqrtup(Q(int(np.dot(R, R)), n * (4 * D * n * 2 ** (K + 40)) ** 2))
        vz = int(np.dot(v, Z))
        dd = []
        for r in range(NB):
            val = Q(n * int(np.dot(v[lat.perm[r]], Z)) - gs.p[r] * vz, n * n * 2**K)
            dd.append(val - (1 if r == i else 0) + a[i] / sum(a))
        d0 = max(abs(t) for t in dd)
        m = Q(sum(abs(t) for t in Y), 2**40)
        nn = sqrtup(Q(int(np.dot(Z, Z)), 2 ** (2 * K) * n))
        eta = gs.eta
        rr = up(r0 + gs.dE * nn + 3 * eta * m)
        dE = up(d0 + 6 * eta * nn)
        yq = sum(Q(Y[s], 2**40) * (gs.C0[s] - chat[s]) for s in range(NB))
        price = up(m * EPS + abs(yq) + eta * m)
        out.append((m, nn, rr, dE, price))
    return out


def iterate(rows, T, h, gam):
    msum = sum(r[0] for r in rows)
    nsum = sum(r[1] for r in rows)
    rsum = sum(r[2] for r in rows)
    dsum = sum(r[3] for r in rows)
    L = None
    for _ in range(40):
        need(T < gam and T * h < 2 * gam - T, "gap condition")
        L1 = sqrtup(T * h / (2 * gam - T - T * h))
        L = L1 if L is None else min(L, L1)
        h = min(h, L)
        U = up(h + (1 + h) * L * L)
        b = up(T * L + U * rsum)
        c = up((T + U * msum) * U * dsum / 2)
        Zb = up((b + sqrtup(b * b + 4 * gam * c)) / (2 * gam))
        L = min(L, up(Zb + U * nsum))
        B = [up(p + (1 + h) * m * L * L + 2 * (n * T + r) * L + d * T) for m, n, r, d, p in rows]
        T = min(T, up(sum(B)))
    return B, T, L


def main():
    chat_all = read_csv(sys.argv[1])
    tamper = "--tamper" in sys.argv
    lat = Lattice()
    for k in (0, 10, 11):
        a = ref_weights(k)
        aint = [int(20 * t) for t in a]
        Hm = lat.H([float(t) for t in a])
        ev, vec = sla.eigsh(Hm, k=4, which="SA", v0=lat.seed, tol=1e-14)
        o = np.argsort(ev)
        ev, vec = ev[o], vec[:, o]
        print(f"20g={k}  float M=0 lowest: " + " ".join(f"{e:.10f}" for e in ev))
        need(ev[1] > float(CUT[k]), "second energy above cut (float)")
        gs = Ground(lat, aint, 20, vec[:, 0], CUT[k], bits=60, refine=1, Hm=Hm)
        chat = chat_all[k]
        dist = max(abs(c - t) for c, t in zip(gs.C0, chat))
        print(f"  rho={float(gs.rho):.13f}  eta<={float(gs.eta):.2e}  max|C0-Chat|={float(dist):.2e}")
        h = up(EPS + dist + gs.eta)
        gam = down(gs.gap_raw)
        rows = rows_at(lat, gs, a, chat, tamper)
        print("  max r_i = %.2e  max d_i = %.2e  max m_i = %.1f  max n_i = %.1f" % (
            float(max(r[2] for r in rows)), float(max(r[3] for r in rows)),
            float(max(r[0] for r in rows)), float(max(r[1] for r in rows))))
        B, T, L = iterate(rows, T0[k], h, gam)
        print(f"  final T <= {float(T):.9f}  tan <= {float(L):.6e}")
        for i in range(NB):
            print(f"  {BONDS[i]} |a'_i-J_i| <= {float(B[i]):.13f}  exact<= {B[i].numerator * 10**16 // B[i].denominator + 1}e-16")


if __name__ == "__main__":
    main()
