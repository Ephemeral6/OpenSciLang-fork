"""Independent local optimisation of single-bond deviations, KKT check and an exact
feasible extremal model. GavinNull with Claude Opus 5.5, CC BY 4.0.
Usage: python vopt.py bonds_4x4.csv 20g      (20g in 0, 10, 11)

1. For each D4 class representative i and sign s: sequential LP on the
   linearised ground-state map (float), then Newton on the active set.
2. For the largest class: KKT multipliers with the response at the optimum.
3. High precision (exact integers): Newton to the 41 faces, then a strictly
   feasible model at margin 1e-30 whose feasibility is proved exactly
   (inherits only the second-energy cut c of H(J), used through Weyl's bound).
"""

import sys
from fractions import Fraction as Q
from itertools import product

import numpy as np
import scipy.sparse.linalg as sla
from vcore import BONDS, EPS, NB, Ground, Lattice, cg_perp, need, read_csv, ref_weights, up

CUT = {0: Q("-8.9"), 10: Q("-7.1"), 11: Q("-7.1")}


def site_maps():
    maps = []
    for d, h, v in product((0, 1), repeat=3):
        def f(s, d=d, h=h, v=v):
            x, y = s % 4, s // 4
            if d:
                x, y = y, x
            return (3 - x if h else x) + 4 * (3 - y if v else y)
        maps.append(f)
    return maps


def bond_perm(f):
    return [BONDS.index(tuple(sorted((f(i), f(j))))) for i, j in BONDS]


def classes():
    perms = [bond_perm(f) for f in site_maps()]
    seen, reps = set(), []
    for i in range(NB):
        if i not in seen:
            orb = sorted({p[i] for p in perms})
            seen |= set(orb)
            reps.append((i, orb))
    return reps, perms


class Model:
    def __init__(self, lat, chat):
        self.lat, self.chat = lat, np.array([float(c) for c in chat])
        self.vec = lat.seed.copy()

    def readings(self, a):
        H = self.lat.H(a)
        ev, vec = sla.eigsh(H, k=2, which="SA", v0=self.vec, tol=1e-15)
        o = np.argsort(ev)
        psi = vec[:, o[0]]
        self.vec, self.E, self.gap = psi, ev[o[0]], ev[o[1]] - ev[o[0]]
        C = np.array([psi @ psi[self.lat.perm[r]] / 2 - 0.25 for r in range(NB)])
        return C, H, psi

    def chi(self, a):
        C, H, psi = self.readings(a)
        W = np.array([psi[self.lat.perm[r]] / 2 - psi / 4 - C[r] * psi for r in range(NB)]).T
        X = np.array([cg_perp(H, self.E, psi, W[:, r]) for r in range(NB)]).T
        m = 2 * W.T @ X
        return (m + m.T) / 2  # dC/da = -m


def lp_step(C, chat, Gm, w, i, s):
    """Linearised LP with response chi whose null vector is w (Gm = (chi+11^T)^-1).
    In reading space it is a continuous knapsack: max c.x over the box with w.x
    fixed; x = target readings C'.  Then delta a = -Gm (x - C), sum(delta a) = 0."""
    c = -s * Gm[i]
    lo, hi = chat - 1e-8, chat + 1e-8
    b = w @ C
    x = np.where(c > 0, hi, lo)
    face = np.where(c > 0, 1, -1)
    nz = np.flatnonzero(w != 0)
    for r in nz:
        x[r], face[r] = (hi[r], 1) if w[r] > 0 else (lo[r], -1)
    S = w @ x
    need(S >= b, "knapsack range")
    for r in sorted(nz, key=lambda r: c[r] / w[r]):  # increasing multiplier
        drop = abs(w[r]) * (hi[r] - lo[r])
        if S - drop < b:
            x[r] = hi[r] - (S - b) / w[r] if w[r] > 0 else lo[r] + (S - b) / abs(w[r])
            face[r] = 0
            break
        x[r], face[r] = (lo[r], -1) if w[r] > 0 else (hi[r], 1)
        S -= drop
    else:
        raise ArithmeticError("knapsack")
    return -Gm @ (x - C), face


def optimise(mod, a, chi0, w, i, s, maxit=40):
    Gm = np.linalg.inv(chi0 + 1.0)
    face_prev = None
    for it in range(maxit):
        C, _, _ = mod.readings(a)
        dx, face = lp_step(C, mod.chat, Gm, w, i, s)
        a = a + dx
        if face_prev is not None and (face == face_prev).all() and np.abs(dx).max() < 1e-9:
            break
        face_prev = face
    # Newton (chord) on the fixed active set
    need((face == 0).sum() == 1, "active set size")
    j = int(np.flatnonzero(face == 0)[0])
    act = [r for r in range(NB) if r != j]
    Mat = np.vstack([-(face[act, None] * chi0[act]), np.ones((1, NB))])
    for _ in range(30):
        C, _, _ = mod.readings(a)
        F = face[act] * (C[act] - mod.chat[act]) - 1e-8
        if np.abs(F).max() < 3e-16:
            break
        a = a - np.linalg.solve(Mat, np.concatenate([F, [0]]))
    C, _, _ = mod.readings(a)
    return a, face, j, C


def kkt(mod, a, face, j, i, s):
    chi = mod.chi(a)
    act = [r for r in range(NB) if r != j]
    cols = np.hstack([(-chi[act].T) * face[act][None, :], np.ones((NB, 1))])
    rhs = np.zeros(NB)
    rhs[i] = s
    sol = np.linalg.solve(cols, rhs)
    resid = np.abs(cols @ sol - rhs).max()
    return sol[:-1], sol[-1], resid, np.linalg.cond(cols), chi


def exact_model(lat, k, chat, J, a_float, face, j, chi, margin, bits=110, it=12):
    """Newton in exact arithmetic to p_r (C_r - chat_r) = eps - margin, r != j."""
    D = 20 * 2**bits
    base = [int(D * t) for t in ref_weights(k)]
    off = [int(round((x - y) * 2**bits)) for x, y in zip(a_float, J)]
    off[j] -= sum(off)
    act = [r for r in range(NB) if r != j]
    Mat = np.vstack([-(face[act, None] * chi[act]), np.ones((1, NB))])
    vf = None
    for n in range(it):
        aint = [b + 20 * o for b, o in zip(base, off)]
        af = np.array(aint, float) / D
        Hm = lat.H(af)
        if vf is None:
            _, vec = sla.eigsh(Hm, k=1, which="SA", v0=lat.seed, tol=1e-15)
            vf = vec[:, 0]
        tau = Q(sum(abs(o) for o in off), 2**bits)
        gs = Ground(lat, aint, D, vf, CUT[k] - tau / 2, bits=150, refine=3, Hm=Hm)
        vf = gs.vf
        F = [face[r] * (gs.C0[r] - chat[r]) - (EPS - margin) for r in act]
        Fmax = max(abs(x) for x in F)
        if Fmax < Q(1, 10**38) or n == it - 1:  # no update after the last certificate
            break
        d = np.linalg.solve(Mat, np.array([float(x) for x in F] + [0.0]))
        step = [int(round(-t * 2**bits)) for t in d]
        step[j] -= sum(step)
        off = [o + t for o, t in zip(off, step)]
    a = [Q(b, D) + Q(20 * o, D) for b, o in zip(base, off)]
    need(all(Q(x, D) == y for x, y in zip(gs.aint, a)), "certificate refers to returned weights")
    return a, gs, Fmax, tau


def main():
    chat_all = read_csv(sys.argv[1])
    k = int(sys.argv[2])
    chat = chat_all[k]
    lat = Lattice()
    reps, perms = classes()
    for p in perms:  # data symmetry: the input table is exactly D4 invariant
        need(all(chat[p[r]] == chat[r] for r in range(NB)), "table symmetry")
    Jq = ref_weights(k)
    J = np.array([float(t) for t in Jq])
    mod = Model(lat, chat_all[k])
    chi0 = mod.chi(J)
    print(f"20g={k}: reference gap in M=0 = {mod.gap:.6f}")
    best = {}
    for i, orb in reps:
        for s in (1, -1):
            a, face, j, C = optimise(mod, J.copy(), chi0, J, i, s)
            val = s * (a[i] - J[i])
            viol = np.abs(C - mod.chat).max() - 1e-8
            others = max(abs(a[r] - J[r]) for r in range(NB) if r != i)
            best[i, s] = (val, a, face, j)
            print(f"  class {BONDS[i]} (size {len(orb)}) s={s:+d}: chord vertex {val:.13e}  "
                  f"interior {BONDS[j]}  max(|C-chat|)-eps={viol:.1e}  max other |dev|={others:.3e}",
                  flush=True)
    top = max(best, key=lambda t: best[t][0])
    i = top[0]
    print("  largest:", BONDS[i], "sign", top[1], flush=True)
    for s in (1, -1):
        val, a, face, j = best[i, s]
        for rnd in range(6):  # active-set correction with the true response at a
            lam, mu, resid, cond, chi = kkt(mod, a, face, j, i, s)
            print(f"    round {rnd}: value {s * (a[i] - J[i]):.15e} interior {BONDS[j]}"
                  f" min lambda {lam.min():.3e} at"
                  f" {BONDS[[r for r in range(NB) if r != j][int(np.argmin(lam))]]}",
                  flush=True)
            if lam.min() > -1e-9 * lam.max():
                break
            a, face, j, C = optimise(mod, a, chi, a.copy(), i, s)
        else:
            raise ArithmeticError("active set")
        print(f"  KKT {BONDS[i]} s={s:+d}: min lambda={lam.min():.4e} max lambda={lam.max():.4e} "
              f"mu={mu:.3e} resid={resid:.1e} cond={cond:.1e}")
        faces = "".join({1: "+", -1: "-", 0: "0"}[int(t)] for t in face)
        print(f"    faces (bond order) {faces}  interior {BONDS[j]}")
        for margin in (Q(0), Q(1, 10**30)):
            aq, gs, Fmax, tau = exact_model(lat, k, chat, J, a, face, j, chi, margin)
            dev = s * (aq[i] - Jq[i])
            need(sum(aq) == sum(Jq), "normalisation")
            worst = max(abs(c - t) for c, t in zip(gs.C0, chat)) + gs.eta
            print(f"    margin={float(margin):.0e}: value={dev.numerator * 10**36 // dev.denominator}e-36"
                  f"  max|F|={float(Fmax):.1e}  eta<={float(gs.eta):.1e}  gap>={float(gs.gap_raw):.4f}"
                  f"  ||a-J||_1={float(tau):.6f}")
            if margin > 0:
                ok = worst <= EPS
                slack_j = EPS - abs(gs.C0[j] - chat[j]) - gs.eta
                print(f"    exact feasibility (all 42 within eps incl. eta): {ok};"
                      f" eps - max(|C-chat|+eta) = {float(EPS - worst):.4e};"
                      f" interior slack at {BONDS[j]} = {float(slack_j):.4e};"
                      f" rigorous lower bound {dev.numerator * 10**32 // dev.denominator}e-32")
                if s == 1:
                    lead = dev - max(abs(aq[r] - Jq[r]) for r in range(NB) if r != i)
                    print(f"    lead of target over every other bond: {float(lead):.4e}")
                    # negative control: push target weight up by 1e-20 (keep sum) -> must fail
                    bad = list(aq)
                    bad[i] += Q(1, 10**20)
                    bad[j] -= Q(1, 10**20)
                    D = 20 * 2**110 * 10**20
                    bint = [int(t * D) for t in bad]
                    need(all(Q(b, D) == t for b, t in zip(bint, bad)), "scale")
                    gb = Ground(lat, bint, D, gs.vf, CUT[k] - tau / 2 - Q(1, 10**20), bits=150,
                                refine=3, Hm=lat.H(np.array(bint, float) / D))
                    worst_b = max(abs(c - t) for c, t in zip(gb.C0, chat)) - gb.eta
                    print(f"    negative control (+1e-20 on target, -1e-20 on interior bond):"
                          f" max|C-chat| - eps >= {float(worst_b - EPS):.4e} (exact)"
                          f" -> infeasible {worst_b > EPS}")
                    if k == 0:
                        lr = bond_perm(site_maps()[2])  # x -> 3-x
                        mir = [None] * NB
                        for r in range(NB):
                            mir[lr[r]] = aq[r]
                        print(f"    mirror image is a different model: {mir != aq};"
                              f" its target deviation equal: {mir[lr[i]] - Jq[lr[i]] == dev}")


if __name__ == "__main__":
    main()
