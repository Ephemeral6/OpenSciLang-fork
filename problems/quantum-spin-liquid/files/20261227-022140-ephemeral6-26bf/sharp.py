"""Independent numerical check of qsl-sharp (inverse problem on the open 4x4 lattice).

(a) feasibility of the six explicit models of the original record (data file models.csv only;
    none of the original programs is imported or run);
(b) independent sequential-linear-programming (SLP) local maximisation of |J'_r - J_r| for each of
    the eight symmetry classes and both signs, with exact ED re-evaluation at every step.
Double precision only: this cannot reach the 1e-30 brackets of the original record.
"""
import csv, sys, json, time
from fractions import Fraction
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
from scipy.optimize import linprog
from ed import *

EPS = 1e-8
b0 = basis(8)
fl = flip_image(b0)
idx = np.arange(len(b0)); r = np.unique(np.minimum(idx, fl))
Vev = sp.csr_matrix((np.concatenate([np.full(len(r), 2 ** -0.5)] * 2),
                     (np.concatenate([r, fl[r]]), np.concatenate([np.arange(len(r))] * 2))), shape=(len(b0), len(r)))
nn, nnn = bonds(False)
blist = sorted(set(nn) | set(nnn))  # unordered pairs, lexicographic
assert len(blist) == 42
Bfull = [bond_op([p], b0) for p in blist]
Bev = [(Vev.T @ M @ Vev).tocsr() for M in Bfull]          # spin-flip-even sector (contains all S even)
Vodd = sp.csr_matrix((np.concatenate([np.full(len(r), 2 ** -0.5), np.full(len(r), -2 ** -0.5)]),
                      (np.concatenate([r, fl[r]]), np.concatenate([np.arange(len(r))] * 2))), shape=(len(b0), len(r)))
Bodd = [(Vodd.T @ M @ Vodd).tocsr() for M in Bfull]
S2ev = (Vev.T @ S2_op(b0) @ Vev).tocsr()

here = sys.argv[1] if len(sys.argv) > 1 else "."
Chat = {}
with open(here + "/bonds_4x4.csv") as f:
    for row in csv.DictReader(f):
        Chat.setdefault(row["g"], {})[tuple(sorted((int(row["i"]), int(row["j"]))))] = float(row["SiSj"])


def Jref(g):
    return np.array([1.0 if p in set(nn) else g for p in blist])


def solve(J, need_odd=True):
    H = sum(j * M for j, M in zip(J, Bev))
    E, U = sla.eigsh(H, k=2, which="SA", tol=0)
    o = np.argsort(E); E, U = E[o], U[:, o]
    v = U[:, 0]
    C = np.array([v @ (M @ v) for M in Bev])
    Eo = None
    if need_odd:
        Ho = sum(j * M for j, M in zip(J, Bodd))
        Eo = sla.eigsh(Ho, k=1, which="SA", tol=0)[0][0]
    s2 = v @ (S2ev @ v)
    return dict(E0=E[0], gap_even=E[1] - E[0], gap_odd=(Eo - E[0]) if Eo is not None else None, v=v, C=C, H=H, s2=s2)


def response(st):
    """chi[r,s] = dC_r/dJ_s = -2 <v|B_r R B_s|v>, R = Q (H-E0)^-1 Q (even sector suffices: B_s preserve parity)."""
    H, v, E0 = st["H"], st["v"], st["E0"]
    A = (H - E0 * sp.identity(H.shape[0])).tocsr()
    X = []
    for s, M in enumerate(Bev):
        rhs = M @ v; rhs -= v * (v @ rhs)
        x, info = sla.minres(A, rhs, rtol=1e-14, maxiter=5000)
        assert info == 0
        x -= v * (v @ x)
        X.append(x)
    X = np.array(X)
    BV = np.array([M @ v for M in Bev])
    return -2.0 * (BV @ X.T)   # [r, s]


def slp(g, target, sign, iters=12, verbose=False):
    gk = "%.2f" % g
    J0 = Jref(g); w = J0.sum()
    Ch = np.array([Chat[gk][p] for p in blist])
    J = J0.copy()
    rho = 2e-4
    hist = []
    for it in range(iters):
        st = solve(J, need_odd=False)
        chi = response(st)
        # scaled variables: J = Jcur + 1e-4 y ; constraints scaled by 1/EPS
        sc = 1e-4
        A = chi * sc / EPS
        c0 = (st["C"] - Ch) / EPS
        c = np.zeros(42); c[target] = -sign
        A_ub = np.vstack([A, -A]); b_ub = np.concatenate([1 - c0, 1 + c0])
        A_eq = np.ones((1, 42)); b_eq = [0.0]
        res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=[(-rho / sc, rho / sc)] * 42,
                      method="highs", options=dict(primal_feasibility_tolerance=1e-10, dual_feasibility_tolerance=1e-10))
        if res.status != 0:   # numerical-noise infeasibility at the 1e-15 level: keep current J
            hist.append(float("nan")); break
        step = res.x * sc
        J = J + step
        hist.append(float(np.max(np.abs(step))))
        if verbose:
            print(it, sign * (J - J0)[target], np.max(np.abs(st["C"] - Ch)) / EPS, hist[-1])
        if hist[-1] < 5e-11 and it >= 2:
            break
        rho = min(rho, 4 * hist[-1] + 1e-14)
    st = solve(J)
    dev = (st["C"] - Ch)
    return dict(g=g, target=blist[target], sign=sign, dJ=float(sign * (J - J0)[target]),
                maxabsdev=float(np.max(np.abs(J - J0))), argmax=blist[int(np.argmax(np.abs(J - J0)))],
                max_viol=float(np.max(np.abs(dev)) - EPS), n_active=int(np.sum(np.abs(dev) > EPS * (1 - 1e-5))),
                interior=[blist[i] for i in range(42) if abs(dev[i]) <= EPS * (1 - 1e-5)],
                gap_even=float(st["gap_even"]), gap_odd=float(st["gap_odd"]), s2=float(st["s2"]), iters=it + 1,
                sumJ=float(J.sum() - w), last_step=hist[-1], J=J.tolist())


def classes():
    """eight classes of the 42 open bonds under D4 about (1.5,1.5); representative = smallest pair."""
    perms = []
    for k in ("mx", "md", "c4"):
        perms.append(pg_perm(k, 1.5))
    seen, reps = set(), []
    for p in blist:
        if p in seen:
            continue
        orbit = {p}; frontier = [p]
        while frontier:
            q = frontier.pop()
            for pm in perms:
                t = tuple(sorted((pm[q[0]], pm[q[1]])))
                if t not in orbit:
                    orbit.add(t); frontier.append(t)
        seen |= orbit
        reps.append((min(orbit), len(orbit)))
    return reps


if __name__ == "__main__":
    mode = sys.argv[2] if len(sys.argv) > 2 else "models"
    if mode == "controls":
        # positive control: reference J reproduces Chat; negative: perturb a corner edge by 2e-4 -> infeasible
        for g in (0.0, 0.5, 0.55):
            st = solve(Jref(g)); Ch = np.array([Chat["%.2f" % g][p] for p in blist])
            J = Jref(g).copy(); k = blist.index((0, 1)); J[k] += 2e-4; J[blist.index((1, 2))] -= 2e-4
            st2 = solve(J)
            print("g=%.2f  ref: max|C-Chat|=%.3e  gaps even/odd=%.6f/%.6f  S2=%.1e   perturbed(0,1)+2e-4: max|C-Chat|=%.3e" % (
                g, np.max(np.abs(st["C"] - Ch)), st["gap_even"], st["gap_odd"], st["s2"], np.max(np.abs(st2["C"] - Ch))))
        print("classes:", classes())
    elif mode == "models":
        rows = list(csv.DictReader(open(here + "/models.csv")))
        for key in sorted(set((r["20g"], r["sign"]) for r in rows), key=lambda t: (int(t[0]), int(t[1]))):
            g = int(key[0]) / 20
            sub = [r for r in rows if (r["20g"], r["sign"]) == key]
            off = {tuple(sorted((int(r["left"]), int(r["right"])))): Fraction(int(r["offset_times_1e44"]), 10 ** 44) for r in sub}
            J0 = Jref(g)
            J = np.array([J0[i] + float(off[p]) for i, p in enumerate(blist)])
            sum_off = sum(off.values())
            st = solve(J)
            Ch = np.array([Chat["%.2f" % g][p] for p in blist])
            dev = st["C"] - Ch
            imax = max(off, key=lambda p: abs(off[p]))
            print("20g=%s sign=%s: sum(offsets)=%s  max|offset|=%.17e at %s  max|C'-Chat|-1e-8 = %+.3e  "
                  "#|dev|>(1-1e-5)eps: %d  interior: %s  gap_even=%.6f gap_odd=%.6f S2=%.1e" % (
                      key[0], key[1], sum_off, float(abs(off[imax])), imax, np.max(np.abs(dev)) - EPS,
                      int(np.sum(np.abs(dev) > EPS * (1 - 1e-5))),
                      [blist[i] for i in range(42) if abs(dev[i]) <= EPS * (1 - 1e-5)], st["gap_even"], st["gap_odd"], st["s2"]))
    elif mode == "slp":
        gs = [float(x) for x in sys.argv[3].split(",")]
        out = []
        for g in gs:
            for rep, mult in classes():
                for sign in (1, -1):
                    t = time.time()
                    res = slp(g, blist.index(rep), sign)
                    res["mult"] = mult
                    print(json.dumps({k: v for k, v in res.items() if k != "J"}), "%.0fs" % (time.time() - t), flush=True)
                    out.append(res)
        json.dump(out, open("slp_%s.json" % sys.argv[3].replace(",", "_"), "w"))
