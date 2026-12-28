import sys, time, itertools
import numpy as np
from multiprocessing import Pool
from scipy.optimize import minimize
sys.path.insert(0, '.')
import hcpv as H

A_, H_ = 0.9712738594, 0.7929301583        # own optimum agrees to 1e-9 (run_harm.py)
CELLS = [(1, 1, 1), (2, 2, 1), (2, 1, 2), (3, 1, 1), (1, 1, 2), (4, 1, 1), (1, 1, 3), (2, 2, 2), (6, 1, 1)]
NRAND = 24


def starts(sup, withS, rng):
    N = sup.N; out = []
    A, B = H.cell(A_, H_)
    Brec = 2 * np.pi * np.linalg.inv(A).T
    n = [int(round(np.linalg.norm(sup.L[i]) / np.linalg.norm(A[i]))) for i in range(3)]
    hm = starts.hm
    for m in itertools.product(*[range(k) for k in n]):
        p = sum(m[i] / n[i] * Brec[i] for i in range(3))
        if not any(m):
            continue
        Qp, Gp = hm.QG(p)
        w, Z = H.eigh(Qp, Gp)
        for idx in range(2):
            for phase in (0, np.pi / 2):
                u = np.array([np.real(Z[3 * (i % 2):3 * (i % 2) + 3, idx] * np.exp(1j * (p @ sup.x[i] + phase))) for i in range(N)])
                u -= u[0]
                z = u[1:].ravel()
                if withS: z = np.concatenate([z, np.zeros(6)])
                if np.allclose(z, 0): continue
                for sgn in (1, -1):
                    for amp in (0.125, 0.07):
                        out.append(sgn * z * amp / sup.maxfrac(z, withS))
    nz = 3 * (N - 1) + (6 if withS else 0)
    for _ in range(NRAND):
        z = rng.normal(size=nz)
        out.append(z * rng.uniform(0.03, 0.125) / sup.maxfrac(z, withS))
    return out


def job(args):
    cell, withS, seed = args
    rng = np.random.default_rng(seed)
    sup = H.Super(A_, H_, cell, rb=10.0)
    starts.hm = H.Harm(A_, H_)
    best = None; nfeas = 0; ns = 0; status = {}
    for z0 in starts(sup, withS, rng):
        ns += 1
        r = minimize(sup.obj, z0, args=(withS,), jac=True, method='SLSQP',
                     constraints=[dict(type='ineq', fun=sup.cons, jac=sup.cons_jac, args=(withS,))],
                     options=dict(maxiter=500, ftol=1e-12))
        status[r.status] = status.get(r.status, 0) + 1     # SLSQP exit codes, 0 = success
        mf = sup.maxfrac(r.x, withS)
        if mf > 0.125 + 1e-7:
            continue
        nfeas += 1
        val = sup.obj(r.x, withS)[0]
        if best is None or val < best[0]:
            best = (val, r.x, mf, r.status)
    # re-evaluate best with a larger bond table
    big = H.Super(A_, H_, cell, rb=14.0)
    dE, G, *_ = big.EG(best[1], withS)
    return cell, withS, ns, nfeas, status, best[3], best[0], best[2], dE, G, dE / G


if __name__ == '__main__':
    t0 = time.time()
    for rb in (10.0, 14.0):     # spurious first-order stress of the finite bond table, S = 1e-5 I
        sup = H.Super(A_, H_, (1, 1, 1), rb=rb)
        z = np.concatenate([np.zeros(3), [1e-5, 1e-5, 1e-5, 0, 0, 0]])
        dE, G, v, *_ = sup.EG(z, True)
        print(f'1x1x1 rb={rb:g} S=1e-5 I: uncorrected (E-E0)/G = {(dE + np.sum(sup.F0 * v)) / G:.5f}, '
              f'corrected {dE / G:.5f}', flush=True)
    tasks = [(c, s, 1000 + i) for i, c in enumerate(CELLS) for s in (False, True)]
    with Pool(12) as pool:
        for res in pool.imap_unordered(job, tasks):
            if res is None: continue
            cell, withS, ns, nf, st, bst, v, mf, dE, G, v14 = res
            print(f'cell {cell} S_free={withS}: starts {ns}, SLSQP status {dict(sorted(st.items()))}, feasible {nf}, best status {bst}, '
                  f'min (E-E0)/G = {v:.5f} (max|v|/|X| = {mf:.4f}); rb=14 recheck: E-E0 = {dE:.3e}, G = {G:.3e}, '
                  f'ratio {v14:.5f}', flush=True)
    print(f'time {time.time() - t0:.0f}s')
