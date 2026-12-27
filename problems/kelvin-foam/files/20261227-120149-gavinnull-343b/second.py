"""Second-order check / dense projected modified-Newton descent (small cases).
python second.py FILE m [maxit] [flat|STATE.npy]
Starts from the Newton-KKT point of foamcheck.solve (or the flat mesh, or a
saved state; the final state is written to out/q_NAME_m.npy), computes reduced-Hessian
eigenvalues on the tangent space of the volume constraints (translation pinned),
then descends with eigenvalue-modified Newton steps (+ negative-curvature steps)
followed by constraint restoration, accepting only steps that lower the area.
"""
import json, os, sys
import numpy as np
import scipy.linalg as sla
from foamcheck import Foam, solve


def restore(foam, q, idx, it=20):
    for _ in range(it):
        ev = foam.evaluate(q)
        r = ev["V"] - foam.V0
        if np.abs(r).max() < 1e-13:
            break
        J = ev["J"][:, idx].toarray()
        q = q.copy(); q[idx] -= J.T @ np.linalg.solve(J @ J.T, r)
    return q


def reduced(foam, q, idx):
    ev = foam.evaluate(q)
    J = ev["J"][:, idx].toarray()
    lam = np.linalg.lstsq(J.T, ev["gradF"][idx], rcond=None)[0]
    ev = foam.evaluate(q, lam, hess=True)
    Z = sla.null_space(J)
    H = ev["HL"][idx][:, idx].toarray()
    gr = Z.T @ (ev["gradF"][idx] - J.T @ lam)
    Hr = Z.T @ H @ Z
    w, U = np.linalg.eigh((Hr + Hr.T) / 2)
    return ev, Z, gr, w, U


def main():
    d = json.load(open(sys.argv[1])); m = int(sys.argv[2])
    maxit = int(sys.argv[3]) if len(sys.argv) > 3 else 60
    foam = Foam(d, m)
    idx = np.arange(3, len(foam.q0))
    if len(sys.argv) > 4 and sys.argv[4] == "flat":
        q, ok = foam.q0.copy(), "flat start"
    elif len(sys.argv) > 4:
        q, ok = np.load(sys.argv[4]), "loaded " + sys.argv[4]
    else:
        q, lam, ok = solve(foam, log=lambda s: None)
    u_flat = foam.evaluate(foam.q0)["uA"]
    ev, Z, gr, w, U = reduced(foam, q, idx)
    print(f"newton point: S={foam.S(ev['F']):.12f} conv={ok} |g_r|={np.linalg.norm(gr):.1e} "
          f"eig_min={w[:4]} n_neg={(w < -1e-10).sum()} min_tri={ev['A'].min():.3e}", flush=True)
    for it in range(maxit):
        F0 = ev["F"]
        wm = np.maximum(np.abs(w), 1e-6 * max(1.0, w.max()))
        dz = -U @ ((U.T @ gr) / wm)
        cand = [dz]
        if w[0] < -1e-10:
            v = U[:, 0] if U[:, 0] @ gr <= 0 else -U[:, 0]
            cand.append(dz + 0.03 * v)
            cand.append(0.03 * v)
        best = None
        for c in cand:
            a = 1.0
            while a > 1e-8:
                qn = q.copy(); qn[idx] += Z @ (a * c)
                qn = restore(foam, qn, idx)
                en = foam.evaluate(qn)
                if en["A"].min() > 0 and en["F"] < F0 - 1e-15:
                    if best is None or en["F"] < best[1]:
                        best = (qn, en["F"])
                    break
                a /= 2
        if best is None:
            print(f"it {it}: no decrease; stop", flush=True)
            break
        q = best[0]
        ev, Z, gr, w, U = reduced(foam, q, idx)
        print(f"it {it} S={foam.S(ev['F']):.12f} |g_r|={np.linalg.norm(gr):.1e} eig_min={w[0]:.2e} "
              f"n_neg={(w < -1e-10).sum()} min_tri={ev['A'].min():.3e} vol_spread={np.ptp(ev['V'])/foam.V0:.1e}", flush=True)
        if np.linalg.norm(gr) < 1e-11 and w[0] > -1e-10:
            break
    cosmin = np.einsum("ti,ti->t", ev["uA"], u_flat).min()
    print(f"FINAL {d['name']} m={m} S={foam.S(ev['F']):.12f} |g_r|={np.linalg.norm(gr):.1e} "
          f"eig_min={w[0]:.2e} min_cos_normal_vs_flat={cosmin:.4f} min_tri={ev['A'].min():.3e}", flush=True)
    os.makedirs("out", exist_ok=True)
    np.save(f"out/q_{d['name']}_{m}.npy", q)


if __name__ == "__main__":
    main()
