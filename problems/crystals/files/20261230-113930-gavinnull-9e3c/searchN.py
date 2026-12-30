"""Numerical: maximise -2E (mode 'E') or the n=3-decoupled bound U2 (mode 'U2')
over the N=3 small-gap region S3 outside N_F, the union over the five 156d
group-b rows (sigma_r, tau_r) of {sigma_hat <= sigma_r, tau_hat <= tau_r},
where sigma_hat = max |sv(T) - 1|, T = B(x) B0^{-1} (natural correspondence with
the FCC(110) writing), tau_hat = max(|e1|, |e2|, |e1 - e2|), e_j = t_j - j w / 3.
Usage: python3 searchN.py MODE W SEED   (W > 0: search inside x0 +- W*delta of bf_box.json;
                                        W = 0: whole S3)
"""
import sys, json, numpy as np
import search3
from search3 import energy, X0, S0
import lay3
from scipy.optimize import differential_evolution, minimize

ROWS = [(0.0457, 0.0457), (0.06855, 0.01713), (0.01951, 0.07804), (0.08015, 0.002), (0.002, 0.10019)]
D0 = search3.D0
B0 = np.array([[D0, 0, 1.5 * D0], [0, np.sqrt(2) * D0, 1.5 * np.sqrt(2) * D0], [0, 0, 1.5 * D0]])
B0i = np.linalg.inv(B0)


def sig_tau(x):
    a, b, m = x[:3]
    h = x[3:6]
    p = x[6:12].reshape(3, 2)
    ux, vx, vy = np.sqrt(a), m / np.sqrt(a), np.sqrt(b - m * m / a)
    s = p.sum(0)
    cart = lambda q: np.array([q[0] * ux + q[1] * vx, q[1] * vy])
    w = np.r_[cart(s), h.sum()]
    B = np.array([[ux, vx, w[0]], [0, vy, w[1]], [0, 0, w[2]]])
    T = B @ B0i
    sv = np.linalg.svd(T, compute_uv=False)
    sig = np.max(np.abs(sv - 1))
    t1 = np.r_[cart(p[0]), h[0]]
    t2 = np.r_[cart(p[0] + p[1]), h[0] + h[1]]
    e1, e2 = t1 - w / 3, t2 - 2 * w / 3
    tau = max(np.linalg.norm(e1), np.linalg.norm(e2), np.linalg.norm(e1 - e2))
    return sig, tau


def nf_depth(x):
    """< 0 inside N_F; > 0 outside every row"""
    sg, ta = sig_tau(x)
    return min(max(sg / sr, ta / tr) for sr, tr in ROWS) - 1.0


def n3gain(x):
    a, b, m = x[:3]
    H = x[3:6].sum()
    lay = lay3.Layer(a, b, m)
    g = np.arange(32) / 32
    Z = np.stack(np.meshgrid(g, g, indexing='ij'), -1).reshape(-1, 2)
    v, mn = lay.C(Z, H, retmin=True)
    v = np.where(mn >= b, v, -np.inf)
    k = int(np.argmax(v))
    r = minimize(lambda z: -lay.C(z, H) + 1e4 * max(0, b - lay.C(z, H, retmin=True)[1]), Z[k],
                 method='Nelder-Mead', options=dict(xatol=1e-8, fatol=1e-11, maxiter=400))
    best = max(v[k], -r.fun)
    s = (x[6:8] + x[8:10] + x[10:12]) % 1
    return 2 * (best - lay.C(s, H))


def obj(x, mode):
    a, b, m = x[:3]
    pen = max(0.0, a - b) * 100 + max(0.0, m - a / 2) * 100 + max(0.0, min(x[3:6]) - 0.54) * 100
    if pen > 0:
        return 40 + pen
    dep = nf_depth(x)
    if dep < 0:
        return 30 - dep * 100
    e, ms, mb = energy(x)
    pen = max(0.0, S0 - ms) * 1000 + max(0.0, b - mb) * 1000
    val = e + (n3gain(x) if mode == 'U2' else 0.0)
    return -val + pen


def main():
    mode, W, seed = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
    search3.load_box()
    lo = np.array([0.735, 0.735, 0.0, 0.05, 0.05, 0.05] + [0.0] * 6)
    hi = np.array([2.0, 2.0, 1.0, 1.35, 1.35, 1.35] + [1.0] * 6)
    if W > 0:
        lo = np.maximum(lo, X0 - W * search3.DELTA)
        hi = np.minimum(hi, X0 + W * search3.DELTA)
    f = lambda x: obj(x, mode)
    r = differential_evolution(f, list(zip(lo, hi)), seed=seed, popsize=(20 if mode == 'E' else 10), maxiter=(300 if mode == 'E' else 120), tol=1e-10,
                               polish=False, init='sobol')
    r2 = minimize(f, r.x, method='Nelder-Mead', options=dict(maxiter=6000, xatol=1e-9, fatol=1e-11))
    x = r2.x if r2.fun < r.fun else r.x
    e, ms, mb = energy(x)
    sg, ta = sig_tau(x)
    print('mode=%s W=%g seed=%d: obj=%.7f  -2E=%.7f  n3gain=%.6f  sigma_hat=%.5f tau_hat=%.5f nf_depth=%.4f minsep=%.5f n3min-b=%.5f rho=%.3f' % (
        mode, W, seed, -min(r.fun, r2.fun), e, n3gain(x), sg, ta, nf_depth(x), ms, mb - x[1], search3.rho(x)))
    print('x=%s' % np.array2string(x, precision=8, max_line_width=400))


if __name__ == '__main__':
    main()
