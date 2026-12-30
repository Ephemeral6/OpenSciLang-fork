"""Float cross-check (not part of the proof): R(x0 + t u) - R(x0) for random unit u and
t in (0, T] at each FCC representative, by direct summation over the same FCC points
(|v|^2 <= RQ, identical truncation for both values), compared with the second-order
prediction t^2 u^T H_R u / 2.  Usage: python3 check_ball.py [RQ] [NSAMP]"""
import sys
import numpy as np
import local

RQ = local.RQ
NS = int(sys.argv[2]) if len(sys.argv) > 2 else 400
T = float(local.T)
rng = np.random.default_rng(7)
for x0 in local.REPS:
    Bm = local.find_basis(x0)
    N = np.rint(np.linalg.solve(Bm.astype(float), local.V2.T.astype(float)).T).astype(np.int64)
    P = np.stack([N[:, 1] ** 2, N[:, 2] ** 2, 2 * N[:, 1] * N[:, 2], 2 * N[:, 0] * N[:, 2],
                  2 * N[:, 0] * N[:, 1]], 1).astype(float)
    Q = local.Q
    E3, E6 = (Q ** -3).sum(), (Q ** -6).sum()
    RF = E3 * E3 / E6
    U = rng.normal(size=(NS, 5))
    U /= np.linalg.norm(U, axis=1)[:, None]
    worst = np.inf
    maxR = -np.inf
    for frac in (0.1, 0.5, 1.0):
        t = frac * T
        q = Q[None, :] + t * (U @ P.T)
        R = (q ** -3).sum(1) ** 2 / (q ** -6).sum(1)
        worst = min(worst, float(((RF - R) / t ** 2).min()))
        maxR = max(maxR, float((R - RF).max()))
    print('x0', [str(v) for v in x0], 'R_F(trunc) %.12f' % RF,
          'max R - R_F %.3e' % maxR, 'min (R_F - R)/t^2 %.4f' % worst, flush=True)
