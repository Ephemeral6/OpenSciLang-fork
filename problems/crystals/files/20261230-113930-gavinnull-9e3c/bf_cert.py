"""Rigorous check (Arb balls, python-flint) that the Bai-coordinate box B_F
around the FCC(110) three-atom writing lies inside the (sigma, tau)
neighbourhood R(sigma, tau) of record 156d (group b references).

Configuration with Bai coordinates x = (a, b, m, h1, h2, h3, p1, p2, p3):
  basis u = (sqrt a, 0, 0), v = (m/sqrt a, sqrt(b - m^2/a), 0),
  w = (s.P, H), s = p1 + p2 + p3 (unreduced, near (3/2, 3/2)), H = h1+h2+h3,
  atoms t0 = 0, t1 = (p1.P, h1), t2 = ((p1+p2).P, h1+h2).
Reference x0: a0 = D0^2, b0 = 2 D0^2, m0 = 0, h = D0/2, p = (1/2, 1/2),
D0 = 0.971230848 (the FCC scale used by 156d).  T = B B0^{-1}.
Polar decomposition T = Q (I+S): ||S||_op <= ||T - I||_op (Weyl), and the
atom displacements are e_j = t_j - T t_j0 (t_j0 = j w0 / 3, so T t_j0 = j w/3).
Usage: python3 bf_cert.py EPS  (EPS scales the default half-widths)
"""
import sys, json
from flint import arb, arf, ctx

ctx.prec = 200


def iv(lo, hi):
    lo, hi = arb(lo), arb(hi)
    return arb.union(lo, hi)


def rho_ub(N):
    """rigorous upper bound for the spectral radius of a 3x3 matrix with
    nonnegative ball entries (Collatz-Wielandt with a float Perron vector)"""
    xf = [1.0, 1.0, 1.0]
    Nf = [[float(N[i][j].mid()) for j in range(3)] for i in range(3)]
    for _ in range(300):
        y = [sum(Nf[i][j] * xf[j] for j in range(3)) for i in range(3)]
        s = max(y)
        xf = [max(t / s, 1e-6) for t in y]
    x = [arb(repr(t)) for t in xf]
    return max(((sum((N[i][j] * x[j] for j in range(3)), arb(0)) / x[i]).upper() for i in range(3)))


def main():
    eps = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
    names = ['da', 'db', 'dm', 'dh', 'dpx', 'dpy']
    SIG, TAU = arb('0.0456'), arb('0.0456')
    D0 = arb('0.971230848')
    a0 = D0 * D0
    b0 = 2 * a0
    h0 = D0 / 2
    # half-widths (exact decimals), scaled by eps
    base = dict(da='0.0360', db='0.0720', dm='0.0250', dh='0.0090', dpx='0.0090', dpy='0.0064')
    if len(sys.argv) > 2:
        base = dict(zip(names, sys.argv[2:8]))
    dd = {k: arb(v) * arb(eps) for k, v in base.items()}
    # rational box: centre values rounded to 6 decimals inwards is unnecessary;
    # the box is defined as [x0 - delta, x0 + delta] with x0 computed in Arb.
    A = iv(a0 - dd['da'], a0 + dd['da'])
    B = iv(b0 - dd['db'], b0 + dd['db'])
    M = iv(0, dd['dm'])
    dh = iv(-dd['dh'], dd['dh'])
    dpx = iv(-dd['dpx'], dd['dpx'])
    dpy = iv(-dd['dpy'], dd['dpy'])
    ux = A.sqrt()
    vx = M / ux
    vy = (B - M * M / A).sqrt()
    sq2 = arb(2).sqrt()
    # T - I (entries derived in the record; independent deviations combined)
    S3px = 3 * dpx  # range of sum of three independent deviations
    S3py = 3 * dpy
    S3h = 3 * dh
    M11 = (ux - D0) / D0
    M12 = vx / (sq2 * D0)
    M22 = (vy - sq2 * D0) / (sq2 * D0)
    M13 = (2 / (3 * D0)) * (S3px * ux + S3py * vx)
    M23 = (2 / (3 * D0)) * (S3py * vy)
    M33 = (2 / (3 * D0)) * S3h
    mags = [[abs(M11).upper(), abs(M12).upper(), abs(M13).upper()],
            [arb(0), abs(M22).upper(), abs(M23).upper()],
            [arb(0), arb(0), abs(M33).upper()]]
    mags = [[arb(x) for x in r] for r in mags]
    # ||T-I||_op <= ||mags||_op;  ||mags||_op^2 = lambda_max(N), N = mags^T mags >= 0.
    N = [[sum((mags[k][i] * mags[k][j] for k in range(3)), arb(0)) for j in range(3)] for i in range(3)]
    # Collatz-Wielandt: lambda_max(N) <= max_i (N x)_i / x_i for any x > 0; x by power iteration (floats)
    xf = [1.0, 1.0, 1.0]
    Nf = [[float(N[i][j].mid()) for j in range(3)] for i in range(3)]
    for _ in range(200):
        y = [sum(Nf[i][j] * xf[j] for j in range(3)) for i in range(3)]
        s = max(y)
        xf = [max(t / s, 1e-6) for t in y]
    x = [arb(repr(t)) for t in xf]
    lam = max(((sum((N[i][j] * x[j] for j in range(3)), arb(0)) / x[i]).upper() for i in range(3)))
    sigma_ub = arb(lam).sqrt().upper()
    # sharper: T^T T = I + Nk, Nk = M + M^T + M^T M; |lambda(Nk)| <= kappa = rho(|Nk|);
    # singular values of T lie in [sqrt(1-kappa), sqrt(1+kappa)], so ||S|| <= 1 - sqrt(1-kappa).
    Mi = [[M11, M12, M13], [arb(0), M22, M23], [arb(0), arb(0), M33]]
    Nk = [[Mi[i][j] + Mi[j][i] + sum((Mi[k][i] * Mi[k][j] for k in range(3)), arb(0)) for j in range(3)] for i in range(3)]
    Nabs = [[arb(abs(Nk[i][j]).upper()) for j in range(3)] for i in range(3)]
    kappa = arb(rho_ub(Nabs))
    assert kappa < 1
    sigma_k = (1 - (1 - kappa).sqrt()).upper()
    sigma_weyl = sigma_ub
    sigma_ub = min(arb(sigma_k), arb(sigma_weyl), key=lambda t: float(t.mid()))
    frob_ub = sum((mags[i][j] ** 2 for i in range(3) for j in range(3)), arb(0)).sqrt().upper()
    # atom displacements: e1 = (q1.P, (2h1-h2-h3)/3), q1 = (2p1-p2-p3)/3, etc.
    four3 = arb(4) / 3
    def disp(cx, cy, ch):
        # cx, cy, ch: coefficient sums |c| (sum of |coeffs| of the three deviations)
        qx = iv(-cx * dd['dpx'], cx * dd['dpx'])
        qy = iv(-cy * dd['dpy'], cy * dd['dpy'])
        hz = iv(-ch * dd['dh'], ch * dd['dh'])
        ex = qx * ux + qy * vx
        ey = qy * vy
        ex, ey, hz = arb(abs(ex).upper()), arb(abs(ey).upper()), arb(abs(hz).upper())
        return (ex * ex + ey * ey + hz * hz).sqrt().upper()
    e1 = disp(four3, four3, four3)       # (2, -1, -1)/3 -> sum |c| = 4/3
    e2 = disp(four3, four3, four3)       # (1, 1, -2)/3
    e12 = disp(four3, four3, four3)      # (1, -2, 1)/3
    tau_ub = max(e1, e2, e12)
    ok = (arb(sigma_ub) < SIG) and (arb(tau_ub) < TAU)
    out = dict(eps=eps, D0='0.971230848', halfwidths={k: str(arb(v).mid()) for k, v in dd.items()},
               sigma_ub=str(arb(sigma_ub).str(10, radius=False)), sigma_weyl=str(arb(sigma_weyl).str(10, radius=False)), sigma_kappa=str(arb(sigma_k).str(10, radius=False)), frob_ub=str(arb(frob_ub).str(10, radius=False)),
               tau_ub=str(arb(tau_ub).str(10, radius=False)), ok=bool(ok))
    print(json.dumps(out, indent=1))
    # delta vector for search3.py (floats; numerics only)
    a0f = float(a0.mid()); D0f = 0.971230848
    delta = [float(dd['da'].mid()), float(dd['db'].mid()), float(dd['dm'].mid())] + [float(dd['dh'].mid())] * 3 + \
            [float(dd['dpx'].mid()), float(dd['dpy'].mid())] * 3
    if ok:
        json.dump(dict(delta=delta, D0=D0f, cert=out), open('bf_box.json', 'w'), indent=1)
    print('VALID' if ok else 'NOT VALID')


if __name__ == '__main__':
    main()
