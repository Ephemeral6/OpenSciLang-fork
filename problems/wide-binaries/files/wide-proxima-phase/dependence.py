"""Dependence controls for the Proxima orbit. Distances in pc or au, speeds in
km/s, mass in solar units, time in kyr, output angles in degrees.
"""
from pathlib import Path
import sys

import numpy as np
from scipy.signal import lfilter

from envelope import write

AU = 149597870.7
YEAR = 31557600.
PC = 648000./np.pi
GM = 1.3271244e11 / AU
TAU = 2*np.pi
# Relative Galactic vectors in Table B.1 and total mass in section 3.2.
CENTER = np.array([-.05622, -.00198, -.02785, -.099, .173, .187, 2.165])
SD = np.array([.00089, .00089, .00002, .038, .027, .016, .008])
N, REPS, SEED = 100000, 16, 33251


def orbit(X):
    r = X[:, :3]*PC
    v = X[:, 3:6]
    mu = GM*X[:, 6]
    d = np.linalg.norm(r, axis=1)
    v2 = np.square(v).sum(1)
    h = np.cross(r, v)
    j = np.linalg.norm(h, axis=1)
    dot = (r*v).sum(1)
    assert np.all((d > 0) & (mu > 0) & (j > 0))
    ok = d*v2 < 2*mu
    r, v, mu, d, v2, h, j, dot = (c[ok] for c in (r, v, mu, d, v2, h, j, dot))
    a = d/(2-d*v2/mu)
    ec, es = 1-d/a, dot/np.sqrt(a*mu)
    e = np.hypot(ec, es)
    assert np.all((0 < e) & (e < 1))
    E = np.arctan2(es, ec) % TAU
    f = np.arctan2(j*dot/(d*mu), j*j/(d*mu)-1) % TAU
    P = TAU*np.sqrt(a**3/mu)*AU/YEAR/1000
    T = P*(1-(E-es)/TAU)
    ev = np.cross(v, h)/mu[:, None]-r/d[:, None]
    g = np.arctan2((np.cross(ev, r)*h).sum(1)/j, (ev*r).sum(1)) % TAU
    assert np.max(abs(np.linalg.norm(ev, axis=1)-e)) < 1e-12
    err = np.max(abs(np.degrees(g-f)))
    assert err < 1e-8
    return dict(d=d, v=np.sqrt(v2), a=a, P=P, T=T, e=e, E=np.degrees(E),
                nu=np.degrees(f)), err


def invert(P, T, e, bisect=False):
    assert np.all((P >= T) & (T > 0) & (e >= 0) & (e < 1))
    M = TAU*(1-T/P)
    if bisect:
        left, right = np.zeros_like(M), np.full_like(M, TAU)
        for _ in range(53):
            x = .5*(left+right)
            lower = x-e*np.sin(x) < M
            left = np.where(lower, x, left)
            right = np.where(lower, right, x)
        E = (left+right)/2
    else:
        E = np.where(M < np.pi, M+.8*e, M-.8*e)
        for _ in range(9):
            E -= (E-e*np.sin(E)-M)/(1-e*np.cos(E))
    assert np.max(abs(E-e*np.sin(E)-M)) < 2e-13
    return np.degrees(np.arctan2(np.sqrt(1-e**2)*np.sin(E), np.cos(E)-e) % TAU)


def summary(x):
    l, b, h = np.quantile(x, [.16, .5, .84])
    return dict(n=len(x), q16=l, q50=b, q84=h, width=h-l, sd=x.std(ddof=1))


def artificial():
    # One possible interpolant. Treat printed central values as medians
    # only in this hypothetical example. The solid strokes are best fits.
    r = np.linspace(0, 1, 100001)
    def make(x):
        return np.interp(r, [0, .16, .5, .84, 1], x)
    P = make([488., 507., 547., 613., 650.])
    T = make([200., 242., 283., 342., 395.])
    e = make([.34, .41, .5, .58, .64])
    rng = np.random.default_rng(SEED+1)
    rows = []
    for label, t in [("aligned", T), ("opposite", T[::-1]), ("scrambled", rng.permutation(T))]:
        f = invert(P, t, e, True)
        for name, v in [("P", P), ("T", t), ("e", e), ("nu", f)]:
            rows.append(dict(mode=label, quantity=name, **summary(v)))
    return rows


def one(z, rho, rep):
    if rho:
        eps = z*np.sqrt(1-rho*rho)
        eps[0] = z[0]
        z = lfilter([1.], [1., -rho], eps, axis=0)
    y, err = orbit(CENTER+SD*z)
    P, T, e, f = (y[k] for k in ("P", "T", "e", "nu"))
    recovered = invert(P, T, e, bisect=True)
    residual = np.max(abs((recovered-f+180) % 360-180))
    assert residual < 1e-8
    meta = dict(rep=rep, rho=rho)
    corr = np.corrcoef([P, T, e])
    diag = dict(**meta, drawn=N, bound=len(P), vector_error=err, inversion_error=residual,
                corr_PT=corr[0, 1], corr_Pe=corr[0, 2], corr_Te=corr[1, 2])
    rows = [dict(**meta, variable=k, **summary(v)) for k, v in y.items()]
    rng = np.random.default_rng([SEED, rep, 1])
    p, t, x = map(rng.permutation, (P, T, e))
    for k, triple in [
            ("perm_T", (P, t, e)), ("perm_e", (P, T, x)), ("perm_P", (p, T, e)),
            ("perm_Te", (P, t, x))]:
        a, b, c = triple
        good = (a >= b) & (b > 0)
        s = invert(a[good], b[good], c[good])
        rows.append(dict(**meta, variable=k, **summary(s)))
    return rows, diag


def main(folder):
    # Negative control: unrealizable time to *next* periastron is rejected.
    try:
        invert(np.array([1.]), np.array([1.01]), np.array([.5]))
    except AssertionError:
        pass
    else:
        raise RuntimeError("accepted T>P")
    assert abs(invert(np.array([10.]), np.array([5.]), np.array([.9]))[0]-180.) < 1e-11
    assert abs(invert(np.array([10.]), np.array([7.5]), np.array([0.]))[0]-90.) < 1e-11
    write(folder/"synthetic.csv", artificial())
    y, _ = orbit(CENTER[None, :])
    write(folder/"center.csv", [{k: v[0] for k, v in y.items()}])
    raw, diagnostics = [], []
    for rep in range(REPS):
        z = np.random.default_rng([SEED, rep, 0]).standard_normal((N, 7))
        for rho in (0., .8):
            r, d = one(z, rho, rep)
            raw.extend(r)
            diagnostics.append(d)
    write(folder/"mc.csv", raw)
    write(folder/"diagnostics.csv", diagnostics)
    rows = []
    for rho in (0., .8):
        for key in dict.fromkeys(r["variable"] for r in raw):
            subset = [v for v in raw if v["rho"] == rho and v["variable"] == key]
            mean = {k: np.mean([v[k] for v in subset]) for k in ("q16", "q50", "q84", "width", "sd")}
            width = np.array([v["width"] for v in subset])
            rows.append(dict(rho=rho, variable=key, draws=N*REPS,
                             used=sum(v["n"] for v in subset), **mean, min_width=width.min(),
                             max_width=width.max(), se_width=width.std(ddof=1)/np.sqrt(REPS)))
    write(folder/"means.csv", rows)
    print(*[v for v in rows if v["variable"] in ("nu", "perm_T", "perm_e")], sep="\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
