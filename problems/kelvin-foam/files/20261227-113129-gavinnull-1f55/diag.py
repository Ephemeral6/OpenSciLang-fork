import sys, json, numpy as np
sys.path.insert(0, ".")
import flathess as fh

def proj(foam, x, it=60):
    for k in range(it):
        c = np.asarray(foam.c(x)); m = np.abs(c).max()
        if m < 1e-15:
            break
        J = np.asarray(foam.Jc(x))
        x = x - np.linalg.lstsq(J, c, rcond=1e-12)[0]
    return x, m, k

for p in sys.argv[1:]:
    d, Lr, G, P, n, cells = fh.build(p)
    X, L, cf, uf, sp, nfo = fh.topology(d, Lr, G, P, n, cells)
    foam = fh.Foam(X, L, cf, uf, n)
    x, _ = fh.polish(foam, foam.x0)
    g, J, lam, kr = fh.lagr(foam, x)
    ev, vecs, *_ = fh.reduced(foam, x, lam, J)
    F0 = float(foam.F(x)); z = vecs[:, 0] / np.linalg.norm(vecs[:, 0])
    rows = []
    for t in [1e-2, 3e-3, 1e-3, 3e-4]:
        yp, mp, kp = proj(foam, x + t * z); ym, mm, km = proj(foam, x - t * z)
        sym = (float(foam.F(yp)) + float(foam.F(ym)) - 2 * F0) / (ev[0] * t * t)
        one = (float(foam.F(yp)) - F0) / (0.5 * ev[0] * t * t)
        rows.append(dict(t=t, ratio_one_sided=one, ratio_symmetric=sym, maxc=max(mp, mm), iters=max(kp, km)))
    print(json.dumps(dict(name=d["name"], ev_min=float(ev[0]), rows=rows)), flush=True)
