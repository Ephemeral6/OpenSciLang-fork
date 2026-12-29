"""Exact check of a capped dual measure (exact fractions + Arb balls via python-flint).

Certificate JSON (exact fraction strings): R, h, D, radii/weights (shells), ramp_ends/ramp_coef, env, K0.
  nu = sum w_i sigma_{r_i} + sum a_j rho_j + (D/4pi) 1_{|x|>=R} dx,  rho_j = radial density 2r/h on [b_j-h, b_j]
  F(k) = 1 + sum w sinc(k r) + sum a 4 sin(kp) sin(kh/2)/(h k^2) - D (sin kR - kR cos kR)/k^3,  p = b - h/2
  env = [[lo, hi, wt], ...]: phi = sum wt 1_(lo, hi]   (all pieces inside (0, R))
Checks (1) w, a, D >= 0, radii in (0, R], ramps inside (0, R];  (2) int phi dnu <= K0 exactly;
       (3) F(k) > 0 for all k >= 0 (Taylor at 0, Arb cells with derivative and curvature bounds, tail bound).
Prints the exact value E = (A12 - 2 A6)/2 rounded up: by the 627b theorem (generalised to the envelope phi),
every bound -H(0)/2 - (1/2) sum lam_j K_j with H <= V + sum lam_j g_j, g_j <= phi, K_j >= K0 is <= E.
The structure of the F > 0 check follows verify.py of record 20261227-031208-gavinnull-13c8.
usage: python prove.py cert.json [--procs P]
"""
import argparse, json, math, sys, time
from fractions import Fraction as Fr
from multiprocessing import Pool
import flint
from flint import arb

flint.ctx.prec = 128

def load(path):
    c = json.load(open(path))
    nr = len(c['ramp_ends'])
    hs = [Fr(x) for x in c['ramp_h']] if 'ramp_h' in c else [Fr(c['h'])]*nr
    d = dict(R=Fr(c['R']), hs=hs, D=Fr(c['D']), K0=Fr(c['K0']),
             rad=[Fr(x) for x in c['radii']], wt=[Fr(x) for x in c['weights']],
             be=[Fr(x) for x in c['ramp_ends']], ac=[Fr(x) for x in c['ramp_coef']],
             env=[tuple(Fr(t) for t in p) for p in c['env']])
    return d

def env_mass(d):
    tot = Fr(0)
    for lo, hi, w in d['env']:
        assert 0 <= lo < hi < d['R']
        tot += w*sum((x for r, x in zip(d['rad'], d['wt']) if lo < r <= hi), Fr(0))
        for b, a, h in zip(d['be'], d['ac'], d['hs']):
            l = min(max(lo, b - h), b); u = min(max(hi, b - h), b)
            tot += w*a*(u*u - l*l)/h
    return tot

def energy(d):
    R, D = d['R'], d['D']
    def An(n):
        s = sum(w*r**(-n) for r, w in zip(d['rad'], d['wt']))
        s += sum(a*Fr(2)/h*(b**(2 - n) - (b - h)**(2 - n))/(2 - n) for b, a, h in zip(d['be'], d['ac'], d['hs']))
        return s + D*R**(3 - n)/(n - 3)
    return (An(12) - 2*An(6))/2

def curvature(d):
    """|G''| <= 2 int_0^R u^2 |g(u)| du, g = 1-D projection of nu - (D/4pi)1_{|x|<R}."""
    R, D = d['R'], d['D']
    rad, wt, be, ac, hs = d['rad'], d['wt'], d['be'], d['ac'], d['hs']
    bps = sorted(set([Fr(0), R] + rad + be + [b - h for b, h in zip(be, hs)]))
    events = {}
    for r, w in zip(rad, wt): events.setdefault(r, [0, 0])[0] -= w/(2*r)
    for b, a, h in zip(be, ac, hs):
        events.setdefault(b - h, [0, 0]); events[b - h][0] += -a + a*b/h; events[b - h][1] -= a/h
        events.setdefault(b, [0, 0]); events[b][0] -= a*b/h; events[b][1] += a/h
    c0 = -D*R*R/4 + sum(w/(2*r) for r, w in zip(rad, wt)) + sum(ac); c1 = Fr(0); c2 = D/4
    M = Fr(0)
    for u0, u1 in zip(bps[:-1], bps[1:]):
        if u0 in events: c0 += events[u0][0]; c1 += events[u0][1]
        vals = [abs(c0 + c1*u0 + c2*u0*u0), abs(c0 + c1*u1 + c2*u1*u1)]
        if c2 != 0:
            uv = -c1/(2*c2)
            if u0 < uv < u1: vals.append(abs(c0 + c1*uv + c2*uv*uv))
        M += 2*max(vals)*(u1**3 - u0**3)/3
    return M

def A(x): return arb(x.numerator)/arb(x.denominator)

G = {}
def init(path):
    d = load(path)
    G['CW'] = [(A(r), A(w)) for r, w in zip(d['rad'], d['wt'])]
    groups = {}
    for b, a, h in zip(d['be'], d['ac'], d['hs']):
        if a != 0: groups.setdefault(h, []).append((A(b - h/2), A(a)))
    G['CR'] = [(A(h), A(h)/2, lst) for h, lst in groups.items()]
    G['AD'] = A(d['D']); G['AR'] = A(d['R'])
    G['MM'] = A(curvature(d))

def GdG(k):
    g = arb(0); dg = arb(0); k2 = k*k
    for r, w in G['CW']:
        x = k*r; s, co = x.sin_cos()
        g += w*s/x; dg += w*(x*co - s)/(k2*r)
    for AH, AQ, lst in G['CR']:
        sq, cq = (k*AQ).sin_cos()
        gr = arb(0); dgr = arb(0)
        for p, a in lst:
            sp, cp = (k*p).sin_cos()
            gr += a*sp; dgr += a*p*cp
        g += 4*sq*gr/(AH*k2)
        dg += 4*(sq*dgr + AQ*cq*gr)/(AH*k2) - 8*sq*gr/(AH*k2*k)
    AR, AD = G['AR'], G['AD']
    x = k*AR; s, co = x.sin_cos()
    B = (s - x*co)/(k2*k)
    g -= AD*B; dg -= AD*(AR*AR*s/k2 - 3*B/k)
    return g, dg

def check(seg):
    a, b, w0 = seg
    n = int(math.ceil((b - a)/w0))
    stack = [(a + i*(b - a)/n, a + (i + 1)*(b - a)/n, 0) for i in range(n)]
    cells = 0; worst = None; maxd = 0
    while stack:
        u, v, dep = stack.pop()
        m = (u + v)/2; dl = (v - u)/2
        g, dg = GdG(A(m))
        low = 1 + g - abs(dg)*A(dl) - G['MM']*A(dl)*A(dl)/2
        if low > 0:
            cells += 1; maxd = max(maxd, dep)
            lv = float(low.mid()) - float(low.rad())
            if worst is None or lv < worst[0]: worst = (lv, float(m))
        else:
            if dep > 40: return dict(ok=False, at=float(m), cells=cells)
            stack.append((m, v, dep + 1)); stack.append((u, m, dep + 1))
    return dict(ok=True, cells=cells, worst=worst, maxd=maxd)

def up(x, n=9):
    q = 10**n; v = math.ceil(x*q)
    return ('-' if v < 0 else '') + f'{abs(v)//q}.{abs(v) % q:0{n}d}'

def main():
    ap = argparse.ArgumentParser(); ap.add_argument('cert'); ap.add_argument('--procs', type=int, default=1)
    args = ap.parse_args()
    t0 = time.time()
    d = load(args.cert)
    R, D = d['R'], d['D']
    assert D >= 0 and R > 0 and len(d['rad']) == len(d['wt']) and len(d['be']) == len(d['ac']) == len(d['hs'])
    assert all(w >= 0 for w in d['wt']) and all(0 < r <= R for r in d['rad'])
    assert all(a >= 0 for a in d['ac']) and all(h > 0 and 0 < b - h and b <= R for b, h in zip(d['be'], d['hs']))
    em = env_mass(d)
    envs = ', '.join(f'{float(w):g} on ({float(lo):g}, {float(hi):g}]' for lo, hi, w in d['env'])
    print(f'shells {len(d["rad"])} ramps {len(d["be"])} widths {sorted(set(float(h) for h in d["hs"]))} R {R} D {float(D):.9f}')
    print(f'envelope phi = {envs}: int phi dnu = {float(em):.9f} <= K0 = {d["K0"]} : {em <= d["K0"]}')
    if not em <= d['K0']: print('NOT VALID: envelope constraint'); sys.exit(1)
    G0 = sum(d['wt']) + sum(a*(b*b - (b - h)**2)/h for a, b, h in zip(d['ac'], d['be'], d['hs'])) - D*R**3/3
    F0 = 1 + G0
    if F0 <= 0: print('NOT VALID: F(0) <= 0'); sys.exit(1)
    M = curvature(d)
    S1 = sum(w/r for r, w in zip(d['rad'], d['wt'])); S2 = 4*sum(a/h for a, h in zip(d['ac'], d['hs']))
    def tail(k): return S1/k + S2/k**2 + D*(1 + k*R)/k**3
    K = 1
    while tail(Fr(K)) >= Fr(999, 1000): K *= 2
    lo, hi = max(1, K//2), K
    while hi - lo > 1:
        mid = (lo + hi)//2
        if tail(Fr(mid)) < Fr(999, 1000): hi = mid
        else: lo = mid
    K = hi
    k0 = Fr(1, 2**10)
    while 1 + G0 - M*k0*k0/2 <= F0/2: k0 /= 2
    print(f'F(0) = {float(F0):.6e}  |G\'\'| <= {float(M):.3f}  [0, {k0}] by Taylor;  |G| < 0.999 for k >= {K}')
    w0 = Fr(1, 2**max(0, int(math.log2(math.sqrt(float(M))/0.5))))
    nseg = max(1, args.procs*16)
    edges = [k0 + (Fr(K) - k0)*i/nseg for i in range(nseg + 1)]
    segs = [(edges[i], edges[i+1], w0) for i in range(nseg)]
    if args.procs > 1:
        with Pool(args.procs, initializer=init, initargs=(args.cert,)) as pool: res = pool.map(check, segs, chunksize=1)
    else:
        init(args.cert); res = list(map(check, segs))
    bad = [r for r in res if not r['ok']]
    if bad: print(f'NOT VALID: cannot prove F > 0 near k = {bad[0]["at"]:.9f}'); sys.exit(1)
    cells = sum(r['cells'] for r in res); worst = min(r['worst'] for r in res)
    print(f'F > 0 proved on [{k0}, {K}]: {cells} cells; smallest lower bound {worst[0]:.3e} near k = {worst[1]:.4f} ({time.time()-t0:.0f}s)')
    E = energy(d)
    print(f'VALID. ceiling E = (A12 - 2 A6)/2 <= {up(E)}')

if __name__ == '__main__':
    main()
