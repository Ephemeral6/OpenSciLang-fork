"""Rigorous check of a two-point dual certificate for V(r) = r^-12 - 2 r^-6 in R^3 (exact fractions + Arb balls).

Certificate (JSON, all numbers exact fraction strings): R, D, lam, radii/weights (shells), h, ramp_ends/ramp_coef.
  nu = sum w_i sigma_{r_i} + sum a_j rho_j,  rho_j = radial density 2r/h on [b_j - h, b_j],
  mu = delta_0 + lam [nu - (D/4pi) 1_{|x|<R} dx],  F(k) = 1 + lam G(k),
  G(k) = sum w_i sinc(k r_i) + sum a_j 4 sin(k p_j) sin(k h/2)/(h k^2) - D (sin kR - kR cos kR)/k^3,  p_j = b_j - h/2.
Proves F(k) > 0 for every k >= 0 and prints the exact ceilings
  L <= lam (A12 - 2 A6)/2  and  L <= -lam A6^2/(2 A12)  (radii scaled by c, c^6 = A12/A6),
  A_n = int r^-n dnu + D R^(3-n)/(n-3).
usage: python verify.py cert.json [--procs P] [--lam p/q] [--wscale p/q]
"""
import argparse, json, math, sys, time
from fractions import Fraction as Fr
from multiprocessing import Pool
import flint
from flint import arb

ap = argparse.ArgumentParser()
ap.add_argument('cert'); ap.add_argument('--procs', type=int, default=1)
ap.add_argument('--lam'); ap.add_argument('--wscale')
args = ap.parse_args()
flint.ctx.prec = 128
c = json.load(open(args.cert))
R = Fr(c['R']); D = Fr(c['D']); lam = Fr(args.lam or c['lam'])
rad = [Fr(x) for x in c.get('radii', [])]; wt = [Fr(x) for x in c.get('weights', [])]
h = Fr(c['h']) if c.get('ramp_ends') else Fr(1)
be = [Fr(x) for x in c.get('ramp_ends', [])]; ac = [Fr(x) for x in c.get('ramp_coef', [])]
if args.wscale:
    s = Fr(args.wscale); wt = [w*s for w in wt]; ac = [a*s for a in ac]
assert len(rad) == len(wt) and len(be) == len(ac)
assert lam > 0 and D >= 0 and h > 0 and R > 0
assert all(w >= 0 for w in wt) and all(0 < r <= R for r in rad)
assert all(a >= 0 for a in ac) and all(0 < b - h and b <= R for b in be)
pj = [b - h/2 for b in be]

# ---- exact value at k = 0 --------------------------------------------------------------------
G0 = sum(wt) + sum(a*(b*b - (b - h)**2)/h for a, b in zip(ac, be)) - D*R**3/3
F0 = 1 + lam*G0

# ---- curvature bound: G(k) = int g(u) cos(ku) du, |G''| <= 2 int_0^R u^2 |g(u)| du ----------------
# g(u) = sum w/(2r) 1[u<=r] + sum a clamp((b-u)/h, 0, 1) - D (R^2 - u^2)/4  on [0, R]
bps = sorted(set([Fr(0), R] + rad + be + [b - h for b in be]))
def gpoly(u):
    """coefficients (c0, c1, c2) of g on the piece containing u (u strictly inside a piece)."""
    c0 = -D*R*R/4; c1 = Fr(0); c2 = D/4
    for r, w in zip(rad, wt):
        if u < r: c0 += w/(2*r)
    for b, a in zip(be, ac):
        if u < b - h: c0 += a
        elif u < b: c0 += a*b/h; c1 -= a/h
    return c0, c1, c2
M = Fr(0)
# sweep pieces incrementally (avoid O(pieces * terms))
events = {}
for r, w in zip(rad, wt): events.setdefault(r, [0, 0])[0] -= w/(2*r)       # shell const drops at u = r
for b, a in zip(be, ac):
    events.setdefault(b - h, [0, 0]); events[b - h][0] += -a + a*b/h; events[b - h][1] -= a/h
    events.setdefault(b, [0, 0]); events[b][0] -= a*b/h; events[b][1] += a/h
c0 = -D*R*R/4 + sum(w/(2*r) for r, w in zip(rad, wt)) + sum(ac); c1 = Fr(0); c2 = D/4
for u0, u1 in zip(bps[:-1], bps[1:]):
    if u0 in events: c0 += events[u0][0]; c1 += events[u0][1]
    if u1 <= u0: continue
    vals = [abs(c0 + c1*u0 + c2*u0*u0), abs(c0 + c1*u1 + c2*u1*u1)]
    if c2 != 0:
        uv = -c1/(2*c2)
        if u0 < uv < u1: vals.append(abs(c0 + c1*uv + c2*uv*uv))
    M += 2*max(vals)*(u1**3 - u0**3)/3
# spot-check the sweep against the direct formula on a few pieces
for i in range(0, len(bps) - 1, max(1, (len(bps) - 1)//7)):
    u = (bps[i] + bps[i+1])/2
    cc = [-D*R*R/4 + sum(w/(2*r) for r, w in zip(rad, wt)) + sum(ac), Fr(0)]
    for t in sorted(events):
        if t <= bps[i]: cc[0] += events[t][0]; cc[1] += events[t][1]
    assert tuple(cc) == gpoly(u)[:2], 'sweep mismatch'

# ---- tail: |G(k)| <= S1/k + S2/k^2 + D(1 + kR)/k^3 ------------------------------------------------
S1 = sum(w/r for r, w in zip(rad, wt)); S2 = 4*sum(ac)/h
def tail(k): return S1/k + S2/k**2 + D*(1 + k*R)/k**3
K = 1
while lam*tail(Fr(K)) >= Fr(999, 1000): K *= 2
lo, hi = K//2 if K > 1 else 1, K
while hi - lo > 1:
    mid = (lo + hi)//2
    if lam*tail(Fr(mid)) < Fr(999, 1000): hi = mid
    else: lo = mid
K = hi

# ---- k near 0: G even, G(k) >= G(0) - M k^2/2 --------------------------------------------------
k0 = Fr(1, 2**10)
while F0 > 0 and 1 + lam*(G0 - M*k0*k0/2) <= F0/2: k0 /= 2

A_R, A_D, A_lam = arb(R.numerator)/R.denominator, arb(D.numerator)/D.denominator, None
def A(x): return arb(x.numerator)/arb(x.denominator)
CW = [(A(r), A(w)) for r, w in zip(rad, wt)]
CR = [(A(p), A(a)) for p, a in zip(pj, ac) if a != 0]
AH = A(h); AQ = AH/2; AD = A(D); AR = A(R)

def GdG(k):
    """G(k), G'(k) as Arb balls for an Arb k > 0."""
    g = arb(0); dg = arb(0)
    k2 = k*k
    for r, w in CW:
        x = k*r; s, co = x.sin_cos()
        g += w*s/x; dg += w*(x*co - s)/(k2*r)
    sq, cq = (k*AQ).sin_cos()
    gr = arb(0); dgr = arb(0)
    for p, a in CR:
        sp, cp = (k*p).sin_cos()
        gr += a*sp; dgr += a*p*cp
    # ramps: 4 sq/(h k^2) * sum a sin(kp);  derivative uses d/dk[sin(kp) sin(kq)]
    g += 4*sq*gr/(AH*k2)
    dg += 4*(sq*dgr + AQ*cq*gr)/(AH*k2) - 8*sq*gr/(AH*k2*k)
    x = k*AR; s, co = x.sin_cos()
    B = (s - x*co)/(k2*k)
    g -= AD*B; dg -= AD*(AR*AR*s/k2 - 3*B/k)
    return g, dg

LAM = A(lam); MM = A(M)
def check(seg):
    a, b, w0 = seg
    stack = []
    n = int(math.ceil((b - a)/w0))
    for i in range(n): stack.append((a + i*(b - a)/n, a + (i + 1)*(b - a)/n, 0))
    cells = 0; worst = None; maxd = 0
    while stack:
        u, v, d = stack.pop()
        m = (u + v)/2; dl = (v - u)/2
        g, dg = GdG(A(m))
        low = 1 + LAM*(g - abs(dg)*A(dl) - MM*A(dl)*A(dl)/2)
        if low > 0:
            cells += 1; maxd = max(maxd, d)
            lv = float(low.mid()) - float(low.rad())
            if worst is None or lv < worst[0]: worst = (lv, float(m))
        else:
            if d > 40: return dict(ok=False, at=float(m), cells=cells)
            stack.append((m, v, d + 1)); stack.append((u, m, d + 1))
    return dict(ok=True, cells=cells, worst=worst, maxd=maxd)

if __name__ == '__main__':
    t0 = time.time()
    print(f'shells {len(rad)} ramps {sum(1 for a in ac if a)} h {h} R {R} D {float(D):.9f} lam {lam} = {float(lam):.12f}')
    print(f'G(0) = {float(G0):.12f}  F(0) = {float(F0):.6e}')
    if F0 <= 0: print('NOT VALID: F(0) <= 0'); sys.exit(1)
    print(f'|G\'\'| <= M = {float(M):.6f};  [0, {k0}] by Taylor at 0;  tail bound: lam*|G| < 0.999 for k >= K = {K}')
    # segments: denser where the function oscillates; cell width ~ sqrt(1/M)
    w0 = Fr(1, 2**max(0, int(math.log2(math.sqrt(float(M))/0.5))))
    nseg = max(1, args.procs*16)
    edges = [k0 + (Fr(K) - k0)*i/nseg for i in range(nseg + 1)]
    segs = [(edges[i], edges[i+1], w0) for i in range(nseg)]
    if args.procs > 1:
        with Pool(args.procs) as pool: res = pool.map(check, segs, chunksize=1)
    else: res = list(map(check, segs))
    bad = [r for r in res if not r['ok']]
    if bad: print(f'NOT VALID: cannot prove F > 0 near k = {bad[0]["at"]:.9f}'); sys.exit(1)
    cells = sum(r['cells'] for r in res); worst = min(r['worst'] for r in res); maxd = max(r['maxd'] for r in res)
    print(f'F > 0 proved on [{k0}, {K}] with {cells} cells (max depth {maxd}); smallest cell lower bound {worst[0]:.3e} near k = {worst[1]:.6f}  ({time.time()-t0:.0f}s)')
    def An(n):
        s = sum(w*r**(-n) for r, w in zip(rad, wt))
        s += sum(a*Fr(2)/h*(b**(2 - n) - (b - h)**(2 - n))/(2 - n) for b, a in zip(be, ac))
        return s + D*R**(3 - n)/(n - 3)
    A6, A12 = An(6), An(12)
    E0 = lam*(A12 - 2*A6)/2; E1 = -lam*A6*A6/(2*A12)
    def up(x, d=12):   # decimal string of x rounded toward +infinity
        q = 10**d; n = math.ceil(x*q)
        return ('-' if n < 0 else '') + f'{abs(n)//q}.{abs(n) % q:0{d}d}'
    print(f'A6 = {float(A6):.15f}  A12 = {float(A12):.15f}  c^6 = A12/A6 = {float(A12/A6):.12f}')
    print(f'VALID: L <= {up(E0)} (radii unchanged)')
    print(f'VALID: L <= {up(E1)} (radii scaled by c)')
