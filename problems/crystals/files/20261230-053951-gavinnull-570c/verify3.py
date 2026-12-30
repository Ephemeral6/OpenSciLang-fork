"""Rigorous check of a two-point dual certificate with damped oscillatory tails (exact fractions + Arb balls).

V(r) = r^-12 - 2 r^-6 in R^3.  Certificate (JSON, exact fraction strings):
  R, D, lam, radii/weights (shells), h, ramp_ends/ramp_coef (ramps), tail_q/tail_eps/tail_phase/tail_coef (tails).
Radial measure of the off-origin part (before the factor lam):
  sigma = sum w_i delta_{r_i} + sum a_j (2r/h) 1_[b_j-h, b_j] dr + D r^2 1_{r>R} dr
          + sum c_m r exp(-eps_m (r-R)) sin(q_m r + 2 pi j_m/3) 1_{r>R} dr.
Proved here:
  (P) sigma >= 0:  all w, a, c, D >= 0 and sum c_m <= D R  (then D r^2 + tails >= r (D R - sum c) >= 0 for r >= R);
  (F) F(k) = 1 + lam G(k) > 0 for all k >= 0, G(k) = int sinc(k r) d(sigma - D r^2 dr on all r > 0)
      = shells + ramps - D (sin kR - kR cos kR)/k^3 + sum c_m T_m(k);
  then for every continuous positive-definite H with H(x) <= V(|x|) (x != 0):  -H(0)/2 <= lam (A12 - 2 A6)/2,
  A_n = int r^-n d sigma, and with distances scaled by c (c^6 = A12/A6):  -H(0)/2 <= -lam A6^2/(2 A12).
Curvature: G(k) = int_0^inf g(u) cos(k u) du, g(u) = int_{r>u} (radial density)/r dr, so |G''| <= int u^2 |g(u)| du.
usage: python verify3.py cert.json [--procs P] [--lam p/q] [--scale p/q]   (--scale multiplies all w, a, c: control)
"""
import argparse, json, math, sys, time
from fractions import Fraction as Fr
from multiprocessing import Pool
import flint
from flint import arb, acb

ap = argparse.ArgumentParser()
ap.add_argument('cert'); ap.add_argument('--procs', type=int, default=1)
ap.add_argument('--lam'); ap.add_argument('--scale')
args = ap.parse_args()
flint.ctx.prec = 128
c = json.load(open(args.cert))
R = Fr(c['R']); D = Fr(c['D']); lam = Fr(args.lam or c['lam'])
rad = [Fr(x) for x in c.get('radii', [])]; wt = [Fr(x) for x in c.get('weights', [])]
h = Fr(c['h']); be = [Fr(x) for x in c.get('ramp_ends', [])]; ac = [Fr(x) for x in c.get('ramp_coef', [])]
tq = [Fr(x) for x in c.get('tail_q', [])]; te = [Fr(x) for x in c.get('tail_eps', [])]
tj = [int(x) for x in c.get('tail_phase', [])]; tc = [Fr(x) for x in c.get('tail_coef', [])]
if args.scale:
    s = Fr(args.scale); wt = [w*s for w in wt]; ac = [a*s for a in ac]; tc = [x*s for x in tc]
assert len(rad) == len(wt) and len(be) == len(ac) and len(tq) == len(te) == len(tj) == len(tc)
assert lam > 0 and D >= 0 and h > 0 and R > 0
assert all(w >= 0 for w in wt) and all(0 < r for r in rad)
assert all(a >= 0 for a in ac) and all(0 < b - h for b in be) and all(b <= R for b in be)
assert all(x >= 0 for x in tc) and all(q > 0 for q in tq) and all(e > 0 for e in te) and all(j in (0, 1, 2) for j in tj)
def A(x): return arb(x.numerator)/arb(x.denominator)
PI = arb.pi()
AR = A(R); AD = A(D); AH = A(h); AQ = AH/2; LAM = A(lam)
TL = [(A(q), A(e), 2*PI*j/3, A(x)) for q, e, j, x in zip(tq, te, tj, tc) if x != 0]
I = acb(0, 1)

# (P) positivity of the radial measure outside R: D r^2 + sum c r e^{-e(r-R)} sin(qr+ph) >= 0 for r >= R, i.e.
#     f(r) = D + sum c e^{-e(r-R)} sin(qr+ph)/r >= 0.  Either sum c <= D R, or: f > 0 on boxes of [R, Rf]
#     (|f'| <= sum c (q + e + 1/r0)/r0 on [r0, r1]) and sum c e^{-e_min (Rf-R)} <= D Rf (then f > 0 beyond Rf).
ST = sum(tc)
def pos_box(seg):
    r0, r1 = seg; cnt = 0; stack = [(r0, r1)]
    while stack:
        u, v = stack.pop(); m = (u + v)/2; am = A(m)
        f = AD + sum((x*(-e*(am - AR)).exp()*(q*am + ph).sin() for q, e, ph, x in TL), arb(0))/am
        L = sum((x*(q + e + 1/A(u))/A(u) for q, e, ph, x in TL), arb(0))
        if f - L*A(v - u)/2 > 0: cnt += 1
        else:
            if v - u < Fr(1, 10**7): return dict(ok=False, at=float(m))
            stack += [(u, m), (m, v)]
    return dict(ok=True, boxes=cnt)
def positivity(procs):
    if ST <= D*R: return f'sum c = {float(ST):.6f} <= D R = {float(D*R):.6f}'
    emin = min(te); Rf = R
    while not (A(ST)*(-A(emin)*A(Rf - R)).exp() < A(D*Rf)): Rf += 1
    nb = int((Rf - R)*200); segs = [(R + (Rf - R)*i/nb, R + (Rf - R)*(i + 1)/nb) for i in range(nb)]
    if procs > 1:
        with Pool(procs) as pool: res = pool.map(pos_box, segs, chunksize=4)
    else: res = list(map(pos_box, segs))
    bad = [r for r in res if not r['ok']]
    assert not bad, f'radial measure may be negative near r = {bad[0]["at"]}'
    return f'sum c = {float(ST):.3f} > D R; f > 0 proved on [R, {Rf}] with {sum(r["boxes"] for r in res)} boxes, sum c e^(-eps_min (Rf-R)) < D Rf beyond'

# ---- G(0) -----------------------------------------------------------------------------------------
G0r = sum(wt) + sum(a*(b*b - (b - h)**2)/h for a, b in zip(ac, be)) - D*R**3/3      # exact rational part
G0t = arb(0)
for q, e, ph, x in TL:     # int_R^inf r e^{-e(r-R)} sin(q r + ph) dr = Im[e^{i(qR+ph)} (R/s + 1/s^2)], s = e - i q
    s = acb(e, -q); G0t += x*(acb((q*AR + ph)/PI).exp_pi_i()*(AR/s + 1/(s*s))).imag
F0 = 1 + LAM*(A(G0r) + G0t)

# ---- curvature bound M >= sup |G''| --------------------------------------------------------------
# rational part of g on [0, R]: shells w/r 1[u<r], ramps (2a/h) clamp(b-u, 0, h), ball -D (R^2 - u^2)/2
events = {}
for r, w in zip(rad, wt):
    assert r <= R
    events.setdefault(r, [Fr(0), Fr(0)])[0] -= w/r
for b, a in zip(be, ac):
    e0 = events.setdefault(b - h, [Fr(0), Fr(0)]); e0[0] += -2*a + 2*a*b/h; e0[1] -= 2*a/h
    e1 = events.setdefault(b, [Fr(0), Fr(0)]); e1[0] -= 2*a*b/h; e1[1] += 2*a/h
bps = sorted(set([Fr(0), R] + list(events)))
c0 = -D*R*R/2 + sum(w/r for r, w in zip(rad, wt)) + 2*sum(ac); c1 = Fr(0); c2 = D/2
Mr = Fr(0)
def gdirect(u):
    v = -D*(R*R - u*u)/2 + sum(w/r for r, w in zip(rad, wt) if u < r)
    for b, a in zip(be, ac):
        v += 2*a if u < b - h else (2*a*(b - u)/h if u < b else 0)
    return v
for i, (u0, u1) in enumerate(zip(bps[:-1], bps[1:])):
    if u0 in events: c0 += events[u0][0]; c1 += events[u0][1]
    vals = [abs(c0 + c1*u0 + c2*u0*u0), abs(c0 + c1*u1 + c2*u1*u1)]
    uv = -c1/(2*c2) if c2 else None
    if uv is not None and u0 < uv < u1: vals.append(abs(c0 + c1*uv + c2*uv*uv))
    Mr += max(vals)*(u1**3 - u0**3)/3
    if i % max(1, len(bps)//9) == 0:
        um = (u0 + u1)/2; assert c0 + c1*um + c2*um*um == gdirect(um), 'sweep mismatch'
CT = arb(0)          # tails add the constant CT to g on [0, R]
MT = arb(0)          # and |g| <= sum c e^{-e(u-R)}/|s| on u > R
for q, e, ph, x in TL:
    s = acb(e, -q); CT += x*(acb((q*AR + ph)/PI).exp_pi_i()/s).imag
    MT += x*(AR*AR/e + 2*AR/(e*e) + 2/(e*e*e))/abs(s)
M = A(Mr) + abs(CT)*AR**3/3 + MT
Mu = Fr(math.ceil(float(M.mid()) + float(M.rad())) + 1)
assert A(Mu) > M

# ---- large k: |G| <= S1/k + S2/k^2 + D(1+kR)/k^3 + ST/(k(k-qmax)) for k > qmax ------------------------
S1 = sum(w/r for r, w in zip(rad, wt)); S2 = 4*sum(ac)/h; qmax = max(tq) if tq else Fr(0)
def tailb(k): return S1/k + S2/k**2 + D*(1 + k*R)/k**3 + (ST/(k*(k - qmax)) if ST else 0)
K = int(2*qmax) + 2
while lam*tailb(Fr(K)) >= Fr(999, 1000): K *= 2
lo, hi = max(int(2*qmax) + 2, K//2), K
while hi - lo > 1:
    mid = (lo + hi)//2
    if lam*tailb(Fr(mid)) < Fr(999, 1000): hi = mid
    else: lo = mid
K = hi    # every term of tailb decreases in k on [K, inf), so F >= 1/1000 there

# ---- k near 0: G even, G(k) >= G(0) - M k^2/2 ----------------------------------------------------
k0 = Fr(1, 2**10)
while 1 + LAM*(A(G0r) + G0t - A(Mu)*A(k0)**2/2) <= F0/2: k0 /= 2

CW = [(A(r), A(w)) for r, w in zip(rad, wt) if w != 0]
CR = [(A(b - h/2), A(a)) for b, a in zip(be, ac) if a != 0]

def GdG(k):
    """G(k), G'(k) as Arb balls, k > 0 an Arb ball."""
    g = arb(0); dg = arb(0); k2 = k*k
    for r, w in CW:
        x = k*r; sn, cs = x.sin_cos()
        g += w*sn/x; dg += w*(x*cs - sn)/(k2*r)
    sq, cq = (k*AQ).sin_cos(); gr = arb(0); dgr = arb(0)
    for p, a in CR:
        sp, cp = (k*p).sin_cos(); gr += a*sp; dgr += a*p*cp
    g += 4*sq*gr/(AH*k2)
    dg += 4*(sq*dgr + AQ*cq*gr)/(AH*k2) - 8*sq*gr/(AH*k2*k)
    x = k*AR; sn, cs = x.sin_cos(); B = (sn - x*cs)/(k2*k)
    g -= AD*B; dg -= AD*(AR*AR*sn/k2 - 3*B/k)
    tg = arb(0); tdg = arb(0)
    for q, e, ph, xc in TL:
        # T = (1/2k) Re[P(k-q, -ph) - P(k+q, ph)],  P(w, psi) = e^{i(wR+psi)}/(e - i w)
        w1 = k - q; w2 = k + q
        s1 = acb(e, -w1); s2 = acb(e, -w2)
        z1 = acb((w1*AR - ph)/PI).exp_pi_i(); z2 = acb((w2*AR + ph)/PI).exp_pi_i()
        P = z1/s1 - z2/s2
        dP = z1*(I*AR/s1 + I/(s1*s1)) - z2*(I*AR/s2 + I/(s2*s2))
        tg += xc*P.real; tdg += xc*dP.real
    T = tg/(2*k); g += T; dg += -T/k + tdg/(2*k)
    return g, dg

MM = A(Mu)
TLF = [(q, e, x) for q, e, x in zip(tq, te, tc) if x != 0]
def seg_M(a, b):
    """upper bound for |G''| on [a, b].  For a >= 1 the tail part uses T = Q/(2k), T'' = Q''/(2k) - Q'/k^2 + Q/k^3,
    |P| <= 1/p, |P'| <= R/p + 1/p^2, |P''| <= R^2/p + 2R/p^2 + 2/p^3 with p = |e - i w| >= sqrt(e^2 + dist(w, 0)^2)."""
    if a < 1: return MM
    Aa = A(a); Mt = arb(0)
    for q, e, x in TLF:
        d1 = max(Fr(0), q - b, a - q); Ae = A(e)
        p1 = (Ae*Ae + A(d1)**2).sqrt(); p2 = (Ae*Ae + A(a + q)**2).sqrt()
        Q0 = 1/p1 + 1/p2; Q1 = AR/p1 + 1/p1**2 + AR/p2 + 1/p2**2
        Q2 = AR*AR/p1 + 2*AR/p1**2 + 2/p1**3 + AR*AR/p2 + 2*AR/p2**2 + 2/p2**3
        Mt += A(x)*(Q2/(2*Aa) + Q1/Aa**2 + Q0/Aa**3)
    Mtail = abs(CT)*AR**3/3 + MT
    return A(Mr) + (Mt if Mt < Mtail else Mtail)
def check(seg):
    a, b, _ = seg
    MS = seg_M(a, b); ms = float(MS.mid()) + float(MS.rad())
    w0 = Fr(1, 2**max(0, int(math.log2(math.sqrt(ms)/0.5))))
    n = int(math.ceil((b - a)/w0)); stack = [(a + i*(b - a)/n, a + (i + 1)*(b - a)/n, 0) for i in range(n)]
    MM = MS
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

def ipb(n, q, e, ph, J=14):
    """Arb enclosure of int_R^inf r^(1-n) e^{-e(r-R)} sin(q r + ph) dr (integration by parts, J terms)."""
    p = n - 1; z = acb(-e, q); S = acb(0); fac = arb(1)
    for j in range(J):
        S += fac*AR**(-p - j)/z**(j + 1); fac *= (p + j)
    rem = (fac/(p + J - 1))*AR**(-p - J + 1)/abs(z)**J      # (p)_{J-1} R^{-p-J+1}/|z|^J
    val = -(acb((q*AR + ph)/PI).exp_pi_i()*S).imag
    return val + arb(0, 1)*rem if True else val

def ceil_dec(x, d=12):
    """decimal string >= every point of the Arb ball x."""
    v = float(x.mid()) + float(x.rad()); q = 10**d; n = math.ceil(v*q + 1)
    return ('-' if n < 0 else '') + f'{abs(n)//q}.{abs(n) % q:0{d}d}'

if __name__ == '__main__':
    t0 = time.time()
    print(f'R {R} D {float(D):.9f} lam {lam} = {float(lam):.12f}; shells {len(CW)} ramps {len(CR)} tails {len(TL)}')
    print('(P) radial measure >= 0:', positivity(args.procs), f'({time.time()-t0:.0f}s)')
    print(f'F(0) = {F0.str(10)};  |G\'\'| <= M = {float(Mu):.1f} (shell/ramp/ball {float(Mr):.1f}, tail const {float(abs(CT)):.3e}, tail far {float(MT.mid()):.1f})')
    print(f'[0, {k0}] by Taylor at 0;  for k >= K = {K}: lam |G| < 0.999')
    assert F0 > 0, 'F(0) <= 0'
    w0 = None
    nseg = max(args.procs*24, int(4*(K - k0)) + 1)     # segments of width <= 1/4 (each with its own curvature bound)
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
        s += D*R**(3 - n)/(n - 3)
        t = arb(0)
        for q, e, ph, x in TL: t += x*ipb(n, q, e, ph)
        return A(s) + t, t
    (A6, t6), (A12, t12) = An(6), An(12)
    E0 = LAM*(A12 - 2*A6)/2; E1 = -LAM*A6*A6/(2*A12)
    print(f'A6 = {A6.str(16)}  A12 = {A12.str(16)}  (tail parts {t6.str(6)}, {t12.str(6)})')
    print(f'VALID: L <= {ceil_dec(E0)} (radii unchanged)')
    print(f'VALID: L <= {ceil_dec(E1)} (radii scaled by c)')
    # F >= eta on [0, inf) with eta = min(smallest cell bound, F(0)/2, 1/1000); then lam -> lam/(1 - eta) is allowed
    eta = min(Fr(worst[0]).limit_denominator(10**15)*Fr(999, 1000), Fr(1, 1000))
    eta = min(eta, Fr(float(F0.mid()) - float(F0.rad()))/2)
    if eta > 0:
        lam2 = A(lam/(1 - eta))
        print(f'F >= eta = {float(eta):.3e} on [0, inf): with lam/(1-eta), L <= {ceil_dec(-lam2*A6*A6/(2*A12))} (radii scaled by c)')
