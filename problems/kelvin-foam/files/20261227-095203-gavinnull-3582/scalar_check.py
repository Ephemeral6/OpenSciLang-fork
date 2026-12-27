"""Independent check of the scalar implication (11) of kelvin-contact-bound
(regime u <= 6), written from the inequalities (13)-(22) as re-derived by the
verifier; coordinates (u, r, d) with r <= d <= 1, worst case v = 1.
Phase 1: float bisection with conservative endpoint choice.
Phase 2: every leaf is re-checked with mpmath interval arithmetic (outward
rounding), so phase-2 acceptance is rigorous given the monotonicity lemmas.
In phase 2 every decision compares mpf interval endpoints directly (no
conversion to float), and float box ends are converted exactly.
usage: python scalar_check.py Z NPROC"""
import sys, math
from multiprocessing import Pool
from mpmath import iv, mpf
iv.dps = 30

Z = float(sys.argv[1]) if len(sys.argv) > 1 else 5.1326
t = 1/46; q = 1.43; k = 0.9; lam = 0.46; mu = 0.91
C = 0.0747513; Dd = 0.0012976; d0 = 0.44

class FloatOps:
    sqrt = staticmethod(math.sqrt); pi = math.pi
    @staticmethod
    def c(x): return float(x)
    @staticmethod
    def lo(x): return x
    @staticmethod
    def hi(x): return x
    @staticmethod
    def cbrt(x): return x ** (1/3)

class IvOps:
    pi = iv.pi
    @staticmethod
    def c(x): return iv.mpf(x) if isinstance(x, (float, int, str)) else x
    @staticmethod
    def sqrt(x): return iv.sqrt(x)
    @staticmethod
    def lo(x): return iv.mpf(x.a)
    @staticmethod
    def hi(x): return iv.mpf(x.b)
    @staticmethod
    def cbrt(x): return iv.exp(iv.log(x)/3)

def check(box, O):
    """returns reason string if box excluded, else None. All quantities are
    lower/upper bounds chosen by the monotonicity lemmas; with IvOps every
    lower bound is replaced by the interval's lower end (O.lo) etc."""
    u0, u1, r0, r1, dl, dh = box
    c = O.c; lo = O.lo; hi = O.hi; sqrt = O.sqrt
    tt, qq, kk, LL, MM = c(1)/c(46), c('1.43'), c('0.9'), c('0.46'), c('0.91')
    CC, DD, D0, ZZ = c('0.0747513'), c('0.0012976'), c('0.44'), c(repr(Z) if isinstance(Z, float) else Z)
    U0, U1, R0, R1, Dl, Dh = c(u0), c(u1), c(r0), c(r1), c(dl), c(dh)
    if r0 > dh: return 'empty'
    def f(x): return float(x) if O is FloatOps else x.a
    def fh(x): return float(x) if O is FloatOps else x.b
    gam = lo(36*O.pi/U1**3)
    if fh(R1*R1) < f(gam): return 'r<sqrtGamma'
    X0, X1 = U0*tt/3, U1*tt/3
    wm = lo(1 - Dh*X1); wp = hi(1 - c(max(dl, r0))*X0)
    num = hi(1 + 2*kk*R1*X1 + kk*kk*X1*X1 - qq*(1 - ZZ/U0))
    if fh(num) <= 0: return 'numerator<=0'
    Hp = hi(num/(wm*wm))
    phi0 = 1 + 3*CC/(2*D0) + 2*DD/(D0*D0)
    beta = CC/(2*D0**3) + DD/D0**4
    fseam = 1 + CC/D0 + DD/(D0*D0)
    if fh(Hp) <= 1: return 'H<=1'
    if fh(Hp) >= f(phi0): return None
    # Y = lower bound of phi^{-1}(Hp)
    if f(Hp) >= fh(fseam):
        Y = lo((phi0 - Hp)/beta)
    elif fh(Hp) < f(fseam):
        y = (CC + sqrt(CC*CC + 4*(Hp - 1)*DD))/(2*(Hp - 1))
        Y = lo(y*y)
    else:
        return None
    if f(Y) <= 0: return None
    mm = lo(sqrt(Y/(U1*wp*wp)))
    if f(mm) >= 1: return 'm>=1'
    # inner parallel body
    Tn = 1 - 3*X1 + 3*R0*X1**2 - R0**2*X1**3
    taum = lo(Tn/(1 - c(max(dl, r0))*X1)**3)
    g = lo(gam*taum*taum)
    if f(g) > 1: return 'Gamma_t>1'
    rho = hi((1 - R0*X1)/(1 - Dh*X1))
    br = R0 - sqrt(hi(R1*R1 - gam)*(rho*rho - 1)) if f(rho) > 1 else R0
    if f(br) <= 0: return None
    L0 = lo(taum*br)
    if f(L0) > 1: return 'r_t>1'
    fp = hi(1 - LL*mm)
    Wl = lo(1 - 3*LL*LL/4 + LL**3*mm/4)
    Wml = lo(1 - 3*(MM*LL)**2/4 + (MM*LL)**3*mm/4)
    if fh(fp**3) < f(g*Wl): return 'capvolume'
    if O is FloatOps: Wp = min(1.0, fp**3/g)
    else: Wp = iv.mpf(min(mpf(1), (fp**3/g).b))
    al = lo((O.cbrt(Wp*Wp*Wml) - MM*Wp)/(1 - MM))
    if f(al) > 1: return 'alpha>1'
    if f(al) <= 0: return None
    if f(3*al*L0*L0 - g*(1 + 2*al)) < 0: return None
    if f(L0*L0 - g) < 0: return None
    lhs = lo(L0*sqrt((1 + 2*al)/3) - sqrt(hi((L0*L0 - g)*(1 - al)/3)))
    inner = hi(fp*fp - sqrt(lo(g*Wl*fp)))
    if f(inner) < 0: inner = c(0)
    rhs = hi(fp + sqrt(hi((1 - L0)*inner)))
    if f(lhs) > fh(rhs): return 'mixedvolume'
    return None

MAXD = int(sys.argv[3]) if len(sys.argv) > 3 else 40
def solve(root, maxdepth=None):
    maxdepth = maxdepth or MAXD
    stack = [(root, 0)]; leaves = []; bad = []
    while stack:
        b, dep = stack.pop()
        why = check(b, FloatOps)
        if why:
            leaves.append((b, why)); continue
        if dep >= maxdepth:
            bad.append(b); continue
        u0, u1, r0, r1, dl, dh = b
        wts = [5*(u1-u0), r1-r0, 0.4*(dh-dl)]
        i = wts.index(max(wts))
        if i == 0:
            m = (u0+u1)/2; kids = [(u0, m, r0, r1, dl, dh), (m, u1, r0, r1, dl, dh)]
        elif i == 1:
            m = (r0+r1)/2; kids = [(u0, u1, r0, m, dl, dh), (u0, u1, m, r1, dl, dh)]
        else:
            m = (dl+dh)/2; kids = [(u0, u1, r0, r1, dl, m), (u0, u1, r0, r1, m, dh)]
        for kb in kids: stack.append((kb, dep+1))
    return leaves, bad

def ivcheck(leaf):
    b, why = leaf
    w2 = check(b, IvOps)
    return (b, why, w2)

if __name__ == '__main__':
    nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    umin = 4.83  # < (36 pi)^(1/3) = 4.8360
    assert umin**3 < 36*math.pi
    # split u-range into strips for parallelism (bisection points dyadic)
    N = 64
    roots = [(umin + (6-umin)*i/N, umin + (6-umin)*(i+1)/N, 0.72, 1.0, 0.72, 1.0) for i in range(N)]
    assert 0.72**2 < 36*math.pi/216
    with Pool(nproc) as pool:
        res = pool.map(solve, roots)
    leaves = [l for r in res for l in r[0]]; bad = [b for r in res for b in r[1]]
    from collections import Counter
    print('Z =', Z, 'float leaves', len(leaves), 'undecided', len(bad))
    print(Counter(w for _, w in leaves))
    vol = sum((b[1]-b[0])*(b[3]-b[2])*(b[5]-b[4]) for b in [l[0] for l in leaves] + bad)
    print('volume covered / root volume', vol / ((6-umin)*0.28*0.28))
    if bad:
        print('first undecided boxes:', bad[:3]); print('undecided u-range', min(b[0] for b in bad), max(b[1] for b in bad), 'r-range', min(b[2] for b in bad), max(b[3] for b in bad), 'd-range', min(b[4] for b in bad), max(b[5] for b in bad)); sys.exit()
    with Pool(nproc) as pool:
        chk = pool.map(ivcheck, leaves, chunksize=500)
    fails = [c for c in chk if not c[2]]
    print('interval re-check: passed', len(chk)-len(fails), 'failed', len(fails))
    print(Counter(c[2] for c in chk))
    if fails: print('examples', fails[:3])
