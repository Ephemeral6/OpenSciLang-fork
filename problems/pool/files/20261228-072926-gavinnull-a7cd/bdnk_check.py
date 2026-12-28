"""Independent check: Hoult & Kovtun, JHEP06(2020)067 (arXiv:2004.04102v2).
Compare the large-k criterion (3.16)+(3.17) (applied to the quadratic (3.14)
under the conformal relations (2.7)) with the reduced form (3.25).
Exact rational arithmetic (fractions.Fraction); symbolic parts with sympy.
Usage: python -I bdnk_check.py [N] [seed]
"""
import sys, random
from fractions import Fraction as F
import sympy as sp

# ---------- Part A: derive the large-k sound-channel quadratic from scratch ----------
# Uncharged fluid at rest, longitudinal perturbations tau=dT/T, v ~ exp(-i w t + i k x),
# constitutive relations (2.2a-d) with theta2=theta1; keep O(k^2) terms (w = c k).
e1, e2, p1, p2, th, eta, d, c2 = sp.symbols('e1 e2 p1 p2 th eta d c2')
g = 2*(d - 1)*eta/d                       # sigma^{xx} = 2(d-1)/d d_x v
w, k = sp.symbols('w k')
dt, dx = -sp.I*w, sp.I*k
# Eq1: d_t T^00 + d_x T^0x ; Eq2: d_t T^0x + d_x T^xx  (top-derivative parts only)
M = sp.Matrix([[dt*e1*dt + dx*th*dx, dt*e2*dx + dx*th*dt],
               [dt*th*dx + dx*p1*dt, dt*th*dt + dx*(p2 - g)*dx]])
det = sp.expand(M.det().subs(w, sp.sqrt(c2)*k) / k**4)
paper314 = e1*th*c2**2 - c2*(th*p1 + e2*(th + p1) + e1*(g - p2)) - th*(g - p2)
print("A. derived det - (3.14) =", sp.simplify(det - paper314))

# ---------- Part B: symbolic reduction under conformal relations (2.7) ----------
conf = {e1: d**2*p2, e2: d*p2, p1: d*p2}     # eps_i = d pi_i, pi_1 = d pi_2
a = sp.expand((e1*th).subs(conf))
b = sp.expand((-th*p1 - e2*(th + p1) - e1*(g - p2)).subs(conf))
c = sp.expand((th*(p2 - g)).subs(conf))
cond2 = 1 - 2*d*eta/((d - 1)*th) - 2*eta/(d*(d - 1)*p2)   # second inequality of (3.25)
print("B. a =", sp.factor(a), "; b =", sp.factor(b), "; c =", sp.factor(c))
print("B. a+b+c - th*p2*(d-1)^2*cond2 =", sp.simplify(a + b + c - th*p2*(d - 1)**2*cond2))
print("B. b^2-4ac =", sp.factor(b**2 - 4*a*c))
print("B. a-c =", sp.factor(a - c))

# ---------- Part C: exact rational random tests ----------
def crit316(d, p2, th, eta):
    g = F(2*(d - 1), d)*eta
    a = d*d*p2*th
    b = -th*(d*p2) - (d*p2)*(th + d*p2) - (d*d*p2)*(g - p2)
    c = th*(p2 - g)
    if not a > 0:
        return False                     # (3.16) presupposes a > 0
    return b*b - 4*a*c > 0 and b < 0 and 0 < c < a and a + b + c > 0

def crit325(d, p2, th, eta):
    return p2 > F(2*d - 2, d)*eta and 1 - F(2*d, d - 1)*eta/th - F(2, d*(d - 1))*eta/p2 > 0

def crit325_wrong(d, p2, th, eta):        # sensitivity control: coefficient 2d/(d-1) -> 2(d-1)/d
    return p2 > F(2*d - 2, d)*eta and 1 - F(2*d - 2, d)*eta/th - F(2, d*(d - 1))*eta/p2 > 0

def rpos(rng):
    den = rng.choice([1, 2, 3, 7, 10, 97, 1000, 10**6 + 3])
    return F(rng.randint(1, 50*den), den)

def run(N, seed, sampler, f1, f2):
    rng = random.Random(seed)
    mism, ntrue, ex = 0, 0, None
    for _ in range(N):
        d, p2, th, eta = sampler(rng)
        r1, r2 = f1(d, p2, th, eta), f2(d, p2, th, eta)
        ntrue += r1
        if r1 != r2:
            mism += 1
            ex = ex or (d, p2, th, eta, r1, r2)
    return mism, ntrue, ex

def s_main(rng):                         # domain: d>=2, eta>0, theta1>0, pi2>0
    d = rng.randint(2, 6)
    eta = rpos(rng)
    g = F(2*(d - 1), d)*eta
    p2 = g*F(rng.randint(1, 4000), 1000) if rng.random() < 0.5 else rpos(rng)
    th = eta*F(rng.randint(1, 20000), 1000) if rng.random() < 0.5 else rpos(rng)
    return d, p2, th, eta

def s_boundary(rng):                     # points exactly on a boundary of (3.25)
    d = rng.randint(2, 6); eta = rpos(rng)
    if rng.random() < 0.5:
        p2 = F(2*d - 2, d)*eta; th = rpos(rng)
    else:
        p2 = F(2*d - 2, d)*eta*F(rng.randint(1001, 9000), 1000)
        rest = 1 - F(2, d*(d - 1))*eta/p2       # th solving cond2 = 0
        th = F(2*d, d - 1)*eta/rest
    return d, p2, th, eta

def s_eta0(rng):                         # negative control: eta = 0 (excluded by (3.10))
    d = rng.randint(2, 6); return d, rpos(rng), rpos(rng), F(0)

def s_thneg(rng):                        # negative control: theta1 < 0 (excluded by (3.10))
    d = rng.randint(2, 6); return d, rpos(rng), -rpos(rng), rpos(rng)

def abc(d, p2, th, eta):
    g = F(2*(d - 1), d)*eta
    return d*d*p2*th, -2*d*p2*th - d*d*p2*g, th*(p2 - g)

# ---------- Part D: individual cases (d, eta, theta1, pi2) ----------
for (dd, ee, tt, pp) in [(3, F(1), F(5), F(2)), (3, F(1), F(2), F(2)), (3, F(1), F(5), F(1)),
                         (3, F(1), F(1, 2), F(10)), (3, F(1), F(4), F(4, 3))]:
    A, B, C = abc(dd, pp, tt, ee)
    disc = B*B - 4*A*C
    rts = sorted(sp.N(r, 10) for r in sp.solve(A*c2**2 + B*c2 + C, c2)) if disc >= 0 else None
    print(f"D. d={dd} eta={ee} th={tt} pi2={pp}: a,b,c=({A},{B},{C}) disc={disc} roots={rts} "
          f"(3.16)={crit316(dd, pp, tt, ee)} (3.25)={crit325(dd, pp, tt, ee)} (3.10)={tt > ee > 0}")

N = int(sys.argv[1]) if len(sys.argv) > 1 else 200000
seed = int(sys.argv[2]) if len(sys.argv) > 2 else 20261227
for name, smp, f2, n in [("main  (3.16) vs (3.25)", s_main, crit325, N),
                         ("boundary (3.16) vs (3.25)", s_boundary, crit325, N//10),
                         ("ctrl eta=0", s_eta0, crit325, N//10),
                         ("ctrl theta1<0", s_thneg, crit325, N//10),
                         ("ctrl wrong (3.25) coeff", s_main, crit325_wrong, N)]:
    m, t, ex = run(n, seed, smp, crit316, f2)
    print(f"C. {name}: N={n} mismatches={m} (3.16)-true={t} first_mismatch={ex}")
