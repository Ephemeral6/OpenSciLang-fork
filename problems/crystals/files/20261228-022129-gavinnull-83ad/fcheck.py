# Independent check of a dual measure (JSON with exact fractions): exact mass cap and ceiling,
# and a ball-arithmetic proof that F(k) >= 0 for all k >= 0.
# F(k) = 1 + sum w_i sin(k r_i)/(k r_i) - tau (sin kR - kR cos kR)/k^3.
# Method on each [m-d, m+d]: F(m+t) = F(m) + F'(m) t + (F''(xi)/2) t^2 with F''/2 enclosed by
# evaluating the Taylor series of F (python-flint arb_series) at the ball m +/- d; the quadratic
# minorant is minimised exactly. Usage: python fcheck.py file.json
import sys, json, time
from fractions import Fraction as Fr
from flint import arb, arb_series, ctx

ctx.prec = 128
d = json.load(open(sys.argv[1]))
R, tau, lam, cap, K = (Fr(d[k]) for k in ("R", "tau", "lam", "cap_radius", "K"))
sh = [(Fr(r), Fr(w)) for r, w in d["shells"]]
assert lam == 1 and tau >= 0 and all(r > 0 and w >= 0 for r, w in sh) and 0 < cap < R
mass = sum(w for r, w in sh if r <= cap)
A = lambda n: sum(w / r**n for r, w in sh) + tau * R**(3 - n) / (n - 3)
ceil = (A(12) - 2 * A(6)) / 2
print(f"{sys.argv[1].split('/')[-1]}: shells {len(sh)}  mass(r<={cap}) = {float(mass):.12f} <= K={K}: {mass <= K}")
print(f"ceiling (exact rational) = {float(ceil):.12f}   ({ceil.numerator.bit_length()}-bit numerator)")

def ab(q):
    return arb(q.numerator) / arb(q.denominator)
aR, at = ab(R), ab(tau)
ash = [(ab(r), ab(w)) for r, w in sh]

def series(x):
    """Taylor coefficients c0,c1,c2 of F at x (x may be a ball)."""
    t = arb_series([x, 1], prec=3)
    s = arb_series([1], prec=3)
    for r, w in ash:
        z = t * r
        s += w * z.sin() / z
    y = t * aR
    s -= at * aR**3 * (y.sin() - y * y.cos()) / (y * y * y)
    return s.coeffs() + [arb(0)] * 3

def lower(m, h):
    c0, c1, _ = series(m)[:3]
    try:
        c2 = series(m + arb(0, h))[2]
    except ValueError:  # ball for k^3 touches 0 (only near k0): bisect
        return arb(-1), c0
    L = c2.lower()
    ends = min((c0 - c1 * h + L * h * h).lower(), (c0 + c1 * h + L * h * h).lower())
    if L > 0:
        v = c1 / (2 * L)
        if v.lower() >= -h and v.upper() <= h:
            return (c0 - c1 * c1 / (4 * L)).lower(), c0
    return ends, c0

# [0, k0]: F even, F >= F(0) - M2 k^2/2, M2 = int x_1^2 d|mu| = sum w r^2/3 + tau R^5/15
F0 = 1 + sum(w for r, w in sh) - tau * R**3 / 3
M2 = sum(w * r * r for r, w in sh) / 3 + tau * R**5 / 15
k0 = Fr(1, 512)
ok0 = F0 - M2 * k0 * k0 / 2 > 0
print(f"F(0) = {float(F0):.9f}  M2 = {float(M2):.3f}  [0,{k0}] lower {float(F0 - M2*k0*k0/2):.6f}: {ok0}")
# [400, inf): |sin z/z| <= 1/z, |sin y - y cos y| <= 1 + y, bound increasing in k
KT = Fr(400)
tail = 1 - sum(w / r for r, w in sh) / KT - tau * (1 + KT * R) / KT**3
print(f"tail k>=400: F >= {float(tail):.6f}: {tail > 0}")

t0 = time.time()
stack = [(Fr(1, 512) + Fr(j, 64), Fr(1, 512) + Fr(j + 1, 64)) for j in range(400 * 64)]
stack[-1] = (stack[-1][0], KT)
nodes, worst, worstk, minc0, minc0k, fail = 0, None, None, None, None, None
while stack:
    a, b = stack.pop()
    m, h = (a + b) / 2, (b - a) / 2
    lb, c0 = lower(ab(m), float(h))
    nodes += 1
    c0f = float(c0.mid())
    if minc0 is None or c0f < minc0:
        minc0, minc0k = c0f, float(m)
    if lb > 0:
        lbf = float(lb)
        if worst is None or lbf < worst:
            worst, worstk = lbf, float(m)
    elif c0.upper() < 0:
        fail = float(m); break
    elif h < Fr(1, 2**40):
        fail = float(m); break
    else:
        stack += [(a, m), (m, b)]
ok = ok0 and tail > 0 and mass <= K and fail is None
print(f"[{float(k0)}, 400]: {nodes} intervals, smallest certified lower bound {worst:.4e} near k={worstk:.4f}; "
      f"smallest node value F = {minc0:.4e} near k={minc0k:.4f}; {time.time()-t0:.0f}s")
print("VALID" if ok else f"NOT CERTIFIED (problem near k={fail})", f"ceiling = {float(ceil):.12f}")
