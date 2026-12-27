"""Independent proof for the LJ two-point certificates in OpenSciLang #513.

Python >= 3.9, standard library only. Run from the repository root:
    python -I -B problems/crystals/files/lj-r36-fft-check/verify513.py
No imports from submissions. Exceptions, including failed controls, are fatal.
All proof arithmetic is integer or rational. Only time measurements use floats.
"""
import argparse
import hashlib
import json
import math
import platform
import re
import sys
import time
from dataclasses import dataclass
from fractions import Fraction as Q
from pathlib import Path

MAIN = "20261227-031208-gavinnull-13c8"
REF = "20261226-151906-gavinnull-0b4d"
# SHA-256 after CRLF -> LF, number of shells, ramps, nonzero ramps.
MANIFEST = {
    14: ("2ca91869c6f36396f3cf1b24d9a6f114268869a486f1ecb39cbe8ef0c15f857e", 1, 588, 578),
    20: ("f200ed9760e388b1811b575795d3cd72033d3459ad2a51557843c941a1bebe21", 2, 878, 878),
    24: ("cb4d9a5dbe94a43e5a6c46351bc43e977d7797190620baec93897594a07ed8ea", 2, 1077, 1077),
    28: ("01f266cfe1f8533d90c23dd4684d4ebe34ebf086baf1cba1b4e2321bc88f450b", 161, 1356, 1356),
    36: ("2601a52bde32ddd938658b87d876efef6bd7eb57312ea5e13ab1a0dc8370a89c", 2, 1664, 1664),
}
BITS, N, DEG = 144, 4096, 26
U = 1 << BITS
ZERO, ONE = (0, 0), (U, U)


def need(test, msg):
    if not test:
        raise ValueError(msg)


def fmt(q, digits=12, up=False):
    """Directed rounding including for negative values."""
    q = Q(q) * 10**digits
    n = math.ceil(q) if up else math.floor(q)
    a, b = divmod(abs(n), 10**digits)
    return ("-" if n < 0 else "") + str(a) + "." + str(b).zfill(digits)


def show(x, digits=18):
    return "[" + fmt(Q(x[0], U), digits) + "," + fmt(Q(x[1], U), digits, True) + "]"


def unique(pairs):
    result = dict(pairs)
    need(len(result) == len(pairs), "duplicate key")
    return result


def rational(s):
    need(type(s) is str and re.fullmatch(r"-?(?:0|[1-9][0-9]*)(?:/[1-9][0-9]*)?", s),
         "expected integer or fraction string")
    return Q(s)


@dataclass(frozen=True)
class Data:
    R: int
    h: Q
    D: Q
    lam: Q
    shells: tuple
    ramps: tuple

    def mass(self):
        return (sum(w for r, w in self.shells)
                + sum(a * (2*b - self.h) for b, a in self.ramps))

    def moment(self, n):
        # Integrate 2 a r^(1-n) / h on [b-h,b]. D is defined before scaling.
        return (sum(w / r**n for r, w in self.shells)
                + sum(2*a*((b-self.h)**(2-n) - b**(2-n)) / (self.h*(n-2))
                      for b, a in self.ramps)
                + self.D / ((n-3) * self.R**(n-3)))

    def origin(self, l=Q(1), w=Q(1)):
        return 1 + l*self.lam * (w*self.mass() - self.D*self.R**3/3)

    def merged(self):
        # k^3 G = k^2 sum(w/r sin rk) + k sum(C_x cos xk) - D sin Rk
        C = {Q(self.R): self.R*self.D}
        for b, a in self.ramps:
            for x, sign in ((b-self.h, 1), (b, -1)):
                C[x] = C.get(x, 0) + sign*2*a/self.h
        need(sum(C.values()) == self.R*self.D, "linear coefficient")
        need(1 + self.lam*(sum(w for r, w in self.shells)
                          - sum(c*x*x for x, c in C.items())/2
                          + self.D*self.R**3/6) == self.origin(), "cubic coefficient")
        return C


def decode(raw, R):
    d = json.loads(raw, object_pairs_hook=unique)
    need(type(d) is dict and set(d) == set(
        "R D lam h source license radii weights ramp_ends ramp_coef".split()), "keys")
    need(d["license"] == "CC BY 4.0" and type(d["source"]) is str
         and bool(d["source"].strip()), "provenance")
    h, D, lam = (rational(d[k]) for k in ("h", "D", "lam"))
    need(rational(d["R"]) == R and h == Q(1, 50) and D > 0 and 0 < lam <= 1,
         "scalar domain")

    def pairs(key, values):
        x, y = d[key], d[values]
        need(type(x) is list and type(y) is list and len(x) == len(y) > 0, "length")
        v = tuple((rational(i), rational(j)) for i, j in zip(x, y))
        need(all(0 < r <= R and w >= 0 for r, w in v), "support/weight")
        need(all(a[0] < b[0] for a, b in zip(v, v[1:])), "order")
        return v

    s, a = pairs("radii", "weights"), pairs("ramp_ends", "ramp_coef")
    need(all(b > h and (100*b).denominator == 1 for b, _ in a), "ramp grid")
    need(all(y[0]-x[0] >= h for x, y in zip(a, a[1:])), "overlapping ramps")
    need(all((x*2**40).denominator == 1 for x in [D]+[v for _, v in s+a]), "dyadics")
    if R != 14:
        need(all((b*50).denominator == 1 for b, _ in a)
             and all((r*2000).denominator == 1 for r, _ in s), "input lattice")
    return Data(R, h, D, lam, s, a)


def read_data(root, R):
    path = root / (REF if R == 14 else MAIN) / ("cert-R%d.json" % R)
    raw = path.read_bytes().replace(b"\r\n", b"\n")
    sha = hashlib.sha256(raw).hexdigest()
    v = decode(raw, R)
    nz = sum(a > 0 for b, a in v.ramps)
    need((sha, len(v.shells), len(v.ramps), nz) == MANIFEST[R], "manifest mismatch")
    print(f"R={R} sha256_LF={sha} shells={len(v.shells)} ramps={len(v.ramps)} nonzero={nz}")
    print(f"  h={v.h} D={v.D} lam={v.lam} mass={fmt(v.mass())} F0={fmt(v.origin())}")
    return v, raw


# Closed real intervals with integer endpoints in units of 2^-BITS.
def box(q):
    q = Q(q) * U
    return math.floor(q), math.ceil(q)


def neg(x):
    return -x[1], -x[0]


def add(x, y):
    return x[0]+y[0], x[1]+y[1]


def sub(x, y):
    return x[0]-y[1], x[1]-y[0]


def mul(x, y):
    a, b = x
    c, d = y
    p, q, r, s = a*c, a*d, b*c, b*d
    return min(p, q, r, s) >> BITS, -((-max(p, q, r, s)) >> BITS)


def divint(x, n):
    need(n > 0, "positive divisor")
    return x[0]//n, -((-x[1])//n)


def mag(x):
    return max(abs(x[0]), abs(x[1]))


def cmul(z, w):
    a, b = z
    c, d = w
    return sub(mul(a, c), mul(b, d)), add(mul(a, d), mul(b, c))


def cis(x):
    """exp(ix), via halving and Taylor through degree 23 on |x| <= 1/8."""
    n = 0
    while mag(x) > U//8:
        x = divint(x, 2)
        n += 1
    a, b = ONE, ZERO
    for j in range(23, 0, -1):
        a, b = sub(ONE, divint(mul(x, b), j)), divint(mul(x, a), j)
    # Each real component's Lagrange error <= 8^-24/24! < 1/U.
    need(U < 8**24 * math.factorial(24), "cis remainder")
    z = (add(a, (-1, 1)), add(b, (-1, 1)))
    for _ in range(n):
        z = cmul(z, z)
    return z


def direct(v, k, l=Q(1), w=Q(1)):
    """Independent point check. No DFT, no merging, no pi, no library trig."""
    if k == 0:
        return box(v.origin(l, w))
    need(isinstance(k, (Q, int)) and k > 0, "exact k")
    nu = ZERO
    for r, weight in v.shells:
        nu = add(nu, mul(box(weight/(r*k)), cis(box(r*k))[1]))
    for b, a in v.ramps:
        lo = cis(box((b-v.h)*k))[0]
        hi = cis(box(b*k))[0]
        nu = add(nu, mul(box(2*a/(v.h*k*k)), sub(lo, hi)))
    x = box(v.R*k)
    c, s = cis(x)
    ball = mul(box(v.D/k**3), sub(s, mul(x, c)))
    return add(ONE, mul(box(l*v.lam), sub(mul(box(w), nu), ball)))


def objective(v):
    a, b = v.moment(6), v.moment(12)
    need(a > 0 and b > 0, "moments")
    raw, opt = v.lam*(b-2*a)/2, -v.lam*a*a/(2*b)
    need(raw-opt == v.lam*(a-b)**2/(2*b), "rescaling identity")
    r = min([r for r, w in v.shells if w] + [x-v.h for x, y in v.ramps if y] + [v.R])
    sixth = r**6 * b/a
    # Interval for the scaled support, by integer sixth powers.
    d = 10**12
    lo, hi = 0, v.R*d*2
    while hi-lo > 1:
        m = (lo+hi)//2
        if Q(m, d)**6 <= sixth:
            lo = m
        else:
            hi = m
    need(Q(lo, d)**6 <= sixth < Q(hi, d)**6, "sixth root")
    print(f"  A6={fmt(a,18)} A12={fmt(b,18)} c^6={fmt(b/a,18)}")
    print(f"  min_r={r} c*min_r in [{fmt(Q(lo,d))},{fmt(Q(hi,d))})")
    print(f"  objective (rounded up) unchanged={fmt(raw,12,True)} scaled={fmt(opt,12,True)}")
    print(f"  scaled detail=[{fmt(opt,21)},{fmt(opt,21,True)}]")
    return raw, opt


def atan_inv(n):
    # Alternating series, exact endpoints.
    terms = [Q((-1)**i, (2*i+1)*n**(2*i+1)) for i in range(37)]
    s = sum(terms[:-1])
    return box(s)[0], box(s+terms[-1])[1]


def pi_interval():
    a, b = atan_inv(5), atan_inv(239)
    return 16*a[0]-4*b[1], 16*a[1]-4*b[0]


def powers(z, size):
    """Indices i have parents floor(i/2), ceil(i/2); logarithmic depth."""
    out = [(ONE, ZERO), z]
    for j in range(2, size):
        out.append(cmul(out[j//2], out[(j+1)//2]))
    return out


def fft(seq, roots):
    """Unnormalised DFT, positive sign. Input is real; no external FFT."""
    if len(seq) == 1:
        return [(seq[0], ZERO)]
    a = fft(seq[::2], roots)
    b = fft(seq[1::2], roots)
    out = [None]*len(seq)
    stride = N//len(seq)
    for j, (x, y) in enumerate(a):
        s, t = cmul(roots[j*stride], b[j])
        out[j] = (add(x, s), add(y, t))
        out[j+len(a)] = (sub(x, s), sub(y, t))
    return out


def phase(z, order):
    # real part after multiplying by i^order
    a, b = z
    m = order % 4
    return (a if m == 0 else neg(b) if m == 1 else neg(a) if m == 2 else b)


def series(weight, radius, delta, degree):
    x = mul(box(radius), delta)
    v = box(weight)
    for n in range(degree+1):
        yield v
        v = divint(mul(v, x), n+1)


def ramp_table(v, C, grid, delta, roots, count):
    """Enclose coefficients of t^n in sum C_x cos((2j+t) delta x)."""
    tab = [[ZERO]*(DEG+1) for _ in range(count)]
    rows = [[ZERO]*N for _ in range(DEG+1)]
    for x, c in C.items():
        m = x*grid
        need(m.denominator == 1 and 0 <= m < N, "grid index")
        for n, coeff in enumerate(series(c, x, delta, DEG)):
            rows[n][int(m)] = coeff
    for n, row in enumerate(rows):
        y = fft(row, roots)
        for j in range(count):
            tab[j][n] = phase(y[j % N], n)
    return tab


SDEG = 14


def shell_table(v, delta, count):
    """No lattice needed for the shells."""
    tab = [[ZERO]*(SDEG+1) for _ in range(count)]
    for r, w in v.shells:
        terms = list(series(w/r, r, delta, SDEG))
        z = cis(mul(box(2*r), delta))
        for row, root in zip(tab, powers(z, count)):
            for n, c in enumerate(terms):
                row[n] = add(row[n], mul(c, phase(root, n-1)))
    return tab


def tail(v, C):
    S = sum(w/r for r, w in v.shells)
    T = sum(map(abs, C.values()))
    def bound(k):
        return v.lam*(S/k + T/k**2 + v.D/k**3)
    K = next(k for k in range(1, 4097) if bound(k) < Q(999, 1000))
    print(f"  S={fmt(S)} T={fmt(T)} tail K={K} F>={fmt(1-bound(K))}")
    return K, S, T


def rem(weight, radius, delta, degree):
    # Upward rounded Lagrange bound in units of 1/U.
    n = degree+1
    return math.ceil(U*weight*(radius*Q(delta[1], U))**n / math.factorial(n))


def times_k(poly, mid, delta):
    q = [ZERO]*(len(poly)+1)
    for n, a in enumerate(poly):
        q[n] = add(q[n], mul(mid, a))
        q[n+1] = mul(delta, a)
    return q


def combine(v, j, delta, ramps, shells, ball, err, gap):
    """Enclose k^3(F-gap). On j=0 instead enclose delta^3(F-gap)."""
    mid = (2*j*delta[0], 2*j*delta[1])
    k_hi = (2*j+1)*delta[1]
    p = times_k(ramps, mid, delta)
    s = times_k(times_k(shells, mid, delta), mid, delta)
    d = [box(1-gap)]
    for _ in range(3):
        d = times_k(d, mid, delta)
    l = box(v.lam)
    for n, a in enumerate(p):
        if n < len(s):
            a = add(a, s[n])
        if n < len(ball):
            a = add(a, ball[n])
        p[n] = add(mul(l, a), d[n] if n < 4 else ZERO)

    # Lagrange remainders have factors |t|^(degree+1). When j=0,
    # the first three coefficients vanish identically; the remainder
    # after division by t^3 is still bounded by the same number.
    if j == 0:
        need(all(lo <= 0 <= hi for lo, hi in p[:3]), "origin cancellations")
        p = p[3:]
        q = box(v.origin()-gap)
        for _ in range(3):
            q = mul(q, delta)
        need(p[0][0] <= q[1] and q[0] <= p[0][1], "origin coefficient")
    ec, es, eb = err
    E = math.ceil(v.lam*(ec*Q(k_hi, U) + es*Q(k_hi, U)**2 + eb))
    p[0] = add(p[0], (-E, E))
    return p


def bernstein_rows(d):
    """Power -> Bernstein on [0,1], scaled by d! so entries are integers."""
    factors = [math.factorial(d)//math.comb(d, j) for j in range(d+1)]
    return [[math.comb(i, j)*factors[j] for j in range(i+1)] for i in range(d+1)]


def prove_half(p, rows, side, j):
    # Coefficient-wise lower polynomial on [0,1].
    a = [lo if side > 0 or n % 2 == 0 else -hi for n, (lo, hi) in enumerate(p)]
    b = [sum(x*y for x, y in zip(row, a)) for row in rows]
    stack = [(b, 0, 0)]
    leaves = depth = 0
    while stack:
        v, h, pos = stack.pop()
        if min(v) > 0:
            leaves += 1
            depth = max(depth, h)
            continue
        need(h < 50, f"UNPROVED cell j={j}, side={side}, offset={pos}/2^{h}")
        # de Casteljau subdivision at 1/2, rounded down.
        left, right = [v[0]], [v[-1]]
        while len(v) > 1:
            v = [(x+y)//2 for x, y in zip(v, v[1:])]
            left.append(v[0])
            right.append(v[-1])
        stack.append((left, h+1, pos*2))
        stack.append((right[::-1], h+1, pos*2+1))
    return leaves, depth


def spectrum(v, gap):
    C = v.merged()
    K, S, T = tail(v, C)
    need(0 <= gap <= Q(1, 1000), "tail target")
    grid = math.lcm(*(x.denominator for x in C))
    pi = pi_interval()
    delta = mul(pi, box(Q(grid, N)))
    # The actual last right edge (2J+1) delta reaches at least K.
    J = (math.ceil(Q(K*U, delta[0])))//2
    need((2*J+1)*delta[0] >= K*U, "coverage")
    roots = powers(cis(mul(pi, box(Q(2, N)))), N)
    need(N > 0 and N & (N-1) == 0, "radix")
    t = time.perf_counter()
    ramps = ramp_table(v, C, grid, delta, roots, J+1)
    ts = time.perf_counter()
    shells = shell_table(v, delta, J+1)
    tb = time.perf_counter()
    ball_terms = list(series(-v.D, v.R, delta, DEG))
    err = (rem(T, v.R, delta, DEG), rem(S, max(r for r, w in v.shells), delta, SDEG),
           rem(v.D, v.R, delta, DEG))
    print(f"  grid={grid} delta={show(delta,14)} J={J} remainders_U={err}")
    leaves = depth = quick = 0
    rows = {d: bernstein_rows(d) for d in (DEG+1, DEG-2)}
    for j in range(J+1):
        root = roots[(v.R*grid*j) % N]
        ball = [mul(x, phase(root, n-1)) for n, x in enumerate(ball_terms)]
        p = combine(v, j, delta, ramps[j], shells[j], ball, err, gap)
        if p[0][0] > sum(mag(x) for x in p[1:]):
            quick += 1
            leaves += 1
            continue
        for side in ((1, -1) if j else (1,)):
            cells, h = prove_half(p, rows[len(p)-1], side, j)
            leaves += cells
            depth = max(depth, h)
    end = time.perf_counter()
    print(f"  PROVED F>{gap} on [0,infty) cells={J+1} quick={quick} leaves={leaves} depth={depth}")
    print(f"  seconds FFT={ts-t:.3f} shells={tb-ts:.3f} polynomial={end-tb:.3f}")


# Diagnostics independent of the DFT. They are not assumptions of spectrum().
def projection(v):
    """Recompute the paper's M, old tail and two projection moments."""
    from bisect import bisect_right
    from itertools import accumulate
    rs = [r for r, w in v.shells]
    bs = [b for b, a in v.ramps]
    starts = [b-v.h for b in bs]
    sw = list(accumulate((w/(2*r) for r, w in v.shells), initial=Q(0)))
    sa = list(accumulate((a for b, a in v.ramps), initial=Q(0)))
    knots = sorted(set(rs+bs+starts+[Q(0), Q(v.R)]))
    mass = second = M = Q(0)
    for x, y in zip(knots, knots[1:]):
        u = (x+y)/2
        i, j = bisect_right(bs, u), bisect_right(starts, u)
        need(i <= j <= i+1, "overlap")
        s = sw[-1]-sw[bisect_right(rs, u)] + sa[-1]-sa[j] - v.D*v.R**2/4
        lin = Q(0)
        if i < j:
            b, a = v.ramps[i]
            lin = -a/v.h
            s -= b*lin
        q = v.D/4
        t = min(y, max(x, -lin/(2*q)))
        m = max(abs(s+z*(lin+q*z)) for z in (x, y, t))
        I = [2*(y**n - x**n)/n for n in range(1, 6)]
        M += m*I[2]
        mass += s*I[0] + lin*I[1] + q*I[2]
        second += s*I[2] + lin*I[3] + q*I[4]
    m2 = (sum(w*r*r for r, w in v.shells)
          + sum(a*(b**4-(b-v.h)**4)/(2*v.h) for b, a in v.ramps)
          - v.D*v.R**5/5)/3
    need(1+v.lam*mass == v.origin() and second == m2 and M >= abs(m2),
         "projected moments")
    S = sum(w/r for r, w in v.shells)
    k0 = Q(1)
    while v.lam*M*k0*k0 >= v.origin():
        k0 /= 2
    K = next(k for k in range(1, 5000)
             if v.lam*(S/k + 4*sa[-1]/(v.h*k*k) + v.D*(1+k*v.R)/k**3) < Q(999, 1000))
    print(f"  comparison M={fmt(M,10)} k0={k0} original_K={K} projected moments OK")


def exp_neg(t):
    # exp(-t) via scaling and squaring, same componentwise remainder as cis.
    need(t >= 0, "Gaussian argument")
    n = 0
    while t > Q(1, 8):
        n += 1
        t /= 2
    x, y = box(t), ONE
    for j in range(23, 0, -1):
        y = sub(ONE, divint(mul(x, y), j))
    y = add(y, (-1, 1))
    for _ in range(n):
        y = mul(y, y)
    return y


def gaussian(v):
    """Integral of exp(-|x|^2) against mu, by closed-form radial integration."""
    y = ZERO
    for r, w in v.shells:
        y = add(y, mul(box(w), exp_neg(r*r)))
    for b, a in v.ramps:
        u = sub(exp_neg((b-v.h)**2), exp_neg(b*b))
        y = add(y, mul(box(a/v.h), u))
    a, b = pi_interval()
    sq = math.isqrt(a*U), 1+math.isqrt(b*U)
    # Integral_R^infty x^2 exp(-x^2) dx <= exp(-R^2)*(R/2+1/(4R)).
    tail = mul(exp_neg(Q(v.R**2)), box(Q(v.R, 2)+Q(1, 4*v.R)))
    ball = sub(divint(sq, 4), (0, tail[1]))
    pair = add(ONE, mul(box(v.lam), sub(y, mul(box(v.D), ball))))
    need(pair[0] > 0, "Gaussian pairing")
    print("  Gaussian radial", show(pair, 20))


# Proved lower threshold; exact rational test frequency; multiplier increment.
# The last two columns are just witnesses, not assumed minimizers.
TEST = {
    14: ("0.000000002926", "20.91699848", "0.000000003"),
    20: ("0.000000029999", "41.183342", "0.000001"),
    24: ("0.000000029999", "21.397360176", "0.000001"),
    28: ("0.00000169017", "4.50857337", "0.000002"),
    36: ("0.000000029999", "20.079023", "0.000001"),
}


def controls(v, gap):
    _, freq, eps = TEST[v.R]
    k = Q(freq)
    y = direct(v, k)
    need(y[0] > U*gap, "direct evaluation vs margin")
    z = sub(mul(box(1+Q(eps)), y), box(Q(eps)))
    need(z[1] < 0, "lambda counterexample")
    print(f"  k={freq} direct F={show(y,22)} lam*(1+{eps}) F={show(z,22)}")
    if v.R in (20, 24, 36):
        z = sub(mul(box(Q("1.00000003001")), y), box(Q("0.00000003001")))
        need(z[1] < 0, "tight lambda counterexample")
        print(f"  same k lam*1.00000003001 F={show(z,22)}")
    if v.R == 20:
        for k, w in [(Q("2.50"), Q("1.001")), (0, Q("0.999"))]:
            z = direct(v, k, w=w)
            need(z[1] < 0, "weight counterexample")
            print(f"  w,a times {w} k={k} F={show(z)}")
    gaussian(v)


def bad_inputs(raw):
    """Mutation tests before digest checking, so a rejection is substantive."""
    d = json.loads(raw)
    mutations = {
        "duplicate-key": raw.replace(b"{", b'{"D":"1",', 1),
        "missing-weight": json.dumps(dict(d, weights=d["weights"][:-1])),
        "negative": json.dumps(dict(d, ramp_coef=["-1"]+d["ramp_coef"][1:])),
        "at-origin": json.dumps(dict(d, ramp_ends=["1/50"]+d["ramp_ends"][1:])),
        "float": json.dumps(dict(d, lam=1.0)),
        "zero-lambda": json.dumps(dict(d, lam="0")),
        "outside": json.dumps(dict(d, ramp_ends=d["ramp_ends"][:-1]+["21"])),
        "unsorted": json.dumps(dict(d, radii=d["radii"][::-1])),
        "off-grid": json.dumps(dict(d, radii=["1/3"]+d["radii"][1:])),
        "non-dyadic": json.dumps(dict(d, D="1/3")),
        "zero-denominator": json.dumps(dict(d, D="1/0")),
        "other-field": json.dumps(dict(d, X="0")),
    }
    for name, candidate in mutations.items():
        try:
            decode(candidate, 20)
        except ValueError:
            continue
        raise ValueError("accepted invalid: " + name)
    print(f"  rejected {len(mutations)} malformed inputs:", ", ".join(mutations))


def run(root, R):
    start = time.perf_counter()
    v, raw = read_data(root, R)
    _, opt = objective(v)
    gap = Q(TEST[R][0])
    need(v.origin() > gap, "zero frequency")
    t0 = time.perf_counter()
    spectrum(v, gap)
    t1 = time.perf_counter()
    print("  derived scaled ceiling if lambda is divided by (1-gap):",
          fmt(opt/(1-gap), 12, True))
    projection(v)
    controls(v, gap)
    if R == 20:
        bad_inputs(raw)
    end = time.perf_counter()
    print(f"  PASS R={R} seconds input+objective={t0-start:.3f} proof={t1-t0:.3f} "
          f"checks={end-t1:.3f} total={end-start:.3f}", flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--files", type=Path, default=Path("problems/crystals/files"))
    ap.add_argument("--r", type=int, nargs="+", choices=list(MANIFEST), default=list(MANIFEST))
    args = ap.parse_args()
    start, cpu = time.perf_counter(), time.process_time()
    print(platform.python_implementation(), sys.version.split()[0], sys.platform,
          platform.machine(), f"single process, bits={BITS}, N={N}, degrees={DEG}/{SDEG}")
    print("Unmarked decimal diagnostics rounded down. Bounds directed as labeled.")
    for R in args.r:
        run(args.files, R)
    print(f"ALL PASS ({len(args.r)}) seconds wall={time.perf_counter()-start:.3f} "
          f"cpu={time.process_time()-cpu:.3f}")


if __name__ == "__main__":
    main()
