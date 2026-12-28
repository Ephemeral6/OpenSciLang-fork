"""Rigorous building blocks (python-flint Arb balls; exact rationals for bond lengths).

Reference HCP: a = 0.971273859360120079, h = 0.792930158304216437 (exact decimals).
A-site at 0, bond X(m1,m2,k) = a(m1 e1 + m2 e2 + eps b) + k h e_z, eps = k mod 2.
"""
import json
from fractions import Fraction as Fr
from flint import arb, acb, arb_mat, ctx

ctx.prec = 96
AS, HS = '0.971273859360120079', '0.792930158304216437'
A = arb(AS); H = arb(HS); AF = Fr(AS); HF = Fr(HS)
S3 = arb(3).sqrt()


def qfrac(m1, m2, k):
    eps = k % 2
    i = 2 * m1 + m2 + eps; j = 3 * m2 + eps
    return AF * AF * (3 * i * i + j * j) / 12 + HF * HF * k * k


def xvec(m1, m2, k):
    eps = k % 2
    i = 2 * m1 + m2 + eps; j = 3 * m2 + eps
    return [A * i / 2, S3 * A * j / 6, H * k]


def bonds(R):
    """all (m1,m2,k) with 0 < r <= R, decided exactly."""
    R2 = Fr(R) ** 2
    M = int(R / 0.79) + 2
    out = []
    for k in range(-M, M + 1):
        for m2 in range(-2 * M - 2, 2 * M + 3):
            for m1 in range(-2 * M - 2, 2 * M + 3):
                q = qfrac(m1, m2, k)
                if 0 < q <= R2:
                    out.append((m1, m2, k))
    return out


# ---- D3h acting on integer bond labels and on Cartesian vectors ----
def g_c3(b):
    m1, m2, k = b; e = k % 2
    return (-m1 - m2 - e, m1, k)
def g_sh(b):
    m1, m2, k = b
    return (m1, m2, -k)
def g_sv(b):
    m1, m2, k = b
    return (m2, m1, k)
R_C3 = [[arb(-1) / 2, -S3 / 2, arb(0)], [S3 / 2, arb(-1) / 2, arb(0)], [arb(0), arb(0), arb(1)]]
R_SH = [[arb(1), arb(0), arb(0)], [arb(0), arb(1), arb(0)], [arb(0), arb(0), arb(-1)]]
R_SV = [[arb(1) / 2, S3 / 2, arb(0)], [S3 / 2, arb(-1) / 2, arb(0)], [arb(0), arb(0), arb(1)]]
GENS = [(g_c3, R_C3), (g_sh, R_SH), (g_sv, R_SV)]


def mm(P, Q):
    return [[sum((P[i][l] * Q[l][j] for l in range(3)), arb(0)) for j in range(3)] for i in range(3)]
def tr(P):
    return [[P[j][i] for j in range(3)] for i in range(3)]
def conj(R, M):
    return mm(mm(R, M), tr(R))


def group():
    """closure of the generators: list of (label map as tuple-of-generator-indices, matrix)."""
    I = [[arb(1) if i == j else arb(0) for j in range(3)] for i in range(3)]
    elems = [((), I)]
    probe = (3, 1, 1)   # generic label, distinguishes the 12 elements
    seen = {probe: 0}
    frontier = [((), I, probe)]
    while frontier:
        new = []
        for word, Mx, img in frontier:
            for gi, (gf, Rg) in enumerate(GENS):
                img2 = gf(img)
                if img2 not in seen:
                    seen[img2] = len(elems)
                    w2 = word + (gi,)
                    M2 = mm(Rg, Mx)
                    elems.append((w2, M2)); new.append((w2, M2, img2))
        frontier = new
    return elems


def apply_word(word, b):
    for gi in word:
        b = GENS[gi][0](b)
    return b


# ---- divided differences ----
def Dn(n, q, y):
    return sum(((n + 1 - j) / (q ** (n + 2 - j) * y ** j) for j in range(1, n + 1)), arb(0))
def Kf(q, y):
    return Dn(6, q, y) - 2 * Dn(3, q, y)
def wp(q):
    return -6 / q ** 7 + 6 / q ** 4


def analytic(b, rho):
    """analytic minorant g I + 4 k X X^T (valid for r >= 1.37 when K(q,.) is nondecreasing)."""
    qf = qfrac(*b); q = arb(qf.numerator) / qf.denominator; r = q.sqrt()
    X = xvec(*b)
    Klo = Kf(q, (r - rho) ** 2)
    eps = rho / (2 * r)
    kk = Klo * (1 + eps); g = wp(q) + Klo * (1 + 1 / eps) * rho ** 2
    return [[(g if i == j else arb(0)) + 4 * kk * X[i] * X[j] for j in range(3)] for i in range(3)], Klo


def frac_mat(vals):
    m = [Fr(v).limit_denominator(10 ** 12) for v in vals]
    S = [[m[0], m[3], m[4]], [m[3], m[1], m[5]], [m[4], m[5], m[2]]]
    return [[arb(S[i][j].numerator) / S[i][j].denominator for j in range(3)] for i in range(3)]


def family(jfile, RFIX):
    """Return delta, rho, list of (label, X, M) for all bonds from an A site with r <= RFIX,
    plus the orbit representatives used for free bonds. Free bonds: D3h-equivariant extension
    of stabiliser-averaged representatives (minus eta I); same-sublattice bonds also use -I."""
    d = json.load(open(jfile))
    delta = Fr(d['delta']); rho = 2 * arb(delta.numerator) / delta.denominator * A
    G = group()
    assert len(G) == 12
    reps = {}
    for o in d['orbits']:
        b0 = tuple(o['rep']); N = frac_mat(o['M'])
        eta = Fr(o['eta']); etaA = arb(eta.numerator) / eta.denominator
        ext = list(G)
        if b0[2] % 2 == 0:   # same sublattice: add -I (acts trivially on matrices)
            ext = ext + [(w + ('neg',), R) for (w, R) in G]
        def act(word, b):
            neg = 'neg' in word
            b2 = apply_word(tuple(x for x in word if x != 'neg'), b)
            return (-b2[0], -b2[1], -b2[2]) if neg else b2
        stab = [R for (w, R) in ext if act(w, b0) == b0]
        Ms = [[sum((conj(R, N)[i][j] for R in stab), arb(0)) / len(stab) for j in range(3)] for i in range(3)]
        Ms = [[Ms[i][j] - (etaA if i == j else 0) for j in range(3)] for i in range(3)]
        for (w, R) in ext:
            b = act(w, b0)
            if b not in reps:
                reps[b] = conj(R, Ms)
        o['_M'] = Ms
    out = []
    for b in bonds(RFIX):
        qf = qfrac(*b)
        if b in reps:
            out.append((b, xvec(*b), reps[b], 'free'))
        else:
            assert qf > Fr(d['rfree']) ** 2, b
            M, Klo = analytic(b, rho)
            out.append((b, xvec(*b), M, 'fixed'))
    return delta, rho, out, d['orbits']
