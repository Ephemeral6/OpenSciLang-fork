#!/usr/bin/env python3
"""Independent Arb re-check of the 'Local support for two alternating layers'
claim in X. Bai's two-atom-cell proof (PC #6779, PROOF.md lines 271-414).

Claim: if X in [0.855,1.032]^6 (triangular chart X=(a,b,c,d,e,f) or square
chart X=(a,b,d,e,f,g)), the ABAB energy is >= the energy at a stationary
reference X*, with equality only at X*.

Everything below is written from the formulas in the proof text; the
author's verify.py was not read or run.  Ball arithmetic: python-flint arb.
usage: python3 abab_support.py [R_stat=64] [r=0.09]
"""
import sys, time
from fractions import Fraction as Fr
from flint import arb, arb_mat, ctx
ctx.prec = 128

R_STAT = int(sys.argv[1]) if len(sys.argv) > 1 else 64
r_str = sys.argv[2] if len(sys.argv) > 2 else "0.09"
r = Fr(r_str)
RQ = 16                       # quadratic comparison uses Q0 < RQ^2
QPAR = {'tri': (Fr(18, 10), Fr(31, 10)), 'sq': (Fr(32, 10), Fr(16, 10))}

def A(x):                     # exact rational -> arb
    x = Fr(x)
    return arb(x.numerator) / arb(x.denominator)

def pos(x):                   # certified strict positivity of an arb
    return x > 0              # arb comparison is True only if certain

def vec(*pairs):
    out = [Fr(0)] * 6
    for c, v in pairs:
        for k in range(6):
            out[k] += Fr(c) * v[k]
    return out

def unit(i):
    v = [Fr(0)] * 6; v[i] = Fr(1); return v

def dot(u, v):
    return sum(x * y for x, y in zip(u, v))

def forms(ch):
    """Linear forms (coefficient vectors over X) of G11,G12,G22,w1,w2,d."""
    if ch == 'tri':
        a, b, c, d, e, f = [unit(i) for i in range(6)]
    else:
        a, b, d, e, f, g = [unit(i) for i in range(6)]
        c = vec((1, e), (1, f), (-1, d), (1, a), (1, b), (-1, g))  # g=e+f-d+a+b-c
    G11, G22 = a, b
    G12 = vec((Fr(1, 2), a), (Fr(1, 2), b), (Fr(-1, 2), c))
    w1 = vec((Fr(1, 2), a), (Fr(1, 2), d), (Fr(-1, 2), e))   # u.p
    w2 = vec((Fr(1, 2), b), (Fr(1, 2), d), (Fr(-1, 2), f))   # v.p
    return G11, G12, G22, w1, w2, d

def setup(ch):
    l = 3 if ch == 'tri' else 2
    G11, G12, G22, w1, w2, d = forms(ch)
    t = Fr(1, l)
    eta1 = vec((1, w1), (-t, G11), (-t, G12))
    eta2 = vec((1, w2), (-t, G12), (-t, G22))
    H = vec((1, d), (-2 * t, w1), (-2 * t, w2), (t * t, G11), (2 * t * t, G12), (t * t, G22))
    return dict(l=l, D=l * l, G=(G11, G12, G22), eta=(eta1, eta2), H=H,
                lam0=Fr(2, 3) if l == 3 else Fr(1, 2))

def Aform(S, i, j, n):
    """Coefficient vector of AX = y^T G y + 2 s y^T eta + n^2 H, and k."""
    l = S['l']; s = n % 2
    y1 = Fr(i) + Fr(s, l); y2 = Fr(j) + Fr(s, l)
    G11, G12, G22 = S['G']; e1, e2 = S['eta']
    v = vec((y1 * y1, G11), (2 * y1 * y2, G12), (y2 * y2, G22),
            (2 * s * y1, e1), (2 * s * y2, e2), (n * n, S['H']))
    return v, n * n - s

def mval(l, i, j, s):
    U, V = l * i + s, l * j + s
    return U * U + V * V + U * V if l == 3 else U * U + V * V

def TR(R):
    return A(8) / (A(R) - A(Fr(1, 2))) ** 3

# ---------------------------------------------------------------- part 1
def stat_sums(S, lam, R):
    """C3,C6,D4,D7 at lam (arb) over all (i,j,n)!=0, q'=m/D+n^2 lam,
    finite part Q0=m/D+n^2 lam0 < R^2, rigorous tail."""
    l, D, lam0 = S['l'], S['D'], S['lam0']
    N = 2 * R
    cnt = [dict(), dict()]
    ring_min = None
    for s in (0, 1):
        for i in range(-N, N + 1):
            for j in range(-N, N + 1):
                m = mval(l, i, j, s)
                cnt[s][m] = cnt[s].get(m, 0) + 1
                if abs(i) == N or abs(j) == N:
                    ring_min = m if ring_min is None else min(ring_min, m)
    assert ring_min >= D * R * R, "index box too small"
    assert (N + 1) ** 2 * lam0 >= R * R
    C3 = C6 = D4 = D7 = arb(0)
    n = 0
    while n * n * lam0 < R * R:
        s = n % 2
        wn = 1 if n == 0 else 2
        n2l = n * n * lam
        for m in sorted(cnt[s]):
            if Fr(m, D) + n * n * lam0 >= R * R:
                break
            if n == 0 and m == 0:
                continue
            qi = 1 / (A(Fr(m, D)) + n2l)
            q3 = qi ** 3
            c = wn * cnt[s][m]
            C3 += c * q3
            C6 += c * q3 * q3
            if n:
                D4 += c * n * n * q3 * qi
                D7 += c * n * n * q3 * q3 * qi
        n += 1
    assert lam.lower() >= A(Fr(999, 1000) * lam0).upper() or lam0 == Fr(1, 2)
    tR = TR(R) / A(Fr(999, 1000)) ** 3
    big = (A(Fr(999, 1000)) * R * R) ** 3
    unitI = arb(0.5, 0.5)                          # the interval [0,1]
    C3 += tR * unitI
    C6 += tR / big * unitI
    D4 += tR / lam * unitI
    D7 += tR / lam / big * unitI
    return C3, C6, D4, D7

def part1(S, ch, out):
    l = S['l']
    res = {}
    if ch == 'tri':
        lam1, lam2 = Fr(2, 3) - Fr(1, 4000), Fr(2, 3) - Fr(1, 8000)
        C3, C6, _, _ = stat_sums(S, A(S['lam0']), R_STAT)
        E0 = -C3 * C3 / (2 * C6)
        out.append(f"[tri] scale-optimised energy at ideal lambda0=2/3: {E0.str(20, radius=True, more=True)}")
        out.append(f"      < -8.6110 : {E0 < A(Fr(-86110, 10000))}")
        res['ideal_ok'] = E0 < A(Fr(-86110, 10000))
        signs = []; ends = []
        for lam in (lam1, lam2):
            C3, C6, D4, D7 = stat_sums(S, A(lam), R_STAT)
            der = D4 * C6 - D7 * C3
            out.append(f"[tri] lambda={lam}: D4*C6-D7*C3 = {der.str(10, radius=True)}")
            signs.append(der); ends.append((C3, C6))
        res['sign_ok'] = (signs[0] < 0) and (signs[1] > 0)
        out.append(f"      sign change (-,+) certified: {res['sign_ok']}")
        # ball containing [lam1, lam2]; the stationary lambda* lies inside
        lam = A((lam1 + lam2) / 2) + arb(0, float((lam2 - lam1) / 2) * 1.000001)
    else:
        lam = A(Fr(1, 2))
    if ch == 'tri':
        # C3, C6 are nonincreasing in lambda (every term is), so on [lam1, lam2]
        # they lie in the hull of the two endpoint enclosures
        C3 = ends[0][0].union(ends[1][0]); C6 = ends[0][1].union(ends[1][1])
    else:
        C3, C6, D4, D7 = stat_sums(S, lam, R_STAT)
    astar = (C6 / C3) ** (arb(1) / 3)
    Estar = -C3 * C3 / (2 * C6)
    dstar = astar * (A(Fr(1, l)) + lam)
    out.append(f"[{ch}] lambda* in {lam.str(12, radius=True)}")
    out.append(f"[{ch}] a* in {astar.str(20, radius=True, more=True)}  d* in {dstar.str(20, radius=True, more=True)}")
    out.append(f"[{ch}] E(X*) = -C3^2/(2C6) in {Estar.str(20, radius=True, more=True)}")
    if ch == 'sq':
        res['sq_ok'] = Estar > A(Fr(-86104, 10000))
        out.append(f"      > -8.6104 : {res['sq_ok']}")
    ok = (astar > A(Fr(943, 1000))) and (astar < A(Fr(944, 1000))) and \
         (dstar > A(Fr(943, 1000))) and (dstar < A(Fr(944, 1000))) and \
         (astar * lam > A(Fr(47, 100)))
    out.append(f"[{ch}] 0.943<a*,d*<0.944 and a*lam>0.47 : {ok}")
    res['ref_ok'] = ok
    # the asserted box must lie in X* + [-r,r]^6
    boxok = (astar - A(r) <= A(Fr(855, 1000))) and (dstar - A(r) <= A(Fr(855, 1000))) \
        and (astar + A(r) >= A(Fr(1032, 1000))) and (dstar + A(r) >= A(Fr(1032, 1000)))
    out.append(f"[{ch}] [0.855,1.032]^6 inside X*+[-r,r]^6 (r={r}) : {boxok}")
    res['box_ok'] = boxok
    return astar, lam, Estar, res

# ---------------------------------------------------------------- part 2
def mat2_pd(m11, m12, m22):
    return pos(m11) and pos(m11 * m22 - m12 * m12)

def part2(S, ch, astar, lam, out):
    q, M = QPAR[ch]
    l = S['l']
    G1 = (A(1), A(Fr(1, 2)), A(1)) if l == 3 else (A(1), A(0), A(1))
    Gs = tuple(astar * x for x in G1)
    det = Gs[0] * Gs[2] - Gs[1] ** 2
    Gi = (Gs[2] / det, -Gs[1] / det, Gs[0] / det)      # G*^{-1}
    one_qr = 1 - A(q) * A(r)
    lim = A(min(Fr(256, 100), M * (1 - q * r)))
    worst = {'G': None, 'H': None, 'E0': None}
    allok = True
    e1, e2 = S['eta']
    for code in range(64):
        J = [Fr(1) if (code >> k) & 1 else Fr(-1) for k in range(6)]
        g = [A(dot(F, J)) for F in S['G']]
        okG = mat2_pd(A(q) * Gs[0] - g[0], A(q) * Gs[1] - g[1], A(q) * Gs[2] - g[2])
        hJ = A(dot(S['H'], J))
        okH = abs(hJ) < A(Fr(32, 10)) * astar * lam
        n1, n2 = A(dot(e1, J)), A(dot(e2, J))
        E0 = Gi[0] * n1 * n1 + 2 * Gi[1] * n1 * n2 + Gi[2] * n2 * n2
        okE = E0 < lim
        allok = allok and okG and okH and okE
        if worst['E0'] is None or E0.mid() > worst['E0'].mid():
            worst['E0'] = E0
        if worst['H'] is None or abs(hJ).mid() > worst['H'].mid():
            worst['H'] = abs(hJ)
    out.append(f"[{ch}] vertex checks (q={q}, M={M}) at all 64 sign vectors: {allok}")
    out.append(f"      max E0(J) = {worst['E0'].str(8)} (limit {lim.str(8)}); max |H(J)| = {worst['H'].str(8)} (limit 3.2 a* lam = {(A(Fr(32,10))*astar*lam).str(8)})")
    # E0 as a 6x6 matrix: E0(Y) = Y^T E0mat Y
    E0mat = [[Gi[0] * A(e1[i] * e1[j]) + Gi[1] * A(e1[i] * e2[j] + e2[i] * e1[j]) + Gi[2] * A(e2[i] * e2[j])
              for j in range(6)] for i in range(6)]
    return E0mat, allok

# ---------------------------------------------------------------- part 3
def Bj(j, t):
    return sum((j + 1 - i) * t ** (-i) for i in range(1, j + 1))

def Sfun(Q, t):
    return Q ** (-8) * Bj(6, t) - 2 * Q ** (-5) * Bj(3, t)

def dphi(z):
    return 6 * z ** (-4) - 6 * z ** (-7)

def part3(S, ch, astar, lam, E0mat, out):
    q, M = QPAR[ch]
    l, D, lam0 = S['l'], S['D'], S['lam0']
    rA = A(r)
    one_qr = 1 - A(q) * rA
    ref_first = [1 if k < l else 0 for k in range(6)]
    Mq = [[arb(0)] * 6 for _ in range(6)]
    diag_w = [Fr(0)] * 6
    nterms = 0
    minQ = minu0 = minL = None
    N = 2 * RQ
    for n in range(0, N + 1):
        s = n % 2
        wgt = Fr(1, 2) if n == 0 else Fr(1)          # n<0 folded into n>0
        for i in range(-N, N + 1):
            for j in range(-N, N + 1):
                if n == 0 and i == 0 and j == 0:
                    continue
                m = mval(l, i, j, s)
                Q0 = Fr(m, D) + n * n * lam0
                if Q0 >= RQ * RQ:
                    continue
                v, k = Aform(S, i, j, n)
                # exact check: A.(1,..,1/l+lam,..) = m/D + n^2 lam for all lam
                srest = sum(v[t] for t in range(6) if not ref_first[t])
                sfirst = sum(v[t] for t in range(6) if ref_first[t])
                assert srest == n * n and sfirst + srest / l == Fr(m, D)
                Q = astar * (A(Fr(m, D)) + n * n * lam)
                nterms += 1
                if Q0 == 1:
                    assert k == 0 and sorted(v) == [0, 0, 0, 0, 0, 1]
                    idx = v.index(1)
                    diag_w[idx] += wgt
                    c = A(wgt) * Sfun(Q, 1 + rA / Q)
                    Mq[idx][idx] += c
                    continue
                a1 = sum(abs(x) for x in v)
                u0 = 1 - rA * A(a1) / Q
                L = Q * u0 - k * A(M) * rA * rA
                assert Q > A(Fr(188, 100)) and u0 > A(Fr(64, 100)) and L > A(Fr(121, 100)), (i, j, n)
                minQ = Q if minQ is None or Q.mid() < minQ.mid() else minQ
                minu0 = u0 if minu0 is None or u0.mid() < minu0.mid() else minu0
                minL = L if minL is None or L.mid() < minL.mid() else minL
                cS = A(wgt) * Sfun(Q, u0)
                cE = A(wgt) * k * dphi(L) / one_qr
                vv = [A(x) for x in v]
                for a_ in range(6):
                    if v[a_] == 0 and k == 0:
                        continue
                    for b_ in range(a_, 6):
                        val = cS * vv[a_] * vv[b_]
                        if k:
                            val -= cE * E0mat[a_][b_]
                        Mq[a_][b_] += val
    for a_ in range(6):
        for b_ in range(a_):
            Mq[a_][b_] = Mq[b_][a_]
    assert diag_w == [1] * 6, diag_w
    tail = A(620) * TR(RQ) / (2 * A(Fr(94, 100)) ** 3)
    for a_ in range(6):
        Mq[a_][a_] -= tail
    out.append(f"[{ch}] quadratic comparison: {nterms} indices with 0<Q0<{RQ*RQ} (n>=0), each Q0=1 coordinate weight 1: True")
    out.append(f"      min Q (Q0>1) = {minQ.str(8)} >1.88, min u0 = {minu0.str(8)} >0.64, min L = {minL.str(8)} >1.21 (all asserted)")
    out.append(f"      tail subtraction 620*T16/(2*0.94^3) = {tail.str(10)}")
    mat = arb_mat(Mq)
    minors = []
    ok = True
    for kk in range(1, 7):
        sub = arb_mat([[Mq[a_][b_] for b_ in range(kk)] for a_ in range(kk)])
        dt = sub.det()
        minors.append(dt)
        ok = ok and pos(dt)
    out.append(f"[{ch}] leading principal minors of the quadratic matrix:")
    for kk, dt in enumerate(minors, 1):
        out.append(f"      {kk}: {dt.str(10, radius=True)}")
    out.append(f"[{ch}] all minors certified positive: {ok}")
    return Mq, ok

# ---------------------------------------------------------------- lemmas
def lemmas(out):
    import sympy as sp
    t, Q, x = sp.symbols('t Q x', positive=True)
    ok = True
    for kexp in range(1, 8):
        lhs = (t * Q) ** (-kexp) - Q ** (-kexp) + kexp * Q ** (-kexp - 1) * (t * Q - Q)
        B = sum((kexp + 1 - i) * t ** (-i) for i in range(1, kexp + 1))
        ok = ok and sp.simplify(lhs - Q ** (-kexp - 2) * B * (t * Q - Q) ** 2) == 0
    out.append(f"[lemma] Taylor identity z^-k(tQ)=...+Q^(-k-2)B_k(t)(tQ-Q)^2, k=1..7: {ok}")
    # S(Q,t) increasing in t for Q>=1.88, t>=0.64:  B6x/B3x < 2Q^3 with x=1/t in (0,1/0.64]
    B3x = sp.diff(sum((4 - i) * x ** i for i in range(1, 4)), x)
    B6x = sp.diff(sum((7 - i) * x ** i for i in range(1, 7)), x)
    xmax = sp.Rational(100, 64)
    poly = sp.Poly(sp.expand(2 * sp.Rational(188, 100) ** 3 * B3x - B6x), x)
    nroots = sp.count_roots(poly, 0, xmax)
    vals = (poly.eval(0) > 0, poly.eval(xmax) > 0)
    ratio = sp.nsimplify(B6x.subs(x, xmax) / B3x.subs(x, xmax))
    out.append(f"[lemma] 2(1.88)^3 B3'(x)-B6'(x) has {nroots} roots on [0,1/0.64], positive at ends {vals}; B6'/B3' at t=0.64 = {ratio}")
    ok2 = nroots == 0 and all(vals)
    # phi''' < 0 on z^3<2.8 ; phi' >0 decreasing above 1.21
    z = sp.symbols('z', positive=True)
    phi = z ** -6 - 2 * z ** -3
    p3 = sp.factor(sp.diff(phi, z, 3)); p2 = sp.factor(sp.diff(phi, z, 2))
    out.append(f"[lemma] phi'''={p3}, phi''={p2}  (phi''<0 for z^3>7/4, 1.21^3={sp.Rational(121,100)**3}; phi'''<0 for z^3<14/5)")
    # tail constants
    B3 = lambda tt: sum((4 - i) * tt ** (-i) for i in range(1, 4))
    c620 = 2 * B3(sp.Rational(68, 100)) * sp.Rational(35, 10) ** 2 + 6 * sp.Rational(35, 10) / (sp.Rational(47, 100) * sp.Rational(62, 100) ** 4)
    rr = sp.Rational(r.numerator, r.denominator)
    zlow = 1 - sp.Rational(35, 10) * rr - sp.Rational(35, 10) * rr ** 2 / sp.Rational(47, 100)
    ab = sp.Rational(32, 10) + sp.Rational(32, 10) / sp.sqrt(sp.Rational(94, 100) * 256)
    out.append(f"[lemma] 2B3(0.68)3.5^2+6*3.5/(0.47*0.62^4) = {sp.N(c620, 12)} < 620 : {c620 < 620}")
    out.append(f"[lemma] 1-3.5r-3.5r^2/0.47 = {sp.N(zlow, 12)} > 0.62 : {zlow > sp.Rational(62,100)};  1-3.5r = {sp.N(1-sp.Rational(35,10)*rr,6)} >= 0.68 : {1-sp.Rational(35,10)*rr >= sp.Rational(68,100)}")
    out.append(f"[lemma] 3.2+3.2/sqrt(0.94*256) = {sp.N(ab, 10)} <= 3.5 : {ab <= sp.Rational(35,10)}")
    return ok and ok2 and c620 < 620 and zlow > sp.Rational(62, 100) and ab <= sp.Rational(35, 10) \
        and 1 - sp.Rational(35, 10) * rr >= sp.Rational(68, 100)

def main():
    t0 = time.time()
    out = [f"abab_support.py  R_stat={R_STAT}  r={r}  prec={ctx.prec}"]
    allok = lemmas(out)
    summary = {}
    for ch in ('tri', 'sq'):
        S = setup(ch)
        astar, lam, Estar, res = part1(S, ch, out)
        E0mat, ok2 = part2(S, ch, astar, lam, out)
        Mq, ok3 = part3(S, ch, astar, lam, E0mat, out)
        import numpy as np
        Mmid = np.array([[float(Mq[i][j].mid()) for j in range(6)] for i in range(6)])
        ev = np.linalg.eigvalsh(Mmid)
        out.append(f"[{ch}] eigenvalues of the quadratic matrix (midpoints, float): " + " ".join(f"{e:.6g}" for e in ev))
        np.save(f"Mq_{ch}.npy", Mmid)
        okc = all(res.values()) and ok2 and ok3
        summary[ch] = okc
        allok = allok and okc
        out.append(f"[{ch}] CHART RESULT: {okc}   ({time.time()-t0:.1f} s)")
    out.append(f"ALL CHECKS PASSED: {allok}")
    print("\n".join(out))

if __name__ == '__main__':
    main()
