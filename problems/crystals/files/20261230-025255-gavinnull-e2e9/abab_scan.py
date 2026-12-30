#!/usr/bin/env python3
"""How large can the ABAB support box be?  Same argument as abab_support.py
(Bai, PROOF.md lines 362-414), but for a general radius r:
 - q = upper bound of max_J lambda_max(G*^-1 dG(J)), chosen numerically then
   certified; M = max_J E0(J)/(1-qr);
 - tail (Q0>=256): |AY| <= cA Q |Y|_inf with cA = max(q, max|dH(J)|/(a* lam))
   + 2 sqrt(max E0(J)) / sqrt(Qmin); t0 = 1 - cA r; Z >= z0 Q with
   z0 = 1 - cA r - M r^2/(a* lam); remainder >= -Ct Q^-3 |Y|^2 with
   Ct = 2 B3(t0) cA^2 + 6 M/(a* lam z0^4);
 - 1<Q0<256: min of S(Q,t) on t in [u0, 2-u0] by 32-piece monotone bounds
   (B6, B3 decreasing in t), L = Q u0 - k M r^2 must exceed 1.21;
 - Q0=1: S(Q, 1+r/Q) (needs phi'''<0 on [Q-r,Q+r], i.e. Q+r < 1.409).
Certifies E(X) >= E(X*) on X* + [-r,r]^6, which contains [0.944-r, 0.943+r]^6.
usage: python3 abab_scan.py r1 r2 ...   (r as decimal strings)
"""
import sys
sys.argv, ARGS = sys.argv[:1] + ['64'], sys.argv[1:]
import numpy as np
from fractions import Fraction as Fr
from flint import arb, arb_mat
import abab_support as AS
from abab_support import A, setup, Aform, mval, TR, Sfun, dphi, Bj, dot, pos

RQ = 16

def S_low(Q, tlo, thi, pieces=32):
    best = None
    for k in range(pieces):
        t0 = tlo + (thi - tlo) * k / pieces
        t1 = tlo + (thi - tlo) * (k + 1) / pieces
        v = Q ** (-8) * Bj(6, t1) - 2 * Q ** (-5) * Bj(3, t0)
        best = v if best is None or v.lower() < best.lower() else best
    return arb(best.lower())

def run(ch, S, astar, lam, r):
    l, D, lam0 = S['l'], S['D'], S['lam0']
    rA = A(r)
    G1 = (A(1), A(Fr(1, 2)), A(1)) if l == 3 else (A(1), A(0), A(1))
    Gs = [astar * x for x in G1]
    det = Gs[0] * Gs[2] - Gs[1] ** 2
    Gi = (Gs[2] / det, -Gs[1] / det, Gs[0] / det)
    e1, e2 = S['eta']
    Gm = np.array([[float(Gs[0].mid()), float(Gs[1].mid())], [float(Gs[1].mid()), float(Gs[2].mid())]])
    qs, E0s, Hs = [], [], []
    Js = [[Fr(1) if (c >> k) & 1 else Fr(-1) for k in range(6)] for c in range(64)]
    for J in Js:
        g = [float(dot(F, J)) for F in S['G']]
        dG = np.array([[g[0], g[1]], [g[1], g[2]]])
        qs.append(max(np.linalg.eigvals(np.linalg.solve(Gm, dG)).real))
    q = Fr(int(max(qs) * 1000 * 1.001) + 1, 1000)
    if not 1 - q * r > 0:
        return f"r={r}: 1-qr<=0 (q={q})", None
    for J in Js:
        g = [A(dot(F, J)) for F in S['G']]
        m11, m12, m22 = A(q) * Gs[0] - g[0], A(q) * Gs[1] - g[1], A(q) * Gs[2] - g[2]
        assert pos(m11) and pos(m11 * m22 - m12 * m12)
        n1, n2 = A(dot(e1, J)), A(dot(e2, J))
        E0s.append(Gi[0] * n1 * n1 + 2 * Gi[1] * n1 * n2 + Gi[2] * n2 * n2)
        Hs.append(abs(A(dot(S['H'], J))))
    E0max = arb(max(x.upper() for x in E0s))
    Hmax = arb(max(x.upper() for x in Hs))
    one_qr = 1 - A(q) * rA
    M = arb((E0max / one_qr).upper())
    E0mat = [[Gi[0] * A(e1[i] * e1[j]) + Gi[1] * A(e1[i] * e2[j] + e2[i] * e1[j]) + Gi[2] * A(e2[i] * e2[j])
              for j in range(6)] for i in range(6)]
    alam = astar * lam
    rho = astar * (lam / A(lam0) if l == 3 else A(1))      # Q >= rho * Q0
    Qmin_tail = rho * RQ * RQ
    cA = arb(max(A(q).upper(), (Hmax / alam).upper())) + 2 * E0max.sqrt() / Qmin_tail.sqrt()
    t0 = 1 - cA * rA
    z0 = 1 - cA * rA - M * rA * rA / alam
    if not (pos(t0) and pos(z0)):
        return f"r={r}: tail constants fail (t0={t0.str(5)}, z0={z0.str(5)})", None
    Ct = 2 * Bj(3, t0) * cA * cA + 6 * M / (alam * z0 ** 4)
    tail = Ct * TR(RQ) / (2 * rho ** 3)
    Mq = [[arb(0)] * 6 for _ in range(6)]
    N = 2 * RQ
    minL = None
    for n in range(0, N + 1):
        s = n % 2
        wgt = Fr(1, 2) if n == 0 else Fr(1)
        for i in range(-N, N + 1):
            for j in range(-N, N + 1):
                if n == 0 and i == 0 and j == 0:
                    continue
                m = mval(l, i, j, s)
                Q0 = Fr(m, D) + n * n * lam0
                if Q0 >= RQ * RQ:
                    continue
                v, k = Aform(S, i, j, n)
                Q = astar * (A(Fr(m, D)) + n * n * lam)
                if Q0 == 1:
                    idx = v.index(1)
                    if not (Q + rA < A(Fr(1409, 1000))):
                        return f"r={r}: phi''' sign condition fails", None
                    Mq[idx][idx] += A(wgt) * Sfun(Q, 1 + rA / Q)
                    continue
                a1 = A(sum(abs(x) for x in v))
                u0 = 1 - rA * a1 / Q
                if not pos(u0):
                    return f"r={r}: u0<=0 at {(i, j, n)}", None
                L = Q * u0 - k * M * rA * rA
                if not (L > A(Fr(121, 100))):
                    return f"r={r}: L<=1.21 at {(i, j, n)} (L={L.str(5)})", None
                minL = L if minL is None or L.mid() < minL.mid() else minL
                cS = A(wgt) * S_low(Q, u0, 2 - u0)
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
        Mq[a_][a_] -= tail
    ok = all(pos(arb_mat([[Mq[a_][b_] for b_ in range(kk)] for a_ in range(kk)]).det()) for kk in range(1, 7))
    ev = np.linalg.eigvalsh(np.array([[float(Mq[i][j].mid()) for j in range(6)] for i in range(6)]))
    box = (Fr(944, 1000) - r, Fr(943, 1000) + r)
    msg = (f"r={r}: q={q} M<={M.str(5)} cA<={cA.str(5)} t0={t0.str(5)} z0={z0.str(5)} tail={tail.str(5)} "
           f"minL={minL.str(5)}  minors>0: {ok}  min eig(mid)={ev[0]:.4f}  box [{float(box[0]):.3f},{float(box[1]):.3f}]^6")
    return msg, ok

def main():
    rs = [Fr(x) for x in (ARGS or ['0.09', '0.10', '0.11', '0.12'])]
    for ch in ('tri', 'sq'):
        S = setup(ch)
        out = []
        astar, lam, Estar, res = AS.part1(S, ch, out)
        assert res['ref_ok']
        print(f"[{ch}] a* in {astar.str(12, radius=True)}, lambda in {lam.str(12, radius=True)}")
        for r in rs:
            msg, ok = run(ch, S, astar, lam, r)
            print(f"[{ch}] {msg}", flush=True)

if __name__ == '__main__':
    main()
