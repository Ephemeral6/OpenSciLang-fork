"""Candidate search (floating point LP with cutting planes; NOT part of the proof)
for the separation certificate checked by cert_sep.py.

f(s) = sum_j a_j x^kmin T_j(2x-1), x = 1/(1+s/beta)  (Chebyshev basis for
conditioning), converted exactly to monomials f = sum_k c_k x^k at the end.
Rows are evaluated in mpmath (60 digits) and then rounded to floats.
Constraints:
 (A) e^{-z} P(z) >= epsA * scale  on a z grid      (f positive definite)
 (B) (V - f)(s) s^2 >= epsB      for s >= s0
 (C) V - f - kappa >= t          for 0.3 <= s <= s0, kappa = N (f(0)/2 - 8.61)
maximise t.  After each solve the candidate is evaluated on fine grids and
violated points are added (up to ROUNDS rounds).

usage: python3 sep_lp2.py N s0 beta kmin kmax out.json [epsA epsB rounds]
"""
import sys, json
from math import factorial
import numpy as np
import mpmath as mp
import sympy as sp
from scipy.optimize import linprog

mp.mp.dps = 60


def main():
    N = int(sys.argv[1]); s0 = mp.mpf(sys.argv[2]); beta = mp.mpf(sys.argv[3])
    kmin = int(sys.argv[4]); K = int(sys.argv[5]); out = sys.argv[6]
    epsA = float(sys.argv[7]) if len(sys.argv) > 7 else 1e-9
    epsB = float(sys.argv[8]) if len(sys.argv) > 8 else 1e-5
    rounds = int(sys.argv[9]) if len(sys.argv) > 9 else 6
    J = K - kmin + 1
    xs_ = sp.symbols('x')
    # exact conversion matrix M[k][j]: x^kmin T_j(2x-1) = sum_k M[k][j] x^k
    M = np.zeros((K + 1, J), dtype=object)
    for j in range(J):
        poly = sp.Poly(sp.expand(xs_ ** kmin * sp.chebyshevt(j, 2 * xs_ - 1)), xs_)
        for (p,), cf in poly.terms():
            M[p][j] = int(cf)
    Mm = [[mp.mpf(int(M[k][j])) if M[k][j] != 0 else mp.mpf(0) for j in range(J)] for k in range(K + 1)]

    def pk_val(k, z):
        n = k - 2
        return sum(mp.mpf(2) ** (2 - k) / factorial(k - 1) * mp.mpf(factorial(n + j)) /
                   (factorial(j) * factorial(n - j)) / mp.mpf(2) ** j * z ** (n - j) for j in range(n + 1))

    def rowA(z):
        pv = [pk_val(k, z) if k >= kmin else 0 for k in range(K + 1)]
        r = [mp.e ** (-z) * sum(Mm[k][j] * pv[k] for k in range(kmin, K + 1)) for j in range(J)]
        return r

    def Bvals(x):
        return [x ** kmin * mp.chebyt(j, 2 * x - 1) for j in range(J)]

    def V(s):
        return s ** -6 - 2 * s ** -3

    zA = [mp.mpf(i) / 20 for i in range(0, 20 * 120)]
    sB = [s0 * mp.mpf(1.003) ** i for i in range(0, 2500)]      # up to ~ s0 * 1800
    sC = [mp.mpf("0.3") + (s0 - mp.mpf("0.3")) * i / 1500 for i in range(1501)]
    B1 = Bvals(mp.mpf(1))

    def build(zA, sB, sC):
        rows, rhs = [], []
        for z in zA:
            r = rowA(z); sc = max(abs(v) for v in r)
            rows.append([-float(v / sc) for v in r] + [0.0]); rhs.append(-epsA)
        for s in sB:
            x = 1 / (1 + s / beta); bv = Bvals(x)
            rows.append([float(v * s ** 2) for v in bv] + [0.0]); rhs.append(float(V(s) * s ** 2) - epsB)
        for s in sC:
            x = 1 / (1 + s / beta); bv = Bvals(x)
            rows.append([float(bv[j] + N * B1[j] / 2) for j in range(J)] + [1.0])
            rhs.append(float(V(s) + N * mp.mpf("8.61")))
        # asymptotics s -> inf: (V - f) s^2 -> -c_kmin beta^kmin, require c_kmin <= -epsB
        rows.append([float(Mm[kmin][j]) for j in range(J)] + [0.0]); rhs.append(-epsB)
        return np.array(rows), np.array(rhs)

    for rd in range(rounds):
        A, b = build(zA, sB, sC)
        cobj = np.zeros(J + 1); cobj[J] = -1.0
        res = linprog(cobj, A_ub=A, b_ub=b, bounds=[(None, None)] * J + [(-100, 100)], method="highs")
        if res.status != 0:
            print("round", rd, "LP status", res.status, res.message); return
        a = [mp.mpf(v) for v in res.x[:J]]; t = res.x[J]
        c = [sum(Mm[k][j] * a[j] for j in range(J)) for k in range(K + 1)]
        f0 = sum(c); kap = N * (f0 / 2 - mp.mpf("8.61"))
        # fine evaluation
        Pc = [mp.mpf(0)] * (K - 1)
        for k in range(kmin, K + 1):
            n = k - 2
            for jj in range(n + 1):
                Pc[n - jj] += c[k] * mp.mpf(2) ** (2 - k) / factorial(k - 1) * mp.mpf(factorial(n + jj)) / (
                    factorial(jj) * factorial(n - jj)) / mp.mpf(2) ** jj
        def P(z):
            return mp.polyval(Pc[::-1], z)
        def f(s):
            x = 1 / (1 + s / beta); return sum(c[k] * x ** k for k in range(kmin, K + 1))
        badA = [z for z in [mp.mpf(i) / 200 for i in range(0, 200 * 150)] if P(z) < 0]
        badA += [z for z in [mp.mpf(150) * mp.mpf(1.01) ** i for i in range(400)] if P(z) < 0]
        badB = [s for s in [s0 * mp.mpf(1.0004) ** i for i in range(0, 25000)] if V(s) - f(s) < 0]
        print(f"round {rd}: t = {t:.6f}, f(0) = {float(f0):.6f}, kappa = {float(kap):.6f}, "
              f"bad A {len(badA)}, bad B {len(badB)}", flush=True)
        if not badA and not badB:
            break
        zA += badA[::max(1, len(badA) // 200)]
        sB += badB[::max(1, len(badB) // 200)]
    json.dump({"N": N, "s0": str(s0), "beta": str(beta), "kmin": kmin, "kmax": K,
               "c": [mp.nstr(v, 40) for v in c[kmin:]], "t": float(t), "f0": float(f0)},
              open(out, "w"), indent=1)


if __name__ == "__main__":
    main()
