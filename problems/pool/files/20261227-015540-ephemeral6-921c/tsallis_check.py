"""Independent check of Lu Wei, Entropy 21, 539 (2019): domain of the Tsallis
variance formula. Self-written; uses only mpmath/numpy.

Parts
 A. Paper formulas (20), (21), (62)-(65), (61) typed from the published PDF.
 B. Independent fixed-trace integrals for m = 2 (1-D) and m = 3 (2-D).
 C. Analytic (Beta-function) continuation of the m = 2 integrals.
 D. Truncation scan: growth exponent of E_f[T^2] restricted to lambda_min >= eps.
 E. Error injection (negative controls).
 F. Monte Carlo of random pure states (run separately with --mc).
"""
import sys
import mpmath as mp

mp.mp.dps = 30
G = mp.gamma


# ---------------- A. paper formulas ----------------
def EgL_m2(n, q):            # Eq. (62)
    return (q**2 + q + 2*n - 2) / mp.factorial(n - 1) * G(q + n - 1)


def EgL2_m2(n, q, inject=False):   # Eq. (63)
    c = 2*q**2 + q + n - 1 + (1 if inject else 0)
    return 2 / mp.factorial(n - 1) * (G(q + n - 1) * G(q + n) / mp.factorial(n - 2)
                                      + c * G(2*q + n - 1))


def EgL_m3(n, q):            # Eq. (64)
    return (6*n*(q**2 + q - 3) + (q - 2)*(q - 1)*(q + 2)*(q + 3) + 6*n**2) \
        / (2*mp.factorial(n - 1)) * G(q + n - 2)


def EgL2_m3(n, q):           # Eq. (65)
    a = (6*n*(q**2 + q - 3) + q**4 + 4*q**3 - 7*q**2 - 10*q + 12 + 6*n**2) \
        / (mp.factorial(n - 1)*mp.factorial(n - 2)) * G(q + n - 2) * G(q + n - 1)
    b = (3*n*(4*q**2 + 2*q - 3) + 8*q**4 + 8*q**3 - 14*q**2 - 8*q + 6 + 3*n**2) \
        / mp.factorial(n - 1) * G(2*q + n - 2)
    return a + b


def moments_from_paper(m, n, q, inject=False):
    """Eqs. (20), (21): E_f[T], E_f[T^2], V_f[T]."""
    if m == 2:
        L1, L2 = EgL_m2(n, q), EgL2_m2(n, q, inject)
    else:
        L1, L2 = EgL_m3(n, q), EgL2_m3(n, q)
    mn = m*n
    ET = (1 - G(mn)/G(mn + q)*L1) / (q - 1)
    ET2 = (1 - 2*G(mn)/G(mn + q)*L1 + G(mn)/G(mn + 2*q)*L2) / (q - 1)**2
    return ET, ET2, ET2 - ET**2, L1, L2


def var_q2(m, n):            # Eq. (61)
    return mp.mpf(2*(m*m - 1)*(n*n - 1)) / ((m*n + 1)**2*(m*n + 2)*(m*n + 3))


# ---------------- B. independent fixed-trace integrals ----------------
def T_of(lams, q):
    return (1 - sum(l**q for l in lams)) / (q - 1)


def m2_density(n):
    # unordered x = lambda_1 in [0,1]; Eq. (2) with c = (n-1)!(n-2)!, ordered->unordered 1/2
    C = G(2*n) / (mp.factorial(n - 1)*mp.factorial(n - 2)) / 2
    return lambda x: C*(2*x - 1)**2*(x*(1 - x))**(n - 2)


def m2_moments_int(n, q, eps=0):
    p = m2_density(n)
    a, b = mp.mpf(eps), 1 - mp.mpf(eps)
    pts = [a, mp.mpf(1)/2, b]
    norm = mp.quad(p, pts)
    e1 = mp.quad(lambda x: p(x)*T_of([x, 1 - x], q), pts)
    e2 = mp.quad(lambda x: p(x)*T_of([x, 1 - x], q)**2, pts)
    return norm, e1, e2


def m3_moments_int(n, q):
    # lambda = (u, (1-u)v, (1-u)(1-v)), Jacobian (1-u); unordered factor 1/3!
    c = mp.factorial(n - 1)*mp.factorial(n - 2)*mp.factorial(n - 3)*2
    C = G(3*n)/c/6

    def dens(u, v):
        l1, l2, l3 = u, (1 - u)*v, (1 - u)*(1 - v)
        return C*((l1 - l2)*(l1 - l3)*(l2 - l3))**2*(l1*l2*l3)**(n - 3)*(1 - u), (l1, l2, l3)

    def f(k):
        def g(u, v):
            d, ls = dens(u, v)
            return d*(T_of(ls, q)**k if k else 1)
        return g
    mp.mp.dps = 15
    out = [mp.quad(f(k), [0, 1], [0, 1]) for k in (0, 1, 2)]
    mp.mp.dps = 30
    return out


# ---------------- C. Beta continuation (m = 2) ----------------
def m2_beta_continuation(n, q):
    """E_f[T], E_f[T^2] as meromorphic functions of q, by expanding (2x-1)^2 and
    using B(a,b) for every monomial x^a (1-x)^b, continued in q."""
    C = G(2*n)/(mp.factorial(n - 1)*mp.factorial(n - 2))/2
    B = mp.beta
    k = n - 2

    def I(a, b):   # int_0^1 x^a (1-x)^b (2x-1)^2 dx, continued
        return 4*B(a + 3, b + 1) - 4*B(a + 2, b + 1) + B(a + 1, b + 1)
    # sum lambda^q terms; by symmetry x<->1-x
    S1 = 2*I(k + q, k)                          # E sum lam^q   (unnormalised)
    S2 = 2*I(k + 2*q, k) + 2*I(k + q, k + q)    # E (sum lam^q)^2
    norm = I(k, k)
    S1, S2 = C*S1, C*S2
    ET = (C*norm - S1)/(q - 1)
    ET2 = (C*norm - 2*S1 + S2)/(q - 1)**2
    return C*norm, ET, ET2, ET2 - ET**2


# ---------------- D. truncation scan ----------------
def growth_exponent(n, q, eps_list):
    vals = [m2_moments_int(n, q, e)[2] for e in eps_list]
    sl = []
    for (e0, v0), (e1, v1) in zip(zip(eps_list, vals), zip(eps_list[1:], vals[1:])):
        # fit v = A + B eps^s on successive differences is unstable; use local log slope of v
        sl.append(mp.log(v1/v0)/mp.log(e1/e0))
    return vals, sl


def main():
    out = []
    P = out.append
    P("== A/B: positive controls in the convergent region (m = 2) ==")
    for n, q in [(2, 2), (2, 0.5), (2, -0.3), (2, -0.45), (3, -0.6), (3, -0.3), (3, 0.5), (4, -0.9)]:
        q = mp.mpf(q)
        ETp, ET2p, Vp, _, _ = moments_from_paper(2, n, q)
        nrm, e1, e2 = m2_moments_int(n, q)
        rel = abs((e2 - e1**2) - Vp)/abs(Vp)
        P(f"m=2 n={n} q={mp.nstr(q,4):>6}: norm={mp.nstr(nrm,12)} V_paper={mp.nstr(Vp,12)} "
          f"V_int={mp.nstr(e2-e1**2,12)} rel={mp.nstr(rel,3)}")
    P(f"Eq.(61) m=n=2 q=2: {mp.nstr(var_q2(2,2),15)} ; via (62)/(63): "
      f"{mp.nstr(moments_from_paper(2,2,mp.mpf(2))[2],15)}")

    P("\n== B: positive control m = n = 3 (2-D integral, dps 15) ==")
    for q in [0.5, -0.3]:
        q = mp.mpf(q)
        ETp, ET2p, Vp, _, _ = moments_from_paper(3, 3, q)
        nrm, e1, e2 = m3_moments_int(3, q)
        P(f"m=n=3 q={q}: norm={mp.nstr(nrm,10)} V_paper={mp.nstr(Vp,10)} V_int={mp.nstr(e2-e1**2,10)} "
          f"rel={mp.nstr(abs(e2-e1**2-Vp)/abs(Vp),3)}")
    P(f"Eq.(61) m=n=3 q=2: {mp.nstr(var_q2(3,3),12)} ; via (64)/(65): "
      f"{mp.nstr(moments_from_paper(3,3,mp.mpf(2))[2],12)}")

    P("\n== Target point m = n = 2, q = -3/4: formal values of the printed formulas ==")
    q = mp.mpf(-3)/4
    ET, ET2, V, L1, L2 = moments_from_paper(2, 2, q)
    closed = G(mp.mpf(1)/4)**2/2 - mp.mpf(11)/2*mp.sqrt(mp.pi)
    P(f"E_g[L]   (62) = {mp.nstr(L1,12)}")
    P(f"E_g[L^2] (63) = {mp.nstr(L2,12)} ; Gamma(1/4)^2/2 - (11/2)sqrt(pi) = {mp.nstr(closed,12)}")
    P(f"E_f[T] = {mp.nstr(ET,12)}  E_f[T^2] formal = {mp.nstr(ET2,12)}  V_f formal = {mp.nstr(V,12)}")
    nb, bET, bET2, bV = m2_beta_continuation(2, q)
    P(f"Beta continuation: norm={mp.nstr(nb,12)} E_f[T]={mp.nstr(bET,12)} E_f[T^2]={mp.nstr(bET2,12)} V={mp.nstr(bV,12)}")
    nrm, e1, _ = m2_moments_int(2, q)
    P(f"Direct integral of E_f[T] (converges): {mp.nstr(e1,12)}")

    P("\n== Beta continuation equals paper formula as a function of q (m=2) ==")
    for n in (2, 3, 5):
        for qq in (-0.95, -0.75, -0.6, 0.3, 1.7):
            qq = mp.mpf(qq)
            d = moments_from_paper(2, n, qq)[2] - m2_beta_continuation(n, qq)[3]
            P(f"n={n} q={qq}: V_paper - V_beta = {mp.nstr(d,3)}")

    P("\n== D: truncation scan  E_f[T^2 ; eps < x < 1-eps]  ==")
    eps_list = [mp.mpf(10)**(-k) for k in range(3, 9)]
    for n, q, lab in [(2, -0.75, "target: n-m+2q+1 = -1/2"), (2, -0.6, "n-m+2q+1 = -0.2"),
                      (2, -0.45, "control q>-1/2: should converge"),
                      (3, -0.75, "control m=2,n=3 (n-m+2q+1 = +1/2): converges")]:
        vals, sl = growth_exponent(n, mp.mpf(q), eps_list)
        P(f"n={n} q={q} [{lab}]")
        for e, v in zip(eps_list, vals):
            P(f"   eps={mp.nstr(e,2):>6}  E2={mp.nstr(v,10)}")
        P("   local log-slope d ln E2 / d ln eps: " + ", ".join(mp.nstr(s, 4) for s in sl))

    P("\n== m = n = 3, q = -3/4: formal values of (64),(65) ==")
    ET, ET2, V, L1, L2 = moments_from_paper(3, 3, q)
    P(f"E_g[L]={mp.nstr(L1,12)} E_g[L^2]={mp.nstr(L2,12)} E_f[T]={mp.nstr(ET,12)} "
      f"E_f[T^2]={mp.nstr(ET2,12)} V_f={mp.nstr(V,12)}")
    # what does the record's -641.67557 correspond to?
    mn = 9
    P(f"Gamma(mn)/Gamma(mn+2q)*E_g[L^2] = {mp.nstr(G(mn)/G(mn+2*q)*L2,12)}")
    P(f"E_f[(sum lam^q)^2] formal = {mp.nstr(G(mn)/G(mn+2*q)*L2,12)}")

    P("\n== E: error injection ==")
    for n, qq in [(2, 0.5), (3, -0.3)]:
        qq = mp.mpf(qq)
        Vbad = moments_from_paper(2, n, qq, inject=True)[2]
        nrm, e1, e2 = m2_moments_int(n, qq)
        P(f"injected (63) coefficient +1, n={n} q={qq}: V_bad={mp.nstr(Vbad,10)} V_int={mp.nstr(e2-e1**2,10)} "
          f"rel={mp.nstr(abs(Vbad-(e2-e1**2))/abs(e2-e1**2),3)}  -> detected={abs(Vbad-(e2-e1**2))/abs(e2-e1**2)>1e-6}")
    P("wrong criterion 'finite iff q>-1' predicts finite at (2,2,-0.75); scan above shows log-slope ~ -1/2 -> rejected")
    print("\n".join(out))


def mc(seed=12345):
    import numpy as np
    rng = np.random.default_rng(seed)
    res = []
    for q in (-0.75, -0.3):
        for N in (10**4, 10**5, 10**6, 10**7):
            tot = 0.0; tot2 = 0.0; mx = 0.0; done = 0
            while done < N:
                b = min(10**6, N - done)
                Y = rng.standard_normal((b, 2, 2)) + 1j*rng.standard_normal((b, 2, 2))
                W = Y @ np.conj(np.transpose(Y, (0, 2, 1)))
                tr = np.real(W[:, 0, 0] + W[:, 1, 1])
                det = np.real(W[:, 0, 0]*W[:, 1, 1] - W[:, 0, 1]*W[:, 1, 0])/tr**2
                s = np.sqrt(np.clip(1 - 4*det, 0, None))
                l1, l2 = (1 + s)/2, (1 - s)/2
                l2 = np.maximum(l2, 1e-300)
                T = (1 - l1**q - l2**q)/(q - 1)
                tot += T.sum(); tot2 += (T*T).sum(); mx = max(mx, T.max()); done += b
            mean = tot/N; var = tot2/N - mean**2
            res.append(f"q={q} N={N:>8}: mean={mean:.6f} samplevar={var:.4f} maxT={mx:.2f}")
    print("\n".join(res))


if __name__ == "__main__":
    if "--mc" in sys.argv:
        mc()
    else:
        main()
