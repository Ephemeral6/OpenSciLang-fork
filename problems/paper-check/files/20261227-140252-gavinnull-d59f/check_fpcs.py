# Independent check of Giesel & Vetter, Universe 7 (2021) 442, Sec. 3.1-3.2.
# Part A: Laskin Mittag-Leffler coherent states, <H~>, <H~^2>, variance (paper Eqs. 46-48).
# Part B: resolution-of-identity diagonal coefficients c_n for the weight printed in the paper
#         and for the weight obtained by redoing the change of variables.
# Units: hbar*omega0 = 1, so E0 = |varsigma|^2 and H~ = n + 1/2.
from mpmath import mp, mpf, gamma, sqrt, pi, quad, inf, factorial, nsum, diff

mp.dps = 40


def ml_deriv(n, mu, z, kmax=4000):
    # n-th derivative of E_mu(z) = sum_k z^k / Gamma(mu k + 1)
    s = mpf(0)
    for k in range(n, kmax):
        t = gamma(k + 1) / gamma(k - n + 1) * z ** (k - n) / gamma(mu * k + 1)
        s += t
        if k > n + 50 and abs(t) < mpf(10) ** (-mp.dps):
            break
    return s


print("Part A: moments of P(n) = u^n/n! E_mu^(n)(-u), u = mu |s|^(2 mu)")
for mu in [mpf("0.3"), mpf("0.5"), mpf("0.75"), mpf(1)]:
    for s2 in [mpf("0.5"), mpf(2), mpf(5)]:
        mp.dps = 60
        u = mu * s2 ** mu
        P = [u ** n / factorial(n) * ml_deriv(n, mu, -u) for n in range(120)]
        norm = sum(P)
        m1 = sum(n * p for n, p in enumerate(P))
        m2 = sum(n * n * p for n, p in enumerate(P))
        H = m1 + mpf(1) / 2
        H2 = m2 + m1 + mpf(1) / 4
        var = H2 - H ** 2
        v = mu * s2 ** mu / gamma(mu + 1)  # mu E0^mu / Gamma(mu+1)
        K = sqrt(pi) * gamma(mu + 1) / (2 ** (2 * mu - 1) * gamma(mu + mpf(1) / 2))
        H_46 = v + mpf(1) / 2
        H2_47 = 2 * v + v ** 2 * K + mpf(1) / 4
        var_48 = v + v ** 2 * (K - 1)
        print(f"mu={float(mu):.2f} |s|^2={float(s2):.1f} norm-1={float(norm-1):.1e} "
              f"rel.err H(46)={float((H-H_46)/H_46):.1e} H2(47)={float((H2-H2_47)/H2_47):.1e} "
              f"var(48)={float((var-var_48)/var_48):.1e}")
mp.dps = 40
for mu in [mpf("0.5"), mpf("0.75"), mpf(1)]:
    K = sqrt(pi) * gamma(mu + 1) / (2 ** (2 * mu - 1) * gamma(mu + mpf(1) / 2))
    print(f"mu={float(mu)}: K = {float(K):.6f}, 2Gamma(mu+1)^2/Gamma(2mu+1) = "
          f"{float(2*gamma(mu+1)**2/gamma(2*mu+1)):.6f}, large-E0 var/<H>^2 -> K-1 = {float(K-1):.6f}")

print()
print("Part B: c_n = (1/n!) int_0^inf drho rho^(2 mu n + 1) exp(-rho^(2 mu)) W(rho^2)")
print("(radial integrand as in the paper's third line of the proof, after Bohr averaging)")


def c_n(n, mu, W):
    f = lambda r: r ** (2 * mu * n + 1) * mp.e ** (-r ** (2 * mu)) * W(r * r)
    return quad(f, [0, 1, 4, 20, inf]) / factorial(n)


weights = {
    "printed W(rho^2)=(2/mu)(rho^2)^((mu-1)/mu)": lambda mu: (lambda x: 2 / mu * x ** ((mu - 1) / mu)),
    "printed W(y)=2y/(mu y^(1/mu)) at y=rho^(2mu)": lambda mu: (lambda x: 2 * x ** mu / (mu * (x ** mu) ** (1 / mu))),
    "rederived W(rho^2)=2 mu (rho^2)^(mu-1)": lambda mu: (lambda x: 2 * mu * x ** (mu - 1)),
}
for mu in [mpf("0.6"), mpf("0.75"), mpf(1)]:
    for name, Wf in weights.items():
        vals = [c_n(n, mu, Wf(mu)) for n in range(5)]
        s = (2 * mu - 1) / mu ** 2
        closed = [gamma(n + s) / (mu ** 2 * factorial(n)) for n in range(5)] if name.startswith("printed W(rho") else None
        print(f"mu={float(mu):.2f} {name}: " + " ".join(f"{float(x):.10f}" for x in vals))
        if closed:
            print(f"      closed form Gamma(n+(2mu-1)/mu^2)/(mu^2 n!): " + " ".join(f"{float(x):.10f}" for x in closed))
mu = mpf("0.5")
print("mu=0.50 printed W(rho^2): exponent s=(2mu-1)/mu^2 = 0, c_0 integral diverges at rho->0; c_n = 4/n for n>=1:",
      " ".join(f"{float(c_n(n, mu, weights['printed W(rho^2)=(2/mu)(rho^2)^((mu-1)/mu)'](mu))):.10f}" for n in range(1, 5)))
print("Convergence of c_n for the printed W(rho^2): integrand ~ rho^(2 mu n + 1 + 2(mu-1)/mu) at rho->0,")
print("finite iff n + (2mu-1)/mu^2 > 0.")
for mu in [mpf("0.3"), mpf("0.5"), mpf("0.6")]:
    s = (2 * mu - 1) / mu ** 2
    print(f"  mu={float(mu)}: s={float(s):.4f}; divergent for n in", [n for n in range(10) if n + s <= 0])
print("Literal reading of the measure (d rho W, no extra rho), mu=1, W=2: c_n = Gamma(n+1/2)/n! =",
      " ".join(f"{float(quad(lambda r: r**(2*n) * mp.e**(-r*r) * 2, [0, inf]) / factorial(n)):.6f}" for n in range(4)))
print("mu=0.50 rederived W:", " ".join(f"{float(c_n(n, mu, weights['rederived W(rho^2)=2 mu (rho^2)^(mu-1)'](mu))):.10f}" for n in range(5)))
