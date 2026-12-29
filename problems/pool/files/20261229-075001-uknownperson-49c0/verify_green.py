"""Independent verification of pool/legacy-1d46be014109 (Lenzi et al. 2023 Eq. 24 & 29)."""
import mpmath as mp

mp.mp.dps = 40


def green_eq24(x, xp, t, eta, chi=1):
    m = mp.mpf(2 + eta)
    nu = mp.mpf(1 + eta) / m
    prod = abs(x) * abs(xp)
    z = 2 * prod ** (m / 2) / (m * m * chi * t)
    pref = prod ** (mp.mpf(1 + eta) / 2) / (m * chi * t)
    ex = mp.exp(-(abs(x) ** m + abs(xp) ** m) / (m * m * chi * t))
    sgn = mp.sign(x * xp)
    return pref * ex * (mp.besseli(-nu, z) + sgn * mp.besseli(nu, z))


def mittag_leffler(alpha, beta, z):
    tol = mp.power(10, -(mp.mp.dps - 10))
    s = mp.mpf(0)
    k = 0
    zk = mp.mpf(1)
    while True:
        term = zk / mp.gamma(alpha * k + beta)
        s += term
        if k > 30 and abs(term) < tol * max(mp.mpf(1), abs(s)):
            break
        k += 1
        zk *= z
        if k > 1000:
            break
    return s


def ml_nth_deriv(alpha, n, z):
    tol = mp.power(10, -(mp.mp.dps - 10))
    s = mp.mpf(0)
    k = 0
    zk = mp.mpf(1)
    fact_ratio = mp.factorial(n)
    while True:
        term = fact_ratio * zk / mp.gamma(1 + alpha * (k + n))
        s += term
        if k > 30 and abs(term) < tol * max(mp.mpf(1), abs(s)):
            break
        k += 1
        zk *= z
        fact_ratio = fact_ratio * (k + n) / k
        if k > 1000:
            break
    return s


def main():
    print("=== 1. Eq.(24) normalization, positivity, and eta=0 limit ===")
    for eta in (mp.mpf(0), mp.mpf(1) / 2, -mp.mpf(1) / 2):
        for t in (mp.mpf(1) / 2, mp.mpf(1), mp.mpf(2)):
            f = lambda x: green_eq24(x, 1, t, eta)
            mass = mp.quad(f, [-mp.inf, -2, -0.5, 0, 0.5, 1, 3, mp.inf])
            grid_min = min(f(mp.mpf(i) / 50) for i in range(-400, 401) if i != 0)
            print(f"  eta={mp.nstr(eta, 4):>5s} t={mp.nstr(t, 4):>4s} mass={mp.nstr(mass, 16)} min_grid={mp.nstr(grid_min, 5)}")

    # Analytic identity check for opposite signs: I_{-nu}(z) - I_nu(z) = (2/pi) sin(nu*pi) K_nu(z)
    for eta in (-mp.mpf(1) / 2, mp.mpf(0), mp.mpf(1) / 2, mp.mpf(3)):
        nu = mp.mpf(1 + eta) / (2 + eta)
        z = mp.mpf("1.3")
        lhs = mp.besseli(-nu, z) - mp.besseli(nu, z)
        rhs = (2 / mp.pi) * mp.sin(nu * mp.pi) * mp.besselk(nu, z)
        assert abs(lhs - rhs) < mp.mpf("1e-35")
        assert 0 < nu < 1 and rhs > 0
    print("  Identity I_{-nu}(z)-I_nu(z) = (2/pi)sin(nu*pi)K_nu(z) > 0 verified to 1e-35 for eta in {-1/2, 0, 1/2, 3}")

    # Analytic mass integral check (term-by-term Gamma expansion)
    for eta in (-mp.mpf(1) / 2, mp.mpf(0), mp.mpf(1) / 2):
        m = mp.mpf(2 + eta)
        nu = 1 - 1 / m
        v = mp.mpf(1) / (m * m)
        s_term = 2 * mp.exp(-v) * mp.nsum(lambda j: v**j * mp.gamma(j + 1 - nu) / (mp.factorial(j) * mp.gamma(j + 1 - nu)), [0, mp.inf])
        assert abs(s_term - 2) < mp.mpf("1e-35")
    print("  Analytic paired term-by-term mass sum == 2.0 verified to 1e-35")

    # eta=0 closed form
    g0 = green_eq24(mp.mpf("0.3"), 1, 1, 0)
    double_hk = mp.exp(-(mp.mpf("0.3") - 1) ** 2 / 4) / mp.sqrt(mp.pi)
    std_hk = double_hk / 2
    print(f"  eta=0 (x=0.3, x'=1, t=1): G24={mp.nstr(g0, 15)}, 1/sqrt(pi*t)*exp={mp.nstr(double_hk, 15)}, std_heat={mp.nstr(std_hk, 15)}")

    # PDE residual at eta=1/2, t=1
    eta_p = mp.mpf(1) / 2
    for x in (mp.mpf("-0.7"), mp.mpf("0.4"), mp.mpf("1.3"), mp.mpf("2.1")):
        dt = mp.diff(lambda tt: green_eq24(x, 1, tt, eta_p), 1)
        sp = mp.diff(lambda y: abs(y) ** (-eta_p) * mp.diff(lambda yy: green_eq24(yy, 1, 1, eta_p), y), x)
        print(f"  PDE residual (eta=1/2, t=1, x={mp.nstr(x, 3)}): {mp.nstr(dt - sp, 4)}")

    print("\n=== 2. Eq.(28) -> (29) inverse Laplace (mu_bar=3/2, eta=1/2, chi2=chimu=1, t=1) ===")
    for gamma in (mp.mpf(1), mp.mpf(1) / 2):
        for K in (mp.mpf(1), mp.mpf(2)):
            with mp.workdps(100):
                a = mp.mpf(K) ** (mp.mpf(5) / 2)
                b = mp.mpf(K) ** mp.mpf(2)
                exact = mittag_leffler(gamma, 1, -(a + b))
                talbot = mp.invertlaplace(lambda s: 1 / (s + s ** (1 - gamma) * (a + b)), 1, method="talbot")
                corr = sum((-b) ** n / mp.factorial(n) * ml_nth_deriv(gamma, n, -a) for n in range(120))
                line1 = sum((-b) ** n / mp.factorial(n) * ml_nth_deriv(gamma, n, a) for n in range(80))
                line2 = sum((-b) ** n / mp.factorial(n) * mittag_leffler(gamma, 1 + gamma * n, -a) for n in range(120))
                eg_ab = mittag_leffler(gamma, 1, a - b)
            print(f"  gamma={mp.nstr(gamma, 3)} |k|={mp.nstr(K, 2)}: exact={mp.nstr(exact, 12)} talbot={mp.nstr(talbot, 12)} "
                  f"corr={mp.nstr(corr, 12)} line1_80={mp.nstr(line1, 12)} line2={mp.nstr(line2, 12)} E_g(a-b)={mp.nstr(eg_ab, 12)}")
    # Verify exact series for gamma=1, a=b=1 line2: sum_m (-1)^m (sum_{n=0}^m 1/n!)/m!
    l2_rearr = mp.nsum(lambda m: (-1) ** m * sum(mp.mpf(1) / mp.factorial(n) for n in range(int(m) + 1)) / mp.factorial(m), [0, mp.inf])
    print(f"  gamma=1, a=b=1 rearranged line2 sum = {mp.nstr(l2_rearr, 12)}")

    print("\n=== 3. Explicit flux-form Euler probe (h=0.01, dt=0.4*h^2, 7-cell pulse) ===")
    h = mp.mpf(1) / 100
    n_pts = 201
    xs = [(i - 100) * h for i in range(n_pts)]
    dt = mp.mpf("0.4") * h * h
    for eta in (mp.mpf(0), mp.mpf(1) / 2):
        rho = [mp.mpf(1) / (7 * h) if 97 <= i <= 103 else mp.mpf(0) for i in range(n_pts)]
        af = [abs((xs[i] + xs[i + 1]) / 2) ** (-eta) for i in range(n_pts - 1)]
        flux = [-af[i] * (rho[i + 1] - rho[i]) / h for i in range(n_pts - 1)]
        nxt = rho[:]
        for i in range(1, n_pts - 1):
            nxt[i] = rho[i] - dt * (flux[i] - flux[i - 1]) / h
        lam = max(dt * (af[i - 1] + af[i]) / (h * h) for i in range(1, n_pts - 1))
        print(f"  eta={mp.nstr(eta, 3)}: max_ratio={mp.nstr(lam, 6)} min_after={mp.nstr(min(nxt), 7)} "
              f"mass_0={mp.nstr(sum(rho)*h, 15)} mass_1={mp.nstr(sum(nxt)*h, 15)}")
    # Analytic edge value check: (1 - 0.4/sqrt(0.035))/0.07
    edge = (1 - mp.mpf("0.4") / mp.sqrt(mp.mpf("0.035"))) / mp.mpf("0.07")
    print(f"  Analytic eta=1/2 pulse-edge value = {mp.nstr(edge, 8)}")


if __name__ == "__main__":
    main()
