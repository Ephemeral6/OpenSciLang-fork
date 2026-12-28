"""Independent check of Lenzi et al., Fluids 2023, 8, 34, Eq. (24) and Eq. (29).

Eq. (24) (mu = 2), as printed, with q = 2+eta, nu = (1+eta)/(2+eta), a = q^2 chi t:
  G = 1/(q chi t) (|x||x'|)^{(1+eta)/2} exp(-(|x|^q+|x'|^q)/a)
      * [ I_{-nu}(z) + sgn(x x') I_nu(z) ],   z = 2 (|x||x'|)^{q/2} / a.
"""
import mpmath as mp

mp.mp.dps = 40


def G24(x, xp, eta, chit):
    x, xp, eta, chit = map(mp.mpf, (x, xp, eta, chit))
    q = 2 + eta
    nu = (1 + eta) / q
    a = q**2 * chit
    u, up = abs(x), abs(xp)
    z = 2 * (u * up) ** (q / 2) / a
    pre = (u * up) ** ((1 + eta) / 2) / (q * chit) * mp.exp(-(u**q + up**q) / a)
    if z == 0:
        # limit: (u up)^{(1+eta)/2} I_{-nu}(z) -> (u up)^{nu q/2} (z/2)^{-nu}/Gamma(1-nu)
        return (a ** nu) / (q * chit) * mp.exp(-(u**q + up**q) / a) / mp.gamma(1 - nu)
    s = mp.sign(x * xp)
    return pre * (mp.besseli(-nu, z) + s * mp.besseli(nu, z))


def scan_min(eta, chit, xp, L, n=401):
    vals = []
    for i in range(n):
        x = -L + 2 * L * i / (n - 1)
        vals.append((G24(x, xp, eta, chit), x))
    return min(vals)


print("== 1. Nonnegativity scan of printed Eq. (24) ==")
etas = ["-0.999", "-0.9", "-0.5", "-0.1", "0", "0.5", "1", "3", "10"]
worst = None
for eta in etas:
    for chit in ["0.01", "1", "100"]:
        for xp in ["-2", "-0.3", "0.7", "3"]:
            L = 4 * max(abs(float(xp)), float(mp.mpf(chit) ** (1 / (2 + float(eta)))), 1)
            m, xm = scan_min(eta, chit, xp, L)
            if worst is None or m < worst[0]:
                worst = (m, eta, chit, xp, xm)
            if m < 0:
                print("NEGATIVE", eta, chit, xp, xm, mp.nstr(m, 5))
print("cases:", len(etas) * 3 * 4, "x points per case: 401")
print("global minimum value found:", mp.nstr(worst[0], 5), "at eta,chit,xp,x =", worst[1:])

print("== 1b. identity I_{-nu}-I_nu = (2/pi) sin(nu pi) K_nu, nu in (0,1) ==")
for nu in ["0.001", "0.25", "0.5", "0.9", "0.999"]:
    for z in ["0.01", "1", "30"]:
        nu_, z_ = mp.mpf(nu), mp.mpf(z)
        lhs = mp.besseli(-nu_, z_) - mp.besseli(nu_, z_)
        rhs = 2 / mp.pi * mp.sin(nu_ * mp.pi) * mp.besselk(nu_, z_)
        print(f"nu={nu} z={z} lhs={mp.nstr(lhs, 12)} rel.diff={mp.nstr(abs(lhs - rhs) / rhs, 3)}")

print("== 1c. negative control eta = -1.2 (nu = -0.25), x x' < 0 ==")
for x in ["-0.5", "-1", "-2"]:
    print("x=", x, "xp=1 chit=1 G=", mp.nstr(G24(x, 1, "-1.2", 1), 8))

print("== 2. Total mass of printed Eq. (24) over the real line ==")
for eta, chit, xp in [("-0.9", "1", "1"), ("-0.5", "0.3", "-2"), ("0", "1", "1"),
                      ("0.5", "1", "1"), ("2", "5", "0.4"), ("7", "0.2", "1.5")]:
    f = lambda x: G24(x, xp, eta, chit)
    m = mp.quad(f, [-mp.inf, -abs(mp.mpf(xp)), 0, abs(mp.mpf(xp)), mp.inf])
    print(f"eta={eta} chit={chit} xp={xp}: integral = {mp.nstr(m, 15)}")

print("== 2b. eta = 0 reduces to 2 x Gaussian? ==")
x, xp, chit = mp.mpf("0.37"), mp.mpf("1.1"), mp.mpf("0.8")
gauss = mp.exp(-(x - xp) ** 2 / (4 * chit)) / mp.sqrt(4 * mp.pi * chit)
print("G24/gauss =", mp.nstr(G24(x, xp, 0, chit) / gauss, 15))

print("== 3. PDE residual: dG/dt = chi d/dx(|x|^{-eta} dG/dx), chi = 1 ==")
for eta, xp in [("0.5", "1"), ("-0.6", "-0.7"), ("3", "1.2")]:
    for x in ["0.4", "1.3", "-0.8"]:
        for t in ["0.5", "2"]:
            g = lambda xx, tt: G24(xx, xp, eta, tt)
            lhs = mp.diff(lambda tt: g(mp.mpf(x), tt), mp.mpf(t))
            flux = lambda xx: abs(xx) ** (-mp.mpf(eta)) * mp.diff(lambda y: g(y, mp.mpf(t)), xx)
            rhs = mp.diff(flux, mp.mpf(x))
            print(f"eta={eta} xp={xp} x={x} t={t}: lhs={mp.nstr(lhs, 10)} rel.resid={mp.nstr(abs(lhs - rhs) / abs(lhs), 3)}")

print("== 4. Eq. (29): inverse Laplace of F(s)=1/(s+s^{1-g}(A+B)) ==")


def ml_deriv(n, g, w, terms=400):
    # d^n/dw^n E_g(w) = sum_k (k+n)!/k! w^k / Gamma(1+g(k+n))
    return mp.nsum(lambda k: mp.factorial(k + n) / mp.factorial(k) * w**k / mp.gamma(1 + g * (k + n)), [0, mp.inf])


def fox_H1112(z, a1, b2, g):
    # standard Fox H^{1,1}_{1,2}[z | (a1,1); (0,1),(b2,g)] via residues at poles of Gamma(s):
    # sum_k (-1)^k/k! Gamma(1-a1+k)/Gamma(1-b2+g k) z^k
    return mp.nsum(lambda k: (-1) ** k / mp.factorial(k) * mp.gamma(1 - a1 + k) / mp.gamma(1 - b2 + g * k) * z**k, [0, mp.inf])


mp.mp.dps = 30
for g, A, B, t in [(mp.mpf("0.6"), mp.mpf("0.8"), mp.mpf("0.3"), mp.mpf("1.0")),
                   (mp.mpf("0.9"), mp.mpf("0.5"), mp.mpf("0.2"), mp.mpf("1.5"))]:
    F = lambda s: 1 / (s + s ** (1 - g) * (A + B))
    ref = mp.invertlaplace(F, t, method="talbot")
    closed = mp.nsum(lambda k: (-(A + B) * t**g) ** k / mp.gamma(1 + g * k), [0, mp.inf])
    N = 40
    z = A * t**g
    s_correct = mp.fsum((-1) ** n / mp.factorial(n) * (B * t**g) ** n * ml_deriv(n, g, -z) for n in range(N))
    s_line1 = mp.fsum((-1) ** n / mp.factorial(n) * (B * t**g) ** n * ml_deriv(n, g, +z) for n in range(N))
    s_line2 = mp.fsum((-1) ** n / mp.factorial(n) * (B * t**g) ** n * fox_H1112(z, 0, -g * n, g) for n in range(N))
    s_line2fix = mp.fsum((-1) ** n / mp.factorial(n) * (B * t**g) ** n * fox_H1112(z, -n, -g * n, g) for n in range(N))
    print(f"gamma={g} A={A} B={B} t={t}")
    print("  Talbot inverse          :", mp.nstr(ref, 15))
    print("  E_g(-(A+B)t^g)          :", mp.nstr(closed, 15))
    print("  sum, E^(n)(-A t^g)      :", mp.nstr(s_correct, 15))
    print("  sum, E^(n)(+A t^g) [29a]:", mp.nstr(s_line1, 15))
    print("  sum, H (0,1)       [29b]:", mp.nstr(s_line2, 15))
    print("  sum, H (-n,1)           :", mp.nstr(s_line2fix, 15))
