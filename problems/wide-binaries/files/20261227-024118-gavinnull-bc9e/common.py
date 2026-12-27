"""Motion bounds D, D0, J, J_i re-derived from EDR3 inputs, following the formulas
stated in wide-rv-bounds/methods.md sections 3 and 5. GavinNull with Claude Opus 5.5, CC BY 4.0."""
import csv
import math

A = 648000000 / math.pi
K = 149597870700 / (1000 * 31557600)
GS = 132712440018e9 / (149597870700e6)
TAU = 6 / K


def mass(g):
    return 10 ** (3.129 - 1.5406 * g + 0.27513 * g**2 - 0.021661 * g**3 + 0.0005991 * g**4)


def unit(ra, dec):
    a, d = math.radians(ra), math.radians(dec)
    return (math.cos(d) * math.cos(a), math.cos(d) * math.sin(a), math.sin(d))


def ceil6(x):
    return math.ceil((x + 1e-8) * 1e6) / 1e6


def load_sample(path):
    with open(path, encoding="utf-8") as f:
        return {int(r["row1"]): r for r in csv.DictReader(f)}


def bounds(s, n=8, lam=2.0, relax=True):
    f = lambda k, i: float(s[k + str(i)])
    S = math.dist(unit(f("ra", 1), f("dec", 1)), unit(f("ra", 2), f("dec", 2))) / 2
    eps = 0.0
    if relax:
        eps = sum(n * f("ra_error", i) / math.cos(math.radians(f("dec", i))) + n * f("dec_error", i)
                  for i in (1, 2)) / (2 * A)
    pp = [f("parallax", i) + n * f("parallax_error", i) for i in (1, 2)]
    pm = [f("parallax", i) - n * f("parallax_error", i) for i in (1, 2)]
    Mp = sum(mass(f("phot_g_mean_mag", i) + 5 * math.log10(pm[i - 1] / 100)
                  - 2.5 * math.log10(1 + n / f("phot_g_mean_flux_over_error", i))) for i in (1, 2))
    sm = A * (S - eps) * sum(1 / p for p in pp)
    C = math.sqrt(1 - (S + eps) ** 2)
    T = (S + eps) / C * sum(
        K * (math.hypot(f("pmra", i), f("pmdec", i)) + n * math.hypot(f("pmra_error", i), f("pmdec_error", i)))
        / pm[i - 1] for i in (1, 2))
    D = T + math.sqrt(2 * GS * lam * Mp / sm) / C
    W = GS * lam * Mp
    rs = sm - TAU * math.sqrt(4 * W / sm)
    assert rs > sm / 2
    Ast = TAU * W / rs**2
    Bi = [TAU * 1e6 / (A / p - 1000 * TAU) for p in pp]
    J = Ast + sum(Bi)
    return dict(S=S, eps=eps, M_plus=Mp, s_minus=sm, T=T, D=D, r_star=rs, A_star=Ast, B1=Bi[0], B2=Bi[1],
                J=J, J1=Ast + Bi[0], J2=Ast + Bi[1], D_r=ceil6(D), J_r=ceil6(J),
                J1_r=ceil6(Ast + Bi[0]), J2_r=ceil6(Ast + Bi[1]))


def D0(s):
    return bounds(s, 5, 1.1, False)["D"]
