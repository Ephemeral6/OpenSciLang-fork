"""Independent recomputation of eps(x) of 02e1 Prop. 1 (sharp outer cut-off).

Time averages use the TRUE anomaly nu: <h>_e = (1/pi) int_0^pi h(rho) rho^2 (1-e^2)^(-1/2) dnu,
rho = (1-e^2)/(1+e cos nu).  The t = sin(psi) integral is done in closed form with the regularized
incomplete beta function.  e-model: f(e) prop. e^alpha on [0, EMAX]; 'circ' means e = 0.
Usage: python eps_nu.py out.csv
"""
import sys
import numpy as np
from scipy import integrate, special

EMAX = 0.999
MODELS = [("circ", None), ("uniform", 0.0), ("thermal", 1.0), ("a1.32", 1.32)]
GAMMAS = [-0.5, -1.0, -1.5, -2.0]
XS = [0.001, 0.003, 0.01, 0.03, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9, 1.0]
OPT = dict(epsabs=1e-14, epsrel=1e-11, limit=400)


def tavg(h, e, x=None):
    """time average of h(rho) over one orbit, breakpoint where rho = x."""
    if e == 0.0:
        return h(1.0)
    c = np.sqrt(1 - e * e)
    def integrand(nu):
        rho = (1 - e * e) / (1 + e * np.cos(nu))
        return h(rho) * rho * rho / c
    pts = []
    if x is not None and (1 - e) < x < (1 + e):
        cosnu = ((1 - e * e) / x - 1) / e
        pts.append(np.arccos(np.clip(cosnu, -1, 1)))
    # apocentre spike for large e: add a breakpoint near pi
    if e > 0.9:
        pts.append(np.pi - 4 * np.sqrt(1 - e))
    pts = sorted(p for p in pts if 0 < p < np.pi)
    edges = [0.0] + pts + [np.pi]
    tot = 0.0
    for lo, hi in zip(edges[:-1], edges[1:]):
        tot += integrate.quad(integrand, lo, hi, **OPT)[0]
    return tot / np.pi


def eavg(fun, alpha, upper=EMAX):
    """E_f[fun(e)] with f prop. e^alpha on [0,EMAX], optionally truncated at 'upper' (indicator)."""
    if alpha is None:
        return fun(0.0) if upper >= 0 else 0.0
    norm = EMAX ** (1 + alpha) / (1 + alpha)
    up = min(upper, EMAX)
    if up <= 0:
        return 0.0
    pts = [p for p in (0.9, 0.99) if p < up]
    edges = [0.0] + pts + [up]
    tot = 0.0
    for lo, hi in zip(edges[:-1], edges[1:]):
        tot += integrate.quad(lambda e: e ** alpha * fun(e), lo, hi, **OPT)[0]
    return tot / norm


def main(out):
    rows = []
    for name, alpha in MODELS:
        for gam in GAMMAS:
            beta = -(1 + gam)
            k = 1 - gam
            J = 0.5 * special.beta(k / 2, 0.5)
            Wb = eavg(lambda e: tavg(lambda r: r ** beta, e), alpha)
            S = eavg(lambda e: 1 / np.sqrt(1 - e * e), alpha)
            for x in XS:
                num = eavg(lambda e: tavg(
                    lambda r: r ** beta * special.betainc(k / 2, 0.5, min(1.0, x / r) ** 2), e, x), alpha)
                eps = num / Wb
                Slow = eavg(lambda e: 1 / np.sqrt(1 - e * e), alpha, upper=1 - x)
                up = x ** k * S / Wb
                lo = x ** k * Slow / (k * J * Wb)
                asym = x ** k * S / (k * J * Wb)
                rows.append((name, gam, x, eps, lo, up, S / Wb, eps / asym, up / lo if lo > 0 else np.inf))
                print(name, gam, x, f"{eps:.10g}", lo <= eps * (1 + 1e-9), eps <= up * (1 + 1e-9), flush=True)
    with open(out, "w") as fh:
        fh.write("model,gamma,x,eps,lower,upper,upper_const,eps_over_asym,upper_over_lower\n")
        for r in rows:
            fh.write(",".join([r[0], f"{r[1]}", f"{r[2]}"] + [f"{v:.12g}" for v in r[3:]]) + "\n")


if __name__ == "__main__":
    main(sys.argv[1])
