"""Controls for cert2d.py (not part of the proof).
1. closed form of H vs direct quadrature of int_0^inf J0(k r) e^-k k q(k) dk at several r (floats);
2. negative controls: a_0 += 1e-4 (H rises by 1e-4 x^3 everywhere) and removal of the repair terms (eps = 0, rho = []); both must be rejected.
usage: control2d.py CERT.json
"""
import sys, json, copy
from fractions import Fraction
import numpy as np
from scipy.integrate import quad
from scipy.special import j0
import cert2d

cert = json.load(open(sys.argv[1]))
s, q, H, H0, Q = cert2d.build(cert)
from numpy.polynomial import laguerre
from math import factorial
af = [float(Fraction(c)) for c in cert["a"]]; ef = float(Fraction(cert.get("eps", "0")))
D = len(af) - 1
rho = [(int(m), float(Fraction(e))) for m, e in cert.get("rho", [])]
qf = lambda k: (laguerre.lagval(k, af) + ef * sum(k ** m / factorial(m) for m in range(D + 1))
                + sum(e * k ** m / factorial(m) for m, e in rho))
Hc = [float(c) for c in H.coeffs()]
from flint import fmpq
for xs in ["1", "99/100", "24/25", "9/10", "4/5", "3/5", "2/5"]:
    xq = Fraction(xs); x = float(xq); r = np.sqrt(1 / x ** 2 - 1)
    closed = float(H(fmpq(xq.numerator, xq.denominator)))  # exact rational evaluation, then rounded
    num = quad(lambda k: j0(k * r) * np.exp(-k) * k * qf(k), 0, 120, limit=20000, epsabs=1e-13, epsrel=1e-12)[0] \
        + quad(lambda k: j0(k * r) * np.exp(-k) * k * qf(k), 120, 400, limit=20000, epsabs=1e-13)[0]
    print(f"r = {r:4.1f}: closed form H = {closed:.10f}   quadrature = {num:.10f}")
bad = copy.deepcopy(cert); bad["a"][0] = str(Fraction(bad["a"][0]) + Fraction(1, 10000))
print("negative control a_0 += 1e-4:"); ok1, _ = cert2d.check(bad)
bad = copy.deepcopy(cert); bad["eps"] = "0"; bad["rho"] = []
print("negative control: repair terms removed (eps = 0, rho = []):"); ok2, _ = cert2d.check(bad)
print("controls rejected as expected:", (not ok1) and (not ok2))
