"""Second, independent root test for a cert2d.py certificate (uses cert2d.build only for the polynomials).
Arb/FLINT complex root isolation (fmpz_poly.complex_roots, certified balls) replaces Descartes bisection:
  (A) q has no real root in [0, inf) and q(0) > 0;   (B) Qs has no real root in [0, 1] and Qs(0) > 0.
A ball counts as 'possibly a real root in the range' unless its imaginary part excludes 0 or its real part
lies outside the range. usage: indep2d.py CERT.json
"""
import sys, json
from flint import fmpq_poly, fmpq, arb
import cert2d

cert = json.load(open(sys.argv[1]))
s, q, H, H0, Q = cert2d.build(cert)
cs = Q.coeffs(); m = 0
while fmpq(cs[m]) == 0:
    m += 1
Qs = fmpq_poly(cs[m:])


def bad_roots(p, lo, hi):
    pi = p.numer()
    out = []
    for z, mult in pi.complex_roots():
        re, im = z.real, z.imag
        if im > 0 or im < 0:            # certified non-real
            continue
        if re < lo or (hi is not None and re > hi):
            continue
        out.append((z, mult))
    return out


ra = bad_roots(q, 0, None); rb = bad_roots(Qs, 0, 1)
okA = q(0) > 0 and not ra; okB = Qs(0) > 0 and not rb
print(f"(A) deg {q.degree()}: q(0) > 0: {q(0) > 0}; balls possibly real in [0, inf): {len(ra)} {[str(z) for z, _ in ra][:3]}")
print(f"(B) deg {Qs.degree()}: Qs(0) > 0: {Qs(0) > 0}; balls possibly real in [0, 1]: {len(rb)} {[str(z) for z, _ in rb][:3]}")
print("INDEPENDENT CHECK", "PASSED" if okA and okB else "FAILED", f"-H(0)/2 = {float(-H0 / 2):.12f}")
