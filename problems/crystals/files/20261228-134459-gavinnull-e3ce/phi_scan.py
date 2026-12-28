"""Numerical scan (not a proof): Blichfeldt functional of the R36 dual measure.

Phi(s) = b(s) + lam' * [ (nu_c * b)(s) + rho_out * (1_{|x|>cR} * b)(s) ],
b(z) = (1 - |z|^2/Rb^2)_+, Rb = a/sqrt(2).  Prints max_{s>0} Phi for several a.
usage: python phi_scan.py cert-R36.json
"""
import json, math, sys
from fractions import Fraction as Fr
import numpy as np

d = json.load(open(sys.argv[1]))
R = Fr(d['R']); D = Fr(d['D']); lam = Fr(d['lam']); h = Fr(d['h'])
radii = [Fr(x) for x in d['radii']]; w = [Fr(x) for x in d['weights']]
be = [Fr(x) for x in d['ramp_ends']]; ac = [Fr(x) for x in d['ramp_coef']]


def A(n):
    s = sum(wi * ri ** -n for wi, ri in zip(w, radii))
    s += sum(a * 2 / h * ((b - h) ** (2 - n) - b ** (2 - n)) / (n - 2) for a, b in zip(ac, be))
    return s + D * R ** (3 - n) / (n - 3)


c = (float(A(12)) / float(A(6))) ** (1 / 6)
lamp = float(lam / (1 - Fr(29999, 10 ** 12)))
hf = float(h); Rc = float(R) * c
rho_out = float(D) / (4 * math.pi * c ** 3)


def phi(a, ds=1e-4, smax=None):
    Rb = a / math.sqrt(2)
    smax = smax or Rc + Rb + 0.5
    s = np.arange(ds, smax, ds)
    out = np.where(s < Rb, 1 - s * s / Rb ** 2, 0.0)
    acc = np.zeros_like(s)

    def P(u):  # antiderivative of Rb^2/4 - q(|u|), q(u) = u^2/2 - u^4/(4 Rb^2)
        return Rb * Rb * u / 4 - u ** 3 / 6 + u ** 5 / (20 * Rb * Rb)

    def qf(u):
        return u * u / 2 - u ** 4 / (4 * Rb * Rb)
    for wi, ri in zip(w, radii):
        r = float(ri) * c
        m = np.abs(s - r) < Rb
        acc[m] += float(wi) * (Rb * Rb / 4 - qf(np.abs(s[m] - r))) / (2 * s[m] * r)
    for aj, bj in zip(ac, be):
        lo = float(bj - h) * c; hi = float(bj) * c
        i0 = max(0, int((lo - Rb) / ds) - 2); i1 = min(len(s), int((hi + Rb) / ds) + 3)
        ss = s[i0:i1]
        u0 = np.clip(lo - ss, -Rb, Rb); u1 = np.clip(hi - ss, -Rb, Rb)
        acc[i0:i1] += float(aj) * (P(u1) - P(u0)) / (c * c * hf * ss)
    # outer uniform density beyond Rc: radial mass 4 pi r^2 rho_out dr, kernel (Rb^2/4-q)/(2 s r)
    i0 = max(0, int((Rc - Rb) / ds) - 2)
    ss = s[i0:]
    lo = np.maximum(Rc, ss - Rb); hi = ss + Rb
    # integral of 4 pi r^2 rho (Rb^2/4 - q(|r-s|)) /(2 s r) dr = (2 pi rho / s) int r (...) dr
    # numeric quadrature (smooth integrand)
    tt = np.linspace(0, 1, 401)
    rr = lo[:, None] + (hi - lo)[:, None] * tt[None, :]
    f = rr * (Rb * Rb / 4 - qf(np.abs(rr - ss[:, None])))
    integ = np.trapezoid(f, rr, axis=1)
    acc[i0:] += 2 * math.pi * rho_out * integ / ss
    tot = out + lamp * acc
    k = int(np.argmax(tot))
    return s, tot, k


if __name__ == '__main__':
    print('c =', c, ' lam\' =', lamp, ' rho_out =', rho_out, ' support min =', float(min(radii)) * c)
    for a in [0.738863, 0.80, 0.85, 0.90, 0.903, 0.93, 0.95, 0.97, 0.9744]:
        s, tot, k = phi(a)
        # max away from the origin region where Phi = b(s) <= 1 exactly
        sel = s >= float(min(radii)) * c - a / math.sqrt(2)
        k2 = int(np.argmax(np.where(sel, tot, -1)))
        print(f'a={a:.6f} Rb={a/math.sqrt(2):.6f}  max Phi(s>=rmin-Rb)={tot[k2]:.6f} at s={s[k2]:.4f}')
