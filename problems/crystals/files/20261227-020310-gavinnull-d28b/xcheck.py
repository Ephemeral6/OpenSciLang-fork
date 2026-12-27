"""Independent cross-check of the R6 dual data used in record 20261226-151820-uknownperson-5100.

Reads dual-R6.json (record 20261226-123952-uknownperson-7813) and the first two fields (A, n)
of each shell and D from DualData.lean (record 5100), then with exact fractions:
  * compares n with the json radii and A with lam*w*q/n, D with lam*D0 (lam = 499323/500000);
  * recomputes the certificate value with the scale c = 1000469/1000000 (DualNumber.lean)
    and with the alternative scale 6400/6397 (Strengthen.lean);
  * computes the optimal value -lam' A6^2/(2 A12) for the 5100 data;
  * scans F(k) = 1 + sum w_i sinc(k r_i) - D (sin kR - kR cos kR)/k^3 numerically (mpmath, 30 digits)
    for the 5100 data, to locate its minimum (non-rigorous).
Usage: python xcheck.py dual-R6.json DualData.lean
"""
import json, re, sys
from fractions import Fraction as Fr
import mpmath as mp

js = json.load(open(sys.argv[1], encoding='utf-8'))
q = js['common_denominator']
r0 = js['shell_radius_numerators']; w0 = js['shell_weight_numerators']; D0 = js['D_numerator']
txt = open(sys.argv[2], encoding='utf-8').read()
Dl = int(re.search(r'def D : ℤ := (\d+)', txt).group(1))
sh = [(int(a), int(n)) for a, n in re.findall(r'⟨(\d+), (\d+),', txt)]
lam = Fr(499323, 500000)
print('shells', len(sh), 'json', len(r0))
assert [n for _, n in sh] == r0, 'radii differ'
dev = [Fr(A) - lam * w * q / n for (A, n), w in zip(sh, w0)]
print('radii identical; max |A - lam*w*q/n| =', float(max(abs(x) for x in dev)))
print('D =', Dl, ' lam*D0 =', float(lam * D0), ' diff', float(Dl - lam * D0))
# weights of the 5100 measure
W = [Fr(A * n, q * q) for A, n in sh]; Rr = [Fr(n, q) for _, n in sh]; DD = Fr(Dl, q); R = 6
relw = [float(Wi / (lam * Fr(w, q)) - 1) for Wi, w in zip(W, w0)]
print('relative weight deviation from lam*w: min %.3e max %.3e' % (min(relw), max(relw)))
c = Fr(1000469, 1000000)
val = sum(Wi * (1 / (c ** 12 * ri ** 12) - 2 / (c ** 6 * ri ** 6)) for Wi, ri in zip(W, Rr)) \
    + DD * (1 / (c ** 12 * 9 * 6 ** 9) - 2 / (c ** 6 * 3 * 6 ** 3))
print('value(c) / 2 =', float(val / 2), ' <= -8.941643 :', val <= -2 * Fr(8941643, 10 ** 6),
      ' <= -8.941644 :', val <= -2 * Fr(8941644, 10 ** 6))
c2 = Fr(6400, 6397)
val2 = sum(Wi * (1 / (c2 ** 12 * ri ** 12) - 2 / (c2 ** 6 * ri ** 6)) for Wi, ri in zip(W, Rr)) \
    + DD * (1 / (c2 ** 12 * 9 * 6 ** 9) - 2 / (c2 ** 6 * 3 * 6 ** 3))
print('value(6400/6397) / 2 =', mp.nstr(mp.mpf(val2.numerator) / val2.denominator / 2, 18),
      ' <= -8.941643688036 :', val2 <= -2 * Fr(8941643688036, 10 ** 12),
      ' <= -8.941643688037 :', val2 <= -2 * Fr(8941643688037, 10 ** 12))
A6 = sum(Wi / ri ** 6 for Wi, ri in zip(W, Rr)) + DD / (3 * 6 ** 3)
A12 = sum(Wi / ri ** 12 for Wi, ri in zip(W, Rr)) + DD / (9 * 6 ** 9)
print('optimal-c value -A6^2/(2 A12) =', mp.nstr(mp.mpf(-(A6 ** 2 / (2 * A12)).numerator) / (A6 ** 2 / (2 * A12)).denominator, 15),
      ' c_opt =', mp.nstr(mp.root(mp.mpf(A12.numerator) / A12.denominator * A6.denominator / A6.numerator, 6), 12))
# the 7813 value for comparison (exact lam * data)
w7 = [lam * Fr(w, q) for w in w0]; D7 = lam * Fr(D0, q)
B6 = sum(wi / ri ** 6 for wi, ri in zip(w7, Rr)) + D7 / (3 * 6 ** 3)
B12 = sum(wi / ri ** 12 for wi, ri in zip(w7, Rr)) + D7 / (9 * 6 ** 9)
print('7813 value -lam A6^2/(2A12) =', mp.nstr(mp.mpf(-(B6 ** 2 / (2 * B12)).numerator) / (B6 ** 2 / (2 * B12)).denominator, 15))

mp.mp.dps = 30
Wm = [mp.mpf(x.numerator) / x.denominator for x in W]; Rm = [mp.mpf(n) / q for _, n in sh]; Dm = mp.mpf(Dl) / q
def F(k):
    k = mp.mpf(k)
    return 1 + mp.fsum(Wi * mp.sin(k * ri) / (k * ri) for Wi, ri in zip(Wm, Rm)) \
        - Dm * (mp.sin(6 * k) - 6 * k * mp.cos(6 * k)) / k ** 3
print('F(0+) =', mp.nstr(1 + mp.fsum(Wm) - Dm * 72, 10))
best = []
k = mp.mpf('0.005'); h = mp.mpf('0.005')
while k < 400:
    best.append((F(k), k)); k += h
best.sort()
seen = []
for v, k0 in best[:40]:
    if any(abs(k0 - s) < 0.05 for s in seen): continue
    seen.append(k0)
    km = mp.findroot(lambda t: mp.diff(F, t), k0)
    print('local min near k=%s: F=%s' % (mp.nstr(km, 12), mp.nstr(F(km), 8)))
    if len(seen) >= 4: break
