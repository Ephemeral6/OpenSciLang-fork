"""Fourier-error bound for comparison (B) of n3checks.py (floating point, not a proof).

(B) compares the 3-layer stack energy E with the ABAB energies E_B(p_j,h_j), both with
the full kernel w.  So the omitted part of Delta = E - (1/3) sum_j E_B is at most
    st + sb,  sb = (1/3) sum_j sum_{n: n h_j >= 3} (1/A) sum_{k != 0} [2 F_3 + F_6](n h_j),
and the numerator A*Delta of the ratio moves by at most A*(st + sb).  (fourier_bound.py
used the 2x^-3 kernel for the second term, which fits (A) but not (B).)
Only the cases whose denominators n3checks_out.txt prints are covered; the parameters
and denominators of the six Nelder-Mead endpoints of (B) were not saved.
usage: python fourier_bound_B.py   (fourier_bound.py in the same directory)
"""
from fourier_bound import dual, layer_w, bound

h9 = 0.7929565
tri = 0.9712605 ** 2
cases = [('9R a=0.86 equal gaps', 0.86, [h9] * 3, 5.876e-06),
         ('9R a=0.94335 equal gaps', tri, [h9] * 3, 7.750e-06),
         ('9R a=0.94335 h=(0.62,0.75,0.90)', tri, [0.62, 0.75, 0.90], 9.645e-03),
         ('9R a=0.94335 h=(0.90,0.62,0.62)', tri, [0.90, 0.62, 0.62], 1.278e-02),
         ('9R a=1.03 equal gaps', 1.03, [h9] * 3, 3.554e-06),
         ('pattern (-,-,-) h=(0.8932,0.8572,0.8341), ratio 7.088', tri, [0.8932, 0.8572, 0.8341],
          4.397407372662897e-04)]
print('case                                                  st        sb(w)     A*(st+sb)  denominator  ratio')
for name, a, h, den in cases:
    A, k = dual(a, a, a)
    st, _ = bound(a, a, a, h)
    sb = sum(layer_w(A, k, n * hj) for hj in h for n in range(1, 40) if 3.0 <= n * hj < 14.0) / 3
    e = A * (st + sb)
    print('%-52s  %.3e  %.3e  %.3e  %.3e    %.1e' % (name, st, sb, e, den, den / e))
