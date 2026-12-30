"""9-component K=1 LP bound at the two single-component counterexamples of local_out.txt
(L_F + 0.02 e_s1 and L_F + 0.02 e_s2, 6-decimal L_F as in local.sh), with convergence flags."""
from plp import bound
F = [0.943289, 1.886578, 0, 0.5, 0.5, 1.456846]
for k, name in ((4, 's1'), (5, 's2')):
    L = list(F); L[k - 1] += 0.02
    for it in (40, 400):
        r = bound(L, 1, iters=it)
        n, conv = bound.info
        print('L_F+0.02e_%s L=%s iters<=%d B=%.7f rounds=%d converged=%s'
              % (name, ' '.join('%.6f' % x for x in L), it, r[0], n, conv), flush=True)
