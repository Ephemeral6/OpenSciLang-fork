"""Recheck all four climb end points of climb_fcc_out.txt with convergence diagnostics.
For each LP iteration budget, print B, the number of cutting-plane rounds used and whether the
loop stopped because no refined point violated the current LP (converged) or hit the budget."""
from plp import bound
ENDS = ["0.943769 1.887779 0.001712 0.496772 0.499733 1.456934",
        "0.941494 1.888186 0.002933 0.499238 0.499715 1.458805",
        "0.950019 1.857059 0.00149 0.489607 0.499469 1.459222",
        "0.943381 1.883592 0.001602 0.502891 0.499905 1.458426"]
for s in ENDS:
    L = [float(x) for x in s.split()]
    print('L =', s, flush=True)
    for it in (25, 120, 400):
        r = bound(L, 1, iters=it)
        n, conv = bound.info
        print('  K=1 iters<=%d B=%.6f rounds=%d converged=%s' % (it, r[0], n, conv), flush=True)
