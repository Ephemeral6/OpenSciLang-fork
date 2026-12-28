# Exhaustive check of integer-ordering errors for Ohm's divider A*lam/(Lam+lam).
# Usage: python -I divider_order.py [maxval]
import sys
import numpy as np

M = int(sys.argv[1]) if len(sys.argv) > 1 else 255
v = np.arange(M + 1, dtype=np.int64)
A, lam, Lam = np.meshgrid(v, v, v, indexing="ij")
L = lam + Lam
ok = L > 0
A, lam, Lam, L = A[ok], lam[ok], Lam[ok], L[ok]
exact = A * lam / L                      # real-valued drop on segment lam
a = (A // L) * lam                       # floor current first, then multiply
b = (A * lam) // L                       # multiply first, then floor-divide
ea, eb = exact - a, exact - b
ca = A - (A // L) * lam - (A // L) * Lam  # closure gap, two segments
cb = A - (A * lam) // L - (A * Lam) // L
def arg(x):
    i = int(np.argmax(x)); return (int(A[i]), int(lam[i]), int(Lam[i]))
print(f"domain A,lam,Lam in [0,{M}], L=lam+Lam>0; cases={A.size}")
print(f"floor-first : max err = {ea.max():.6f} at (A,lam,Lam)={arg(ea)}; min err = {ea.min():.6f}")
print(f"floor-first : max closure gap = {ca.max()} at {arg(ca)}; min = {ca.min()}")
print(f"mult-first  : max err = {eb.max():.6f} at {arg(eb)}; min err = {eb.min():.6f}")
print(f"mult-first  : max closure gap = {cb.max()} at {arg(cb)}; min = {cb.min()}")
# positive control: exact cases where L divides A*lam give zero error for mult-first
div = (A * lam) % L == 0
print(f"control: mult-first error zero whenever L | A*lam: {bool(np.all(eb[div] == 0))}")
# overflow note: largest intermediate products
print(f"max A*lam = {int((A*lam).max())}; max (A//L)*lam = {int(a.max())}")
