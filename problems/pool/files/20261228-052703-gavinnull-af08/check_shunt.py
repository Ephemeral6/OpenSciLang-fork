# Independent check of the shunted-series error model (current drive).
# Circuit: ideal current source i -> r1 -> node M -> r2 -> ground, plus rs from M to ground.
# Series rule predicts V(r2) = i*r2; actual V(r2) = i*(r2 || rs).
import sympy as sp
from fractions import Fraction as F

i, r1, r2, rs, vm, vt = sp.symbols('i r1 r2 rs V_M V_top', positive=True)
# Nodal analysis: KCL at top node (source current enters, flows through r1) and at M.
sol = sp.solve([sp.Eq(i, (vt - vm) / r1),
                sp.Eq((vt - vm) / r1, vm / r2 + vm / rs)], [vt, vm], dict=True)[0]
dV = sp.simplify(i * r2 - sol[vm])
print('V_M =', sp.simplify(sol[vm]))
print('DeltaV =', sp.factor(dV), '| matches i*r2^2/(r2+rs):', sp.simplify(dV - i * r2**2 / (r2 + rs)) == 0)
print('relative error =', sp.simplify(dV / (i * r2)))

# Exhaustive integer enumeration, exact comparison: DeltaV < 1/2  <=>  2*i*r2^2 < r2 + rs.
lo, hi = 1, 255
N = lt = eq = 0
best = (F(-1), None)
for a in range(lo, hi + 1):
    for b in range(lo, hi + 1):
        k = 2 * a * b * b
        for c in range(lo, hi + 1):
            N += 1
            s = b + c
            if k < s:
                lt += 1
            elif k == s:
                eq += 1
        d = F(a * b * b, b + lo)  # rs=lo is the maximum for fixed (i, r2): DeltaV decreases in rs
        if d > best[0]:
            best = (d, (a, b, lo))
print('N =', N, '| DeltaV<0.5:', lt, f'({100 * lt / N:.4f}%) | DeltaV==0.5:', eq)
print('max DeltaV =', best[0], '=', float(best[0]), 'at (i,r2,rs) =', best[1],
      '| rel =', F(best[1][1], best[1][1] + best[1][2]))
print('example i=1,r2=1,rs=255: DeltaV =', F(1, 1 + 255))
# Negative control: no shunt (rs -> infinity) gives zero error; rs=0 short gives full error i*r2.
print('limit rs->oo:', sp.limit(i * r2**2 / (r2 + rs), rs, sp.oo), '| rs=0:', sp.simplify((i * r2**2 / (r2 + rs)).subs(rs, 0)))
# Voltage drive: I = eps/(rint+r1+r2); with all three zero the expression is undefined.
eps = sp.symbols('epsilon', positive=True)
print('voltage drive, all zero:', (eps / (sp.Integer(0) + 0 + 0)))
print('voltage drive eps=12, (rint,r1,r2)=(1,0,0),(0,5,6),(1,5,6):', [F(12, d) for d in (1, 11, 12)])

# Worked cases (i, r1, r2, rs): model, actual, DeltaV, relative error, current in r2.
for a, p, b, c in [(2, 12, 18, 36), (1, 0, 1, 255), (255, 0, 255, 255), (255, 0, 255, 1), (1, 0, 1, 1)]:
    m = a * (p + b)
    act = a * (p + F(b * c, b + c))
    print('case', (a, p, b, c), m, act, m - act, (m - act) / m, F(a * c, b + c))
t = 2 * 255**3 - 255
print('i=r2=255: smallest rs with DeltaV<1/2 =', t + 1, F(255**3, 255 + t + 1) < F(1, 2), F(255**3, 255 + t) < F(1, 2))
# The DeltaV == 1/2 cases split by parity of the model value i*r2 (taking r1 = 0).
ev = sum(1 for a in range(lo, hi + 1) for b in range(lo, hi + 1)
         if lo <= 2 * a * b * b - b <= hi and (a * b) % 2 == 0)
print('DeltaV==0.5 with r1=0: model even', ev, '| odd', eq - ev)
