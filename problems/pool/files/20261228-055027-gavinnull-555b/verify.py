# Independent check of legacy-661a1daccca2 (springs in series: compliances add).
# Exact rational arithmetic (fractions) plus a symbolic derivation (sympy).
from fractions import Fraction as Q
import sympy as sp

# 1. Symbolic derivation: two massless linear springs, series, static.
#    Unknowns: node displacement u1 (joint), u2 (free end); spring forces k1*u1, k2*(u2-u1).
k1, k2, F = sp.symbols('k1 k2 F', positive=True)
u1, u2 = sp.symbols('u1 u2')
sol = sp.solve([sp.Eq(k1*u1 - k2*(u2 - u1), 0),   # joint equilibrium (no other force on joint)
                sp.Eq(k2*(u2 - u1), F)], [u1, u2], dict=True)[0]
c_eq = sp.simplify(sol[u2] / F)
print('series compliance c_eq =', c_eq, '; equals 1/k1+1/k2:', sp.simplify(c_eq - (1/k1 + 1/k2)) == 0)
print('force in spring1 =', sp.simplify(k1*sol[u1]), '; spring2 =', sp.simplify(k2*(sol[u2]-sol[u1])))
# negative control: parallel (rigid translating bar) -> stiffnesses add, compliances do not
x = sp.symbols('x')
xp = sp.solve(sp.Eq(k1*x + k2*x, F), x)[0]
print('parallel compliance =', sp.simplify(xp/F), '; equals 1/k1+1/k2:', sp.simplify(xp/F - (1/k1+1/k2)) == 0)
print('(k1+k2)^2/(k1k2) - 4 =', sp.factor((k1+k2)**2/(k1*k2) - 4))

def series_parallel(a, b, f):
    a, b, f = Q(a), Q(b), Q(f)
    c = 1/a + 1/b                     # m/N
    xs = f*c*1000                     # mm
    kp = a + b
    xpar = f/kp*1000                  # mm
    return c*1000, 1/c, xs, f/a*1000, f/b*1000, kp, xpar, f*a/kp, f*b/kp

# 2. Example 1: k = 200, 500 N/m, F = 10 N
c, ks, xs, x1, x2, kp, xpar, F1, F2 = series_parallel(200, 500, 10)
print('ex1: c_eq(mm/N)', c, 'k_eq', ks, float(ks), 'x', xs, 'x1', x1, 'x2', x2)
E_tot = Q(10)**2/(2*ks); E_sum = Q(1,2)*200*(x1/1000)**2 + Q(1,2)*500*(x2/1000)**2
print('ex1 energy J: total', E_tot, 'sum', E_sum)
print('ex1 parallel: k', kp, 'x', xpar, float(xpar), 'F1', F1, 'F2', F2, 'sum', F1+F2, 'ratio xpar/xs', xpar/xs)

# 3. Example 2: k = 100, 250 N/m, F = 10 N; wrong = add stiffnesses then divide
c, ks, xs, *_ = series_parallel(100, 250, 10)
wrong = Q(10)/(100+250)*1000
print('ex2: c_eq(mm/N)', c, 'k_eq', ks, 'x', xs, 'wrong x', wrong, 'ratio', wrong/xs, 'F*(k1+k2)', 10*350)
print('u8 fits: 100,250 ->', 100 <= 255 and 250 <= 255, '; 500 fits u8:', 500 <= 255, '; 350<=65535:', 350 <= 65535)

# 4. Eccentric load on a rigid massless bar of length 1 m, springs at both ends,
#    load at fraction a from spring 1 (small rotation, vertical forces).
def bar(a, ka=Q(200), kb=Q(500), f=Q(10)):
    Fa, Fb = f*(1-a), f*a
    ya, yb = Fa/ka*1000, Fb/kb*1000
    return Fa, Fb, ya, yb, ya + (yb-ya)*a
print('bar a=1/2:', bar(Q(1,2)))
a_eq = Q(500, 700)
print('bar a=k2/(k1+k2)=', a_eq, bar(a_eq))

# 5. Integer/bit-width statements
pairs = [(a, b) for a in range(1, 256) for b in range(1, 256)]
nonint = sum((a*b) % (a+b) != 0 for a, b in pairs)
print('pairs', len(pairs), 'non-integer series stiffness', nonint)
print('max u8 compliance sum', 255+255, 'bits', (510).bit_length(), 'max stretch', 255*510,
      '>u16', 255*510 > 65535, '<u32', 255*510 < 2**32)
divs = [k for k in range(1, 256) if 1000 % k == 0]
adm = [k for k in divs if 1 <= 1000//k <= 255]
print('k|1000 in 1..255:', len(divs), divs, '; with 1<=c<=255:', len(adm), '; excluded', sorted(set(divs)-set(adm)))
# minimum of (k1+k2)^2/(k1 k2) over integer grid
print('min ratio on grid', min(Q((a+b)**2, a*b) for a, b in pairs))
