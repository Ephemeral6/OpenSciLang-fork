"""Sec.6 reverse example: a=0.96, N=1001 steps, h0=h1=0.5619, others 0.96; steps 0,1 '+', then alternating."""
import mpmath as mp
import lj, fast

mp.mp.dps = 40
a = mp.mpf('0.96'); N = 1001
h = [mp.mpf('0.5619')] * 2 + [mp.mpf('0.96')] * (N - 2)
eps = [1, 1] + [(1 if j % 2 == 1 else -1) for j in range(2, N)]
assert eps[1000] == -1
per = 2 * N
u = mp.mpf(0); v = mp.mpf(0)
for i in range(per):
    so = 0; z = mp.mpf(0); k = 0
    while True:
        j = (i + k) % N
        so += eps[j]; z += h[j]; k += 1
        if z > 14:
            break
        c = int(k % 2 == 0) - int(so % 3 == 0)  # alt same - orig same
        if c:
            u += c * lj.F(3, a, z); v += c * lj.F(6, a, z)
u /= per; v /= per
X, Y = fast.moments(0.96, eps, [float(x) for x in h], alt=True)
X = mp.mpf(X); Y = mp.mpf(Y); y0 = X / Y
print('X=M6(alt)', mp.nstr(X, 14), ' Y=M12(alt)', mp.nstr(Y, 14), ' y0', mp.nstr(y0, 10))
print('u', mp.nstr(u, 15), ' v', mp.nstr(v, 15))
C = 2 * u * y0 - v * y0 ** 2
print('raw 2u-v (1e-6):', mp.nstr((2 * u - v) * 1e6, 12))
print('C at alt optimum (1e-6):', mp.nstr(C * 1e6, 10))
print('separately optimised (1e-6):', mp.nstr((C - (u - v * y0) ** 2 / (Y - v)) * 1e6, 10),
      ' direct:', mp.nstr((-(X - u) ** 2 / (Y - v) + X ** 2 / Y) * 1e6, 10))
# consistency: float moments of original order
Xo, Yo = fast.moments(0.96, eps, [float(x) for x in h])
print('float check u,v:', X - Xo, Y - Yo)
z = mp.mpf('1.1238')
print('T(1.1238)', mp.nstr(lj.T(a, z), 8), ' F6/T', mp.nstr(lj.F(6, a, z) / lj.T(a, z), 8))
