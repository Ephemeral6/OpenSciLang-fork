"""Independent recomputation of the numbers in lj-stacking-threshold sections 3-6 (non-rigorous, mpmath)."""
import mpmath as mp
import lj

mp.mp.dps = 45
P = lambda x, n=15: mp.nstr(x, n)
a0 = mp.mpf('0.96')
L = mp.mpf('0.561807'); U = mp.mpf('0.561808')

print('== Sec.3 endpoints of B(0.96,l) ==')
for ls in ('0.561807', '0.561808', '0.561807233054251', '0.561807233054252'):
    print(ls, P(lj.B(a0, mp.mpf(ls)), 20))
l0 = mp.findroot(lambda l: lj.B(a0, l), (mp.mpf('0.561807233054251'), mp.mpf('0.561807233054252')), solver='secant', tol=mp.mpf(10) ** -38)
print('root l0 =', P(l0, 30), ' B(l0)=', P(lj.B(a0, l0), 5))
print('B(0.99,L)=', P(lj.B(mp.mpf('0.99'), L)), ' B(0.975,L)=', P(lj.B(mp.mpf('0.975'), L)))

print('== Sec.3 constant table (grid a in [0.96,0.99] step 0.005, l in {L,mid,U}) ==')
agrid = [mp.mpf('0.96') + mp.mpf('0.005') * i for i in range(7)]
lgrid = [L, (L + U) / 2, U]
items = {}
def rec(name, val, bound, kind):
    lo, hi, _, _ = items.get(name, (val, val, bound, kind))
    items[name] = (min(lo, val), max(hi, val), bound, kind)
for a in agrid:
    for l in lgrid:
        rec('dG/da(2l) > 0.08', lj.Ga(a, 2 * l), 0.08, '>')
        rec('dG/dl(2l) > 0.4', 2 * lj.Gz(a, 2 * l), 0.4, '>')
        rec('G(2l) > 0.00033', lj.G(a, 2 * l), 0.00033, '>')
        rec('G(2l) < 0.007', lj.G(a, 2 * l), 0.007, '<')
        rec('G(3l) > 0.000315', lj.G(a, 3 * l), 0.000315, '>')
    rec('G(1.2) > 0.008', lj.G(a, mp.mpf('1.2')), 0.008, '>')
    rec('T(1.2) < 0.055', lj.T(a, mp.mpf('1.2')), 0.055, '<')
    rec('G(1.2+L) < 0.00026', lj.G(a, mp.mpf('1.2') + L), 0.00026, '<')
    rec('F3(3L) < 0.0003', lj.F(3, a, 3 * L), 0.0003, '<')
    rec('F4(3L) < 0.00027', lj.F(4, a, 3 * L), 0.00027, '<')
    rec('F7/F4(3L) < 0.35', lj.F(7, a, 3 * L) / lj.F(4, a, 3 * L), 0.35, '<')
    rec('F4(1.84) > 0.00004', lj.F(4, a, mp.mpf('1.84')), 0.00004, '>')
    rec('F4(4L) < 0.0000015', lj.F(4, a, 4 * L), 0.0000015, '<')
    rec('T(4L) < 0.000005', lj.T(a, 4 * L), 0.000005, '<')
for name, (lo, hi, bound, kind) in items.items():
    ok = (lo > bound) if kind == '>' else (hi < bound)
    print('%-22s min %-14s max %-14s %s' % (name, P(lo, 8), P(hi, 8), 'OK' if ok else 'VIOLATED'))

print('== Sec.4 coarse criteria at u=0.561808 (and 0.561807) ==')
t = mp.mpf(1) / 50
for us in ('0.561808', '0.561807'):
    u = mp.mpf(us)
    for a in (a0, mp.mpf('0.975'), mp.mpf('0.99')):
        e1 = lj.G(a, 2 * u) - lj.G(a, 3 * u) + lj.G(a, 4 * u + mp.mpf('0.005')) - 5 * lj.T(a, 5 * u)
        e2 = lj.G(a, 2 * u) - (lj.G(a, 3 * u) + lj.G(a, 3 * u + mp.mpf('0.0025'))) / 2 - 5 * lj.T(a, 5 * u)
        print('u', us, 'a', P(a, 4), 'E1', P(e1, 10), 'E2', P(e2, 10))
print('St1 quantity G(1.66)-G(2.28)-5t^2 T(2.28):')
vals = []
for i in range(61):
    a = mp.mpf('0.96') + mp.mpf('0.0005') * i
    vals.append((lj.G(a, mp.mpf('1.66')) - lj.G(a, mp.mpf('2.28')) - 5 * t ** 2 * lj.T(a, mp.mpf('2.28')), a))
v, am = min(vals)
print('  min over a grid (61 pts) =', P(v, 10), 'at a =', P(am, 5))
print('  F4(1.52)-F7(1.52) at a=0.96,0.99:', P(lj.F(4, a0, mp.mpf('1.52')) - lj.F(7, a0, mp.mpf('1.52')), 6),
      P(lj.F(4, mp.mpf('0.99'), mp.mpf('1.52')) - lj.F(7, mp.mpf('0.99'), mp.mpf('1.52')), 6))
# decay inequality spot checks
worst = -1
for a in (a0, mp.mpf('0.99')):
    for p in (3, 4, 6, 7):
        for zs in ('0.56175', '1.0', '2.0'):
            z = mp.mpf(zs)
            for bs in ('0.1', '0.56175', '1.5'):
                b = mp.mpf(bs)
                r = lj.F(p, a, z + b) / ((z / (z + b)) ** (p - 1) * mp.exp(-7 * b) * lj.F(p, a, z))
                worst = max(worst, r)
print('decay inequality max ratio LHS/RHS (should be <=1):', P(worst, 8))

print('== Sec.5 sparse large-gap example ==')
h = mp.mpf('0.5618'); N = 100000
Beq = lj.B(a0, h)
corr = mp.mpf(0); k = 2
while True:
    c = (1 if k % 2 == 0 else 0) - (1 if k % 3 == 0 else 0)
    if c:
        g = lj.G(a0, k * h)
        corr += c * k * (lj.G(a0, k * h + 10) - g)
        if abs(g) < mp.mpf(10) ** -42:
            break
    k += 1
print('equal-height B(0.96,0.5618) =', P(Beq, 12))
print('sparse example per-atom diff =', P(Beq + corr / N, 13))
print('== Sec.5 three-step example (0.5,0.5,0.6857), all same sign vs alt ==')
for a in agrid:
    d = lj.seq_diff(a, [1, 1, 1], ['0.5', '0.5', '0.6857'])
    print(' a', P(a, 4), 'diff', P(d, 8), ' G(1)', P(lj.G(a, mp.mpf(1)), 6), ' T(1.1857)', P(lj.T(a, mp.mpf('1.1857')), 6))

print('== Sec.6 fixed-shape table, a=0.96, h=0.56175 ==')
h6 = mp.mpf('0.56175')
for name, eps in (('+,-', [1, -1]), ('+,-,+', [1, -1, 1]), ('+', [1])):
    d = lj.seq_diff(a0, eps, [h6] * len(eps))
    M6, M12 = lj.moments(a0, eps, [h6] * len(eps))
    print('%-6s diff %s  E_raw %s  E_opt %s  M6 %s M12 %s y* %s' % (
        name, P(d, 13), P(M12 - 2 * M6, 8), P(-M6 ** 2 / M12, 10), P(M6, 8), P(M12, 8), P(M6 / M12, 6)))
d = lj.seq_diff(a0, [1, 1], [h6, mp.mpf('0.5618')])
print('two heights 0.56175/0.5618 alternating, ABC - alt:', P(d, 13))
