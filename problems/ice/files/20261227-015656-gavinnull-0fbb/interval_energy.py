"""Part 6: rigorous enclosure (mpmath interval arithmetic, 30 digits) of the energy of one XYZ frame,
after projecting every molecule to the exact rigid shape (O kept, H on the bisector plane, same rule as w4p).
All parameters enter as exact decimal strings; R = 0.00831446262 kJ/mol/K as in the topic tool.
usage: python interval_energy.py FILE MODEL   -> prints lower and upper bound"""
import sys
from mpmath import iv, mp

iv.dps = 30
S = iv.mpf
P = {'tip4p': ('0.52', '0.15', None, None), 'tip4p-2005': ('0.5564', '0.1546', '93.2', '3.1589'),
     'tip4p-ice': ('0.5897', '0.1577', '106.1', '3.1668')}


def vec(a, b, f):
    return [f(x, y) for x, y in zip(a, b)]


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def unit(a):
    n = iv.sqrt(dot(a, a))
    return [x / n for x in a]


def main():
    path, model = sys.argv[1], sys.argv[2]
    q, d, epsK, sig = P[model]
    q, d = S(q), S(d)
    if model == 'tip4p':
        A, C = S('600000') * S('4.184'), S('610') * S('4.184')
    else:
        e = 4 * S(epsK) * S('0.00831446262')
        A, C = e * S(sig) ** 12, e * S(sig) ** 6
    coul = S('1389.3526')
    roh, half = S('0.9572'), iv.pi * S('104.52') / 360
    cc, ss = roh * iv.cos(half), roh * iv.sin(half)
    lines = open(path, encoding='utf-8').read().split('\n')
    n = int(lines[0])
    rows = [l.split() for l in lines[2:2 + n]]
    mols = []
    for i in range(0, n, 3):
        o, h1, h2 = ([S(v) for v in rows[i + k][1:4]] for k in range(3))
        u, v = unit(vec(h1, o, lambda a, b: a - b)), unit(vec(h2, o, lambda a, b: a - b))
        z = unit(vec(u, v, lambda a, b: a + b))
        x = vec(u, v, lambda a, b: a - b)
        xz = dot(x, z)
        x = unit([x[k] - xz * z[k] for k in range(3)])
        H1 = [o[k] + cc * z[k] + ss * x[k] for k in range(3)]
        H2 = [o[k] + cc * z[k] - ss * x[k] for k in range(3)]
        M = [o[k] + d * z[k] for k in range(3)]
        mols.append((o, [(H1, q), (H2, q), (M, -2 * q)]))
    E = S(0)
    for i in range(len(mols)):
        oi, si = mols[i]
        for j in range(i):
            oj, sj = mols[j]
            dd = vec(oi, oj, lambda a, b: a - b)
            r2 = dot(dd, dd)
            r6 = r2 ** 3
            E += A / (r6 * r6) - C / r6
            for p, qa in si:
                for pp, qb in sj:
                    dd = vec(p, pp, lambda a, b: a - b)
                    E += coul * qa * qb / iv.sqrt(dot(dd, dd))
    mp.dps = 30
    lo, hi = mp.make_mpf(E._mpi_[0]), mp.make_mpf(E._mpi_[1])
    print(f'{path} {model} lower {mp.nstr(lo, 22)} upper {mp.nstr(hi, 22)} width {mp.nstr(hi - lo, 3)}')


if __name__ == '__main__':
    main()
