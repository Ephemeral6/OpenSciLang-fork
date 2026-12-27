"""Exact flat equal-volume power diagrams for A15 (Weaire-Phelan) and C15.

Cells are computed with exact rational arithmetic at rational weights w.
Cell volumes are cubic and squared face areas quartic in w (vertices are
affine in w), so they are recovered exactly by interpolation, checked at
extra points, and the equal-volume S is then evaluated in closed form.
Usage: python exact_ac.py a15|c15
"""
import sys
from fractions import Fraction as Fr
from collections import Counter
import sympy as sp
import mpmath as mp
from pd import power_cells, det3, dot

mp.mp.dps = 50
W = sp.Symbol('w')


def structure(name):
    if name == 'a15':
        Lb = 4
        fr = [(0, 0, 0), (Fr(1, 2),) * 3]
        big = [(Fr(1, 4), 0, Fr(1, 2)), (Fr(3, 4), 0, Fr(1, 2)), (Fr(1, 2), Fr(1, 4), 0),
               (Fr(1, 2), Fr(3, 4), 0), (0, Fr(1, 2), Fr(1, 4)), (0, Fr(1, 2), Fr(3, 4))]
        weighted = fr            # 2a sites carry weight w, 6c sites 0
        other = big
    else:
        Lb = 8
        F = [(0, 0, 0), (0, Fr(1, 2), Fr(1, 2)), (Fr(1, 2), 0, Fr(1, 2)), (Fr(1, 2), Fr(1, 2), 0)]
        mg0 = [(0, 0, 0), (Fr(1, 4),) * 3]
        e = Fr(1, 8)
        cu0 = [(Fr(1, 2) + e * a, Fr(1, 2) + e * b, Fr(1, 2) + e * c)
               for a, b, c in [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]]
        wrap = lambda p: tuple(x % 1 for x in p)
        weighted = [wrap(tuple(m[k] + f[k] for k in range(3))) for m in mg0 for f in F]
        other = [wrap(tuple(m[k] + f[k] for k in range(3))) for m in cu0 for f in F]
    sites = [tuple(Fr(x) * Lb for x in p) for p in weighted + other]
    nw = len(weighted)
    L = [(Lb, 0, 0), (0, Lb, 0), (0, 0, Lb)]
    return L, sites, nw


def run(name):
    L, sites, nw = structure(name)
    n = len(sites)
    V0 = Fr(det3(L)) / n
    print('== %s: n=%d, box det=%s, target V=%s' % (name, n, det3(L), V0))

    def diagram(w):
        wts = [w] * nw + [Fr(0)] * (n - nw)
        cells = power_cells(L, sites, wts, tol=0)
        vols = [c.volume(sites[i]) for i, c in enumerate(cells)]
        assert sum(vols) == det3(L), 'volumes do not sum to det'
        sq = []
        for c in cells:
            row = {}
            for k, lab in enumerate(c.lab):
                a = c.area_vec(k)
                row[lab] = dot(a, a)
            sq.append(row)
        return cells, vols, sq

    c0, v0, _ = diagram(Fr(0))
    print('Voronoi volumes:', sorted(Counter(v0).items()))
    print('Voronoi face counts per cell type:',
          sorted(Counter((len(c.f), tuple(sorted(Counter(len(f) for f in c.f).items()))) for c in c0).items()))
    ws = [Fr(k, 100) for k in (-4, -2, 1, 3, 5, 7, 9)] if name == 'a15' else \
         [Fr(-k, 100) for k in (70, 66, 64, 62, 60, 58, 55)]
    data = [diagram(w) for w in ws]
    keys = [sorted(r.keys(), key=str) for r in data[0][2]]
    for d in data:
        assert [sorted(r.keys(), key=str) for r in d[2]] == keys, 'combinatorics changed'
    # volume of a weighted cell: cubic in w
    Vpoly = sp.interpolate([(sp.Rational(w.numerator, w.denominator), sp.Rational(d[1][0].numerator, d[1][0].denominator))
                            for w, d in zip(ws[:4], data[:4])], W)
    for w, d in zip(ws[4:], data[4:]):
        assert Vpoly.subs(W, sp.Rational(w.numerator, w.denominator)) == d[1][0]
    Vpoly = sp.expand(Vpoly)
    print('V_weighted(w) =', Vpoly, '  factor(V - V0):', sp.factor(Vpoly - sp.Rational(V0.numerator, V0.denominator)))
    for i in range(n):
        vp = sp.interpolate([(sp.Rational(w.numerator, w.denominator), sp.Rational(d[1][i].numerator, d[1][i].denominator))
                             for w, d in zip(ws[:4], data[:4])], W)
        for w, d in zip(ws[4:], data[4:]):
            assert vp.subs(W, sp.Rational(w.numerator, w.denominator)) == d[1][i]
    roots = [r for r in sp.real_roots(sp.Poly(Vpoly - sp.Rational(V0.numerator, V0.denominator), W))]
    print('real roots of V_weighted(w) = V0:', roots, [sp.N(r, 20) for r in roots])
    ws_ = [r for r in roots if min(ws) <= r <= max(ws)]
    assert len(ws_) == 1, 'root outside sampled range'
    wstar = ws_[0]
    print('w* =', wstar, '=', sp.N(wstar, 40))
    # face squared areas: quartic polynomials
    total = Counter()
    for i in range(n):
        for lab in keys[i]:
            pts = [(sp.Rational(w.numerator, w.denominator), sp.Rational(d[2][i][lab].numerator, d[2][i][lab].denominator))
                   for w, d in zip(ws, data)]
            p = sp.interpolate(pts[:5], W)
            for x, y in pts[5:]:
                assert p.subs(W, x) == y, 'squared area not quartic'
            total[sp.expand(p)] += 1
    print('distinct face classes (count over all cell sides, squared area polynomial):')
    Sexpr = 0
    for p, cnt in total.items():
        aw = sp.sqrt(sp.nsimplify(sp.expand(p.subs(W, wstar))))
        print('  %3d sides  A^2(w)=%s  A(w*)=%s' % (cnt, p, sp.N(aw, 20)))
        Sexpr += cnt * aw
    # sum over cell sides counts every membrane twice: A = 2F/n = Sexpr/n
    Sexpr = Sexpr / n / sp.Rational(V0.numerator, V0.denominator) ** sp.Rational(2, 3)
    Sval = sp.N(Sexpr, 45)
    print('S (closed form, 45 digits) =', Sval)
    return Sval, wstar


if __name__ == '__main__':
    S, wstar = run(sys.argv[1])
    if sys.argv[1] == 'a15':
        c = sp.cbrt(2)
        ref = sp.Rational(3, 8) * sp.sqrt(16 + 2 * c - 8 * c ** 2) + sp.Rational(3, 2) * sp.sqrt(5 * c / 2) \
            + sp.Rational(3, 2) * sp.sqrt(6 + 4 * c / 3 - 4 * c ** 2)
        print('kelvin-flat-tcp closed form          =', sp.N(ref, 45))
        print('w* - (4*2^(1/3)-5) =', sp.N(wstar - (4 * c - 5), 30))
    else:
        r = [x for x in sp.real_roots(sp.Poly(-7 * W ** 3 + 39 * W ** 2 + 1779 * W + 1093, W))]
        print('real roots of -7w^3+39w^2+1779w+1093:', [sp.N(x, 30) for x in r])
        print('my w* =', sp.N(wstar, 30))
