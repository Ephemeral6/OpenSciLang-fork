# Independent check of Tian & Meng, Axioms 2024, 13, 663 (doi:10.3390/axioms13100663).
# Eq.(1): i D_t^a u + a D_x^b D_x^b u + b|u|^2 u + i(c D_x^b D_x^b D_x^b u + d|u|^2 D_x^b u) = 0,
# conformable D_t^al f = t^(1-al) f_t, D_x^be f = x^(1-be) f_x (Lemma 1, item 6).
import sympy as sp

x, t = sp.symbols('x t', positive=True)
S = sp.Rational


def Dx(f, be):
    return x**(1 - be) * sp.diff(f, x)


def Dt(f, al):
    return t**(1 - al) * sp.diff(f, t)


def pde_residual(u, P):
    """u given as psi*exp(i theta) with psi real or purely imaginary times a real function."""
    a, b, c, d, al, be = (P[s] for s in ('a', 'b', 'c', 'd', 'al', 'be'))
    uc = sp.conjugate(u)
    ux = Dx(u, be)
    return (sp.I * Dt(u, al) + a * Dx(ux, be) + b * u * uc * u
            + sp.I * (c * Dx(Dx(ux, be), be) + d * u * uc * ux))


def u_family(P, kind):
    a, b, c, d, k, r, v, w, p2, p4 = (P[s] for s in ('a', 'b', 'c', 'd', 'k', 'r', 'v', 'w', 'p2', 'p4'))
    al, be = P['al'], P['be']
    X, T = x**be / be, t**al / al
    xi = k * X - v * T
    th = r * X - w * T
    m1 = sp.I * sp.sqrt(2) * k * sp.sqrt(a - 3 * c * r) * sp.sqrt(p4) / sp.sqrt(b - d * r)
    if kind == 'sech':   # phi_1 with p6 = 0, xi0 = 0
        phi = sp.sech(sp.sqrt(p2) * xi) * sp.sqrt(-p2 * p4 / p4**2)
    else:                # phi_2 with p6 = 0, xi0 = 0
        phi = sp.csch(sp.sqrt(p2) * xi) * sp.sqrt(p2 * p4 / p4**2)
    return sp.simplify(m1), m1 * phi * sp.exp(sp.I * th)


def residual_samples(P, kind, pts):
    m1, u = u_family(P, kind)
    R = pde_residual(u, P)
    f = sp.lambdify((x, t), R, 'mpmath')
    g = sp.lambdify((x, t), u, 'mpmath')
    import mpmath as mp
    mp.mp.dps = 40
    out = []
    for (xx, tt) in pts:
        out.append((xx, tt, mp.nstr(abs(g(mp.mpf(xx), mp.mpf(tt))), 8),
                    mp.nstr(abs(f(mp.mpf(xx), mp.mpf(tt))), 5)))
    return m1, out


def coeff_conditions(P):
    """Coefficient conditions of (9) and (11) for psi = m1*phi, phi'' = p2 phi + 2 p4 phi^3 (p6 = 0)."""
    a, b, c, d, k, r, v, w, p2, p4 = (P[s] for s in ('a', 'b', 'c', 'd', 'k', 'r', 'v', 'w', 'p2', 'p4'))
    m1sq = -2 * k**2 * (a - 3 * c * r) * p4 / (b - d * r)
    return {
        'm1^2': m1sq,
        '(9) phi':   (w - a * r**2 + c * r**3) + k**2 * (a - 3 * c * r) * p2,
        '(9) phi^3': (b - d * r) * m1sq + 2 * k**2 * (a - 3 * c * r) * p4,
        '(11) phi':  (-v + 2 * a * k * r - 3 * c * k * r**2) + c * k**3 * p2,
        '(11) phi^3': d * k / 3 * m1sq + 2 * c * k**3 * p4,
    }


pts = [(S(1, 2), S(1, 3)), (1, 2), (2, 1), (3, 5), (S(7, 10), S(9, 2)), (4, 3)]

fig1 = dict(a=1, b=1, c=1, k=1, r=1, v=1, d=3, w=4, p2=2, p4=-3, al=S(1, 2), be=S(1, 3))
fig2 = dict(a=1, b=1, c=1, k=1, r=1, v=1, d=3, w=4, p2=2, p4=1, al=S(1, 2), be=S(1, 3))

print('== Re-derivation of (9),(10) from (1) with u = psi(xi) e^{i theta}, X = x^be/be, T = t^al/al ==')
a, b, c, d, k, r, v, w = sp.symbols('a b c d k r v w', real=True)
X, T = sp.symbols('X T', real=True)
psi = sp.Function('psi', real=True)
xi = k * X - v * T
th = r * X - w * T
U = psi(xi) * sp.exp(sp.I * th)
Upsi = psi(xi)  # real envelope assumed for the reduction
E = (sp.I * sp.diff(U, T) + a * sp.diff(U, X, 2) + b * Upsi**2 * U
     + sp.I * (c * sp.diff(U, X, 3) + d * Upsi**2 * sp.diff(U, X)))
E = sp.expand(sp.simplify(E * sp.exp(-sp.I * th)))
z = sp.Symbol('z')
E = E.subs(xi, z)
E = sp.expand(E.doit())
print('Re part :', sp.factor_terms(sp.simplify(sp.re(E))))
print('Im part :', sp.factor_terms(sp.simplify(sp.im(E))))

print('\n== Eq.(13) velocity from (12) ==')
vv = sp.symbols('vv')
sol_v = sp.solve(sp.Eq((w - a * r**2 + c * r**3) * c * k, (a - 3 * c * r) * (-vv + 2 * a * k * r - 3 * c * k * r**2)), vv)[0]
v_print = (2 * a**2 * k * r - c * k * w - 8 * a * c * k * r**2 + 8 * c * k * r**3) / (a - 3 * c * r)
v_fix = (2 * a**2 * k * r - c * k * w - 8 * a * c * k * r**2 + 8 * c**2 * k * r**3) / (a - 3 * c * r)
print('v from (12)           :', sp.factor(sol_v))
print('v_from12 - v_fixed    :', sp.simplify(sol_v - v_fix))
print('v_from12 - v_printed  :', sp.factor(sp.simplify(sol_v - v_print)))
sol_d = sp.solve(sp.Eq((sp.Symbol('B') - sp.Symbol('D') * r) * c * k, (a - 3 * c * r) * sp.Symbol('D') * k / 3), sp.Symbol('D'))
print('d from (12)           :', sol_d)

for name, P in (('Fig.1 (u1, sech)', fig1), ('Fig.2 (u2, csch)', fig2)):
    print(f'\n== {name}: coefficient conditions of (9),(11) ==')
    for kk, vv_ in coeff_conditions(P).items():
        print(f'  {kk:10s} = {vv_}')
    for al, be, lab in ((1, 1, 'integer order alpha=beta=1'), (S(1, 2), S(1, 3), 'paper order alpha=1/2, beta=1/3')):
        Q = dict(P, al=al, be=be)
        kind = 'sech' if P is fig1 else 'csch'
        m1, out = residual_samples(Q, kind, pts)
        print(f'  PDE (1) residual, {lab}; m1 = {m1}')
        for row in out:
            print(f'    x={row[0]}, t={row[1]}: |u|={row[2]}, |res|={row[3]}')

print('\n== c = 2 example: printed vs corrected (13) ==')
for lab, P0 in (('c=2 set A', dict(a=1, b=1, c=2, k=1, r=1, p2=2, p4=-3)),
                ('c=2 set B', dict(a=2, b=1, c=2, k=S(1, 2), r=-1, p2=1, p4=-1))):
    aa, bb, cc, kk_, rr, p2, p4 = (P0[s] for s in ('a', 'b', 'c', 'k', 'r', 'p2', 'p4'))
    dd = S(3) * bb * cc / aa
    ww = aa * rr**2 - cc * rr**3 - aa * kk_**2 * p2 + 3 * cc * kk_**2 * rr * p2
    sub = {a: aa, c: cc, k: kk_, r: rr, w: ww}
    vfix, vpr = sp.nsimplify(v_fix.subs(sub)), sp.nsimplify(v_print.subs(sub))
    vtrue = 2 * aa * kk_ * rr - 3 * cc * kk_ * rr**2 + cc * kk_**3 * p2
    print(f'  {lab}: a={aa}, b={bb}, c={cc}, d={dd}, k={kk_}, r={rr}, p2={p2}, p4={p4}, w={ww}')
    print(f'    v required by (11) = {vtrue}, corrected (13) = {vfix}, printed (13) = {vpr}')
    for vlab, vuse in (('corrected', vfix), ('printed', vpr)):
        Q = dict(a=aa, b=bb, c=cc, d=dd, k=kk_, r=rr, v=vuse, w=ww, p2=p2, p4=p4, al=1, be=1)
        cond = coeff_conditions(Q)
        m1, out = residual_samples(Q, 'sech', pts[:3])
        print(f'    {vlab:9s}: (11) phi coeff = {cond["(11) phi"]}; PDE residuals', [row[3] for row in out])

print('\n== Section 4.3 parameter sets (exact): d=3bc/a, omega formula, v required by (11), m1^2 ==')
figs = {
    'Fig.3': dict(a=1, b=1, c=1, k=sp.sqrt(2), r=1, v=sp.sqrt(2), d=3, w=4, p2=1, p4=1),
    'Fig.4': dict(a=1, b=1, c=1, k=1, r=1, v=1, d=3, w=4, p2=2, p4=-1),
    'Fig.5/6': dict(a=1, b=2, c=1, k=1, r=1, v=-2, d=6, w=-2, p2=-1, p4=1),
}
for name, P in figs.items():
    aa, bb, cc, kk_, rr, p2 = (P[s] for s in ('a', 'b', 'c', 'k', 'r', 'p2'))
    print(f'  {name}: 3bc/a={3*bb*cc/aa} (d={P["d"]}); omega formula={sp.simplify(aa*rr**2-cc*rr**3-aa*kk_**2*p2+3*cc*kk_**2*rr*p2)} (w={P["w"]});'
          f' v from (11)={sp.simplify(2*aa*kk_*rr-3*cc*kk_*rr**2+cc*kk_**3*p2)} (v={P["v"]}); m1^2={sp.simplify(coeff_conditions(P)["m1^2"])}')

print('\n== c = 2 example with p2=1, p4=-1 (exact) ==')
aa, bb, cc, kk_, rr, p2, p4 = 1, 1, 2, 1, 1, 1, -1
ww = aa * rr**2 - cc * rr**3 - aa * kk_**2 * p2 + 3 * cc * kk_**2 * rr * p2
sub = {a: aa, c: cc, k: kk_, r: rr, w: ww}
print(f'  w={ww}, corrected v={v_fix.subs(sub)}, printed v={v_print.subs(sub)},'
      f' (11) phi coeff with printed v = {-v_print.subs(sub) + 2*aa*kk_*rr - 3*cc*kk_*rr**2 + cc*kk_**3*p2}')

print('\n== Fig.2 reduced residual at xi=0.4 (alpha=beta=1, u = m1*phi*e^{i theta}, x - t = 0.4) ==')
m1, u2 = u_family(dict(fig2, al=1, be=1), 'csch')
R2 = sp.lambdify((x, t), pde_residual(u2, dict(fig2, al=1, be=1)), 'mpmath')
U2 = sp.lambdify((x, t), u2, 'mpmath')
import mpmath as mp
mp.mp.dps = 30
print('  |u| =', mp.nstr(abs(U2(mp.mpf('1.4'), mp.mpf(1))), 10), ' |residual| =', mp.nstr(abs(R2(mp.mpf('1.4'), mp.mpf(1))), 10))

print('\n== Norm: full line vs half line (Fig.1 parameters, X = x^be/be) ==')
import mpmath as mp
mp.mp.dps = 30
A2 = 6 * S(2, 3)  # |m1|^2 * (-p2/p4) for Fig.1 -> peak |u1|^2 = 4
s = sp.sqrt(2)
for TT in (0, 1, 2, 5):
    full = mp.quad(lambda XX: float(A2) * mp.sech(mp.sqrt(2) * (XX - TT))**2, [-mp.inf, mp.inf])
    half = mp.quad(lambda XX: float(A2) * mp.sech(mp.sqrt(2) * (XX - TT))**2, [0, mp.inf])
    closed = float(A2) / mp.sqrt(2) * (1 + mp.tanh(mp.sqrt(2) * TT))
    print(f'  T={TT}: full-line int|u1|^2 dX = {mp.nstr(full, 12)}, half-line (X>0) = {mp.nstr(half, 12)}, closed form = {mp.nstr(closed, 12)}')
