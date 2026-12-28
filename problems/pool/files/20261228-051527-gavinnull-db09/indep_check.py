"""Independent check of Einstein 1905, Sec. 5 (Ann. Phys. 17, pp. 905-907).
Units: c (Einstein's V) = 1 unless stated. Exact arithmetic with sympy rationals."""
import sympy as sp

v, wx, wy, t, V = sp.symbols('v w_xi w_eta t V', real=True)
w, a = sp.symbols('w alpha', positive=True)

# 1. Derive x(t), y(t) from the Sec. 3 inverse transformation with xi = w_xi tau, eta = w_eta tau.
#    x = beta (xi + v tau), t = beta (tau + v xi / V^2), y = eta, beta = 1/sqrt(1 - v^2/V^2)
tau = sp.symbols('tau', positive=True)
beta = 1 / sp.sqrt(1 - v**2 / V**2)
xi, eta = wx * tau, wy * tau
X = beta * (xi + v * tau); T = beta * (tau + v * xi / V**2); Y = eta
ux = sp.simplify(X / T); uy = sp.simplify(Y / T)
print('1. dx/dt =', ux, '; check vs Einstein:', sp.simplify(ux - (wx + v) / (1 + v * wx / V**2)) == 0)
print('   dy/dt =', uy, '; check vs Einstein:',
      sp.simplify(uy - sp.sqrt(1 - (v / V)**2) * wy / (1 + v * wx / V**2)) == 0)

# 2. General formula (printed p. 906, cos in denominator) vs derived |U|
U2_derived = sp.simplify((ux**2 + uy**2).subs({wx: w * sp.cos(a), wy: w * sp.sin(a)}))
U2_printed = ((v**2 + w**2 + 2 * v * w * sp.cos(a)) - (v * w * sp.sin(a) / V)**2) / (1 + v * w * sp.cos(a) / V**2)**2
U2_sin = ((v**2 + w**2 + 2 * v * w * sp.cos(a)) - (v * w * sp.sin(a) / V)**2) / (1 + v * w * sp.sin(a) / V**2)**2
print('2. printed (cos denom) == derived:', sp.simplify(U2_derived - U2_printed) == 0)
d = sp.simplify(U2_derived - U2_sin)
print('   de.wikisource variant (sin denom) == derived:', d == 0)
num = {v: sp.Rational(3, 5), w: sp.Rational(4, 5), V: 1}
for ang in (0, sp.pi / 3, sp.pi / 2):
    print('   alpha =', ang, ' derived U^2 =', sp.nsimplify(sp.simplify(U2_derived.subs(num).subs(a, ang))),
          ' sin-variant U^2 =', sp.nsimplify(sp.simplify(U2_sin.subs(num).subs(a, ang))))

# 3. Perpendicular case v = 3/5, w = 4/5, c = 1
Up = sp.simplify(U2_printed.subs(num).subs(a, sp.pi / 2))
print('3. perpendicular |U|^2 =', Up, ' |U| =', sp.sqrt(Up), '=', sp.N(sp.sqrt(Up), 15))

# 4. Collinear: G = a+b, E = (a+b)/(1+ab), identity G - E = a b E
A, B = sp.symbols('a b', real=True)
G = A + B; E = (A + B) / (1 + A * B)
print('4. G - E - abE simplifies to', sp.simplify(G - E - A * B * E))
print('   (G-E)/E =', sp.simplify((G - E) / E), ' (undefined when a+b=0); (G-E)/G =', sp.simplify((G - E) / G))
print('   a=1/2,b=-1/2: G =', G.subs({A: sp.Rational(1, 2), B: -sp.Rational(1, 2)}),
      'E =', E.subs({A: sp.Rational(1, 2), B: -sp.Rational(1, 2)}))
print('   a=b=3/5: E =', E.subs({A: sp.Rational(3, 5), B: sp.Rational(3, 5)}), ' G-E =',
      (G - E).subs({A: sp.Rational(3, 5), B: sp.Rational(3, 5)}), ' ab*E =',
      (A * B * E).subs({A: sp.Rational(3, 5), B: sp.Rational(3, 5)}))

# 5. Einstein's kappa-lambda form and light invariance
k, l = sp.symbols('kappa lambda', positive=True)
Ukl = ((V - k) + (V - l)) / (1 + (V - k) * (V - l) / V**2)
print('5. kappa-lambda form (kl/V) matches:', sp.simplify(Ukl - V * (2 * V - k - l) / (2 * V - k - l + k * l / V)) == 0)
print('   Saha printed form (kl/V^2) matches:', sp.simplify(Ukl - V * (2 * V - k - l) / (2 * V - k - l + k * l / V**2)) == 0)
print('   V - U =', sp.factor(sp.simplify(V - Ukl)), '(denominator = (V-kappa)(V-lambda) + V^2 > 0, so U < V)')
print('   (V+w)/(1+w/V) =', sp.simplify((V + w) / (1 + w / V)), '; de.wikisource variant (V+w)/(1+w/v) =',
      sp.simplify((V + w) / (1 + w / v)))

# 6. Order of composition for noncollinear velocities (3D boost composition, c = 1)
def compose(uvec, wvec):
    """velocity of a particle with velocity wvec in frame S', S' moving with uvec relative to S"""
    u = sp.Matrix(uvec); wv = sp.Matrix(wvec)
    u2 = (u.T * u)[0]; g = 1 / sp.sqrt(1 - u2); ud = (u.T * wv)[0]
    return sp.simplify((u + wv / g + (g / (1 + g)) * ud * u) / (1 + ud))
u1 = [sp.Rational(3, 5), 0, 0]; u2v = [0, sp.Rational(4, 5), 0]
c12 = compose(u1, u2v); c21 = compose(u2v, u1)
print('6. (3/5 x) (+) (4/5 y) =', list(c12), ' |.|^2 =', sp.simplify((c12.T * c12)[0]))
print('   (4/5 y) (+) (3/5 x) =', list(c21), ' |.|^2 =', sp.simplify((c21.T * c21)[0]))
cosang = sp.simplify((c12.T * c21)[0] / (c12.T * c12)[0])
print('   cos(angle between) =', cosang, ' angle(deg) =', sp.N(sp.acos(cosang) * 180 / sp.pi, 12))
# Sec. 5 x,y with v=3/5 (frame), w_xi=0, w_eta=4/5 (point in k):
print('   Sec.5 formulas v=3/5, w_xi=0, w_eta=4/5: dx/dt =', ux.subs({v: sp.Rational(3, 5), wx: 0, V: 1}),
      ' dy/dt =', uy.subs({v: sp.Rational(3, 5), wx: 0, wy: sp.Rational(4, 5), V: 1}))
