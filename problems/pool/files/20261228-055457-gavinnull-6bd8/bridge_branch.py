# Independent recomputation of the Fig. 4 bridge (Kirchhoff 1845, Ann. Phys. 64, p. 514)
# by branch currents (not node potentials). Orientation from Taf. V Fig. 4:
# 1: A->C, 2: B->C, 3: A->D, 4: B->D; 5: C->D (convention); Ib: B->A through the cell.
import math
import sympy as sp

w1, w2, w3, w4, w5, E, r = sp.symbols('w1 w2 w3 w4 w5 E r', positive=True)
I1, I2, I3, I4, I5, Ib = sp.symbols('I1 I2 I3 I4 I5 Ib')
eqs = [
    sp.Eq(I1 + I2 - I5, 0),                 # node C
    sp.Eq(I3 + I4 + I5, 0),                 # node D
    sp.Eq(Ib - I1 - I3, 0),                 # node A
    sp.Eq(I1*w1 + I5*w5 - I3*w3, 0),        # loop A->C->D->A
    sp.Eq(I2*w2 + I5*w5 - I4*w4, 0),        # loop B->C->D->B
    sp.Eq(Ib*r + I1*w1 - I2*w2, E),         # loop B->A->C->B through the cell
]
sol = sp.solve(eqs, [I1, I2, I3, I4, I5, Ib], dict=True)[0]
num5 = sp.factor(sp.numer(sp.together(sol[I5])))
print('symbolic I5 numerator:', num5)

for W2 in (20, 21):
    vals = {w1: 10, w2: W2, w3: 15, w4: 30, w5: 5, E: 2, r: 1}
    s = {k: sp.nsimplify(v.subs(vals)) for k, v in sol.items()}
    I = [s[I1], s[I2], s[I3], s[I4], s[I5], s[Ib]]
    print(f'w2={W2}: I1..I5, Ib =', [str(x) for x in I])
    VA = 2 - s[Ib] * 1
    VC = -s[I2] * W2          # V_B = 0, current I2 flows B->C
    VD = -s[I4] * 30
    print('   V_A, V_C, V_D =', VA, VC, VD)
    node_B = s[Ib] + s[I2] + s[I4]
    print('   node B residual', node_B)
    wrong = s[I2]*W2 - s[I5]*5 - s[I4]*30    # loop B->C->D->B with I5*w5 subtracted (negative control)
    print('   loop 2 with -I5*w5 (wrong sign):', wrong)
    print('   A->B fixed orientation, I_AC + I_CB =', s[I1] - s[I2])
    print('   Kirchhoff p.514 four equations:', s[I1]+s[I2], s[I3]+s[I4], s[I1]*10 - s[I3]*15, s[I2]*W2 - s[I4]*30)

# other numbers in the record
print('single loop K=10, w=2+3:', sp.Rational(10, 5))
R, C, U, t = 1000.0, 1e-6, 10.0, 1e-3
print('RC i(t=1ms) [mA]: %.4f' % (1e3 * U / R * math.exp(-t / (R * C))))
print('induced current [A]:', -sp.Rational(1, 2) / 2)
