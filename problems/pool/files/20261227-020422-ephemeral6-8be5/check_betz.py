"""Independent checks of West & Lele (2020, Energies 13, 1078), Eqs. (10), (13)-(16) and Sec. 5.1."""
import numpy as np
import sympy as sp
OUT = []
def say(s): print(s); OUT.append(str(s))

a, C, g1, g2 = sp.symbols("a C_T g1 g2", real=True)   # g1=<g>, g2=<g^2>
say("=== 1. Eq.(13) -> Eq.(14)")
beta13 = (1 - 4*a*g1 + 4*a**2*g2) / (1 - 2*a*g1)**2
eq14 = 4*a**2*(g2 - g1**2) / (1 - 2*a*g1)**2
d = sp.simplify(beta13 - 1 - eq14)
say(f"  beta(13) - 1 - rhs(14) simplifies to {d}  -> {'AGREE' if d == 0 else 'DISAGREE'}")
# negative control: wrong denominator
bad = 4*a**2*(g2 - g1**2) / (1 - a*g1)**2
say(f"  negative control (denominator (1-a<g>)^2): difference = {sp.simplify(beta13 - 1 - bad) != 0} (nonzero -> detected)")

say("\n=== 2. Eq.(14) with a = C'/(4+C') vs printed Eq.(15)")
sub = sp.factor(sp.simplify(eq14.subs(a, C/(4 + C))))
printed15 = 4*C**2*(g2 - g1**2) / (4 + C*(1 - g1))**2
correct15 = 4*C**2*(g2 - g1**2) / (4 + C*(1 - 2*g1))**2
say(f"  substituted: {sub}")
say(f"  equals 4C^2(<g^2>-<g>^2)/(4+C(1-2<g>))^2 : {sp.simplify(sub - correct15) == 0}")
say(f"  equals printed 4C^2(<g^2>-<g>^2)/(4+C(1-<g>))^2 : {sp.simplify(sub - printed15) == 0}")
say(f"  printed/correct = {sp.factor(sp.simplify(printed15/correct15))}")
# direct example from the definition beta = <u^2>/<u>^2 with u = 1 - 2 a g
def beta_def(gvals, w, Ct):
    aa = Ct / (4 + Ct); u = 1 - 2*aa*np.asarray(gvals, float); w = np.asarray(w, float) / np.sum(w)
    return (w @ u**2) / (w @ u)**2, u
for gv, w, Ct in [([0, 1], [1, 1], 2.0), ([0.2, 0.9, 0.5], [1, 2, 3], 1.33), ([0, 1], [3, 1], 4.0)]:
    b, u = beta_def(gv, w, Ct)
    ww = np.asarray(w, float) / sum(w); G1 = ww @ np.asarray(gv, float); G2 = ww @ np.asarray(gv, float)**2
    cor = float(correct15.subs({C: Ct, g1: G1, g2: G2})); pr = float(printed15.subs({C: Ct, g1: G1, g2: G2}))
    say(f"  g={gv} w={w} C'={Ct}: u={np.round(u,4).tolist()} (min u>0: {u.min()>0}); beta-1 by definition {b-1:.6f};"
        f" correct(15) {cor:.6f}; printed(15) {pr:.6f}")
say("  exact fractions for g in {0,1}, equal weights, C'=2: "
    f"definition {sp.nsimplify(sp.Rational(5,9)/sp.Rational(4,9) - 1)}, correct {sp.nsimplify(correct15.subs({C:2, g1:sp.Rational(1,2), g2:sp.Rational(1,2)}))},"
    f" printed {sp.nsimplify(printed15.subs({C:2, g1:sp.Rational(1,2), g2:sp.Rational(1,2)}))}")
say("  range of the bracket for 0<=g<=1:  (1-<g>) in [0,1]; (1-2<g>) in [-1,1]  (Eq.16 text says 'between -1 and +1')")

say("\n=== 3. Eq.(10) terms i, ii on an ideal 1-D streamtube (rho=U=A_T=1)")
Ct_p = sp.Rational(2); aa = Ct_p / (4 + Ct_p); ud = 1 - aa; uw = 1 - 2*aa
Aa, Ab = ud / 1, ud / uw            # mass conservation, far upstream/downstream areas
CT_betz = Ct_p * (1 - aa)**2
say(f"  a={aa}, u_disk={ud}, u_wake={uw}, A_a={Aa}, A_b={Ab}; classical C_T = C'(1-a)^2 = {CT_betz} = 4a(1-a) = {4*aa*(1-aa)}")
mom_flux = lambda A, u: A*u**2                  # rho*A*u^2 (beta=1)
term_rho = (mom_flux(Aa, 1) - mom_flux(Ab, uw)) / sp.Rational(1, 2)
term_half = sp.Rational(1, 2)*(mom_flux(Aa, 1) - mom_flux(Ab, uw)) / sp.Rational(1, 2)
say(f"  term i with rho (correct momentum flux): {term_rho}  -> equals C_T: {term_rho == CT_betz}")
say(f"  term i as printed with (1/2)rho:          {term_half}  -> equals C_T: {term_half == CT_betz}")
cst = sp.symbols("c")
term_ii_shift = (Aa*cst - Ab*cst) / sp.Rational(1, 2)
say(f"  term ii change under P -> P + c (end caps only, [.]^xa_xb): {sp.simplify(term_ii_shift)}  (c=1: {term_ii_shift.subs(cst,1)})")
say(f"  lateral-surface pressure force for uniform c: c*(A_b - A_a)/(1/2) = {sp.simplify(cst*(Ab-Aa)/sp.Rational(1,2))} -> cancels the shift")
say("  energy analogue Eq.(7) term ii, [A<u P>] under shift: c*(A_a*U - A_b*u_w)/(1/2) = "
    f"{sp.simplify(cst*(Aa*1 - Ab*uw)/sp.Rational(1,2))} (mass conservation -> gauge invariant)")

# general a, symbolic
A_ = sp.symbols("a_", positive=True)
Aa_g, Ab_g, uw_g = 1 - A_, (1 - A_) / (1 - 2*A_), 1 - 2*A_
half_g = sp.simplify(sp.Rational(1, 2)*(Aa_g - Ab_g*uw_g**2) / sp.Rational(1, 2))
full_g = sp.simplify((Aa_g - Ab_g*uw_g**2) / sp.Rational(1, 2))
say(f"  general a: term i with rho = {sp.factor(full_g)} (=4a(1-a)); with (1/2)rho = {sp.factor(half_g)} (= C_T/2)")
say(f"  general a: end-cap term ii shift per unit c = {sp.factor(sp.simplify((Aa_g - Ab_g)/sp.Rational(1,2)))} (nonzero for 0<a<1/2)")
Cq = sp.Rational(133, 100); aq = Cq/(4+Cq)
say(f"  positive control, Table 2 (C'=1.33): Betz C_T = {float(4*aq*(1-aq)):.4f} (printed 0.75), C_P = {float(4*aq*(1-aq)**2):.4f} (printed 0.56)")

say("\n=== 4. Lower bounds beta>=1, alpha>=1 (u_x>=0)")
rng = np.random.default_rng(20261227)
bmin = np.inf; amin = np.inf; holder = np.inf
for _ in range(100000):
    n = rng.integers(2, 12); w = rng.random(n); w /= w.sum(); u = rng.random(n) * rng.choice([1, 5])
    bb = (w @ u**2) / (w @ u)**2; aa_ = (w @ u**3) / (w @ u)**3
    bmin = min(bmin, bb); amin = min(amin, aa_); holder = min(holder, aa_ - bb**1.5)
say(f"  100000 random positive-weight samples, u>=0: min beta = {bmin:.6f}, min alpha = {amin:.6f}, min(alpha - beta^1.5) = {holder:.2e} (Hoelder: alpha >= beta^1.5)")
w = np.array([0.99, 0.01]); u = np.array([1.1, -5.0])
say(f"  constructed reverse-flow case u=[1.1,-5.0], weights [0.99,0.01]: beta = {(w@u**2)/(w@u)**2:.4f}, alpha = {(w@u**3)/(w@u)**3:.4f}"
    " (alpha<1 possible only with u_x<0; beta stays >=1)")
say("  Sec. 5.1 upstream beta range [0.991,1.003]: lower end < 1 -> incompatible with Eq.(8) for any positive area weights")

say("\n=== 5. Sec. 5.1 'C_P modified by at most 3.5%' with factor alpha^2/beta")
A = np.array([0.984, 1.009]); B = np.array([0.991, 1.003])
vals = (A[:, None]**2) / B[None, :]
say(f"  alpha^2/beta corners: {np.round(vals,5).tolist()}; min {vals.min():.5f} ({(vals.min()-1)*100:+.2f}%), max {vals.max():.5f} ({(vals.max()-1)*100:+.2f}%)")
say(f"  max |deviation| = {np.abs(vals-1).max()*100:.2f}% -> 'at most 3.5%': {round(np.abs(vals-1).max()*100,1) <= 3.5}")
B1 = np.array([1.0, 1.003]); v1 = (A[:, None]**2) / B1[None, :]
say(f"  if beta forced >= 1: min {(v1.min()-1)*100:+.2f}%, max {(v1.max()-1)*100:+.2f}%")
say(f"  if also alpha>=beta^1.5>=1 (u_x>=0): alpha^2/beta >= beta^2 >= 1, max = 1.009^2/1 = {1.009**2:.5f} -> range +0.00% to {(1.009**2-1)*100:+.2f}%")
open("check_betz_output.txt", "w", encoding="utf-8").write("\n".join(OUT) + "\n")
