# Independent check of legacy-182150597cbf against Zhang et al. 2025,
# J. Phys.: Conf. Ser. 3041 012020, sec. 3.1 eqs (5)-(9), eq (2), sec. 3.2 / Fig. 3.
from fractions import Fraction as F
import sympy as sp


def cbrt_exact(q):
    """Exact rational cube root, or None if q is not a rational cube."""
    q = F(q)
    n = round(float(q.numerator) ** (1 / 3)) if q.numerator >= 0 else None
    d = round(float(q.denominator) ** (1 / 3))
    if n is not None and n ** 3 == q.numerator and d ** 3 == q.denominator:
        return F(n, d)
    return None


def j_eq7(Nu, Re, Pr):
    return F(Nu) / (F(Re) * cbrt_exact(Pr))


def jf_eq9(Nu, Re, Pr, f):
    return F(Nu) / (F(Re) * cbrt_exact(Pr) * F(f))


print("== C1: exact j/f with Nu=10, f=2 ==")
for Re in (1000, 4000):
    for Pr in (F(1), F(8), F(27, 1000)):
        a = j_eq7(10, Re, Pr) / F(2)   # eq (7) then divide by f
        b = jf_eq9(10, Re, Pr, 2)      # eq (9) directly
        print(f"Re={Re} Pr={Pr}: j={j_eq7(10, Re, Pr)}  j/f via (7)/f={a}  via (9)={b}  equal={a == b}")
print("negative control: Pr=2 has rational cube root?", cbrt_exact(2))

print("== C1b: symbolic identity (9) == (7)/(8) ==")
rho, u, dh, mu, hV, lam, Pr, dP, dL = sp.symbols("rho u d_h mu h_V lambda Pr DeltaP DeltaL", positive=True)
Re_s = rho * u * dh / mu
Nu_s = hV * dh / lam
j_s = Nu_s / (Re_s * Pr ** sp.Rational(1, 3))
f_s = dP / dL * dh / (rho * u ** 2 / 2)
jf9 = Nu_s / (Re_s * Pr ** sp.Rational(1, 3) * f_s)
print("simplify((7)/(8) - (9)) =", sp.simplify(j_s / f_s - jf9))

print("== C2: units of eq (6) with h_V from eq (2) ==")
from sympy.physics.units import watt, meter, kelvin
from sympy.physics.units.systems.si import dimsys_SI
from sympy.physics.units import Quantity
h_area = watt / meter**2 / kelvin           # eq (3): q/(Tw-Tf)
S_over_V = meter**2 / meter**3              # eq (2): S_V/V, area per volume
h_vol = h_area * S_over_V
lam_u = watt / meter / kelvin
Nu_units = sp.simplify(h_vol * meter / lam_u)
Nu_area = sp.simplify(h_area * meter / lam_u)
Nu_fix = sp.simplify(h_vol * meter**2 / lam_u)
print("h_V units:", sp.simplify(h_vol))
print("Nu = h_V d_h / lambda units:", Nu_units)
print("control Nu = h d_h / lambda units:", Nu_area)
print("alt Nu = h_V d_h^2 / lambda units:", Nu_fix)

print("== C3: percentages from sec. 3.2 / Conclusions / Fig. 3 ==")
def lower(a, b):  # % by which (1+b) is lower than (1+a), a,b are % increases over FHE
    return (1 - (1 + F(b) / 100) / (1 + F(a) / 100)) * 100

def rng(a, b, ha, hb):
    vals = [lower(a + sa * ha, b + sb * hb) for sa in (-1, 1) for sb in (-1, 1)]
    return float(min(vals)), float(max(vals))

h = F(1, 200)   # half unit of 0.01 %
h1 = F(1, 20)   # half unit of 0.1 %
q = lower(F("40.56"), F("34.09"))
print(f"heat: EKCHE lower than KCHE by {float(q):.4f} %  (paper: 4.61 %)  rounding range of inputs (2 dp):",
      tuple(round(x, 4) for x in rng(F('40.56'), F('34.09'), h, h)))
p = lower(F("324.2"), F("121.9"))
print(f"dP: EKCHE lower than KCHE by {float(p):.4f} %  (paper: 47.7 %)  rounding range (1 dp):",
      tuple(round(x, 4) for x in rng(F('324.2'), F('121.9'), h1, h1)))
pb = lower(F("176.8"), F("121.9"))
print(f"dP: EKCHE lower than BCCHE (Fig.3b 176.8 %) by {float(pb):.4f} %  (paper: 19.84 % abstract, 19.8 % text)  range:",
      tuple(round(x, 4) for x in rng(F('176.8'), F('121.9'), h1, h1)))
qb = lower(F("31.24"), F("34.09"))
print(f"control: EKCHE vs BCCHE heat 'lower by' {float(qb):.4f} % (negative = EKCHE higher)")
