"""Extra checks for legacy-699c1130c17f: sign-change thresholds in Rn, VPD sensitivity,
a bilinear toy model for Eq. (4), and Table 2 row sums typed from the PDF (p. 3696)."""
import sympy as sp
from fractions import Fraction as Fr
import pet_check as pc   # reuses the symbolic Eq. (2) definitions (prints its own report first)
T, R, u, V, g = pc.T, pc.R, pc.u, pc.V, pc.g
gam = 0.0665
print("\n=========== pet_extra ===========")
for name, expr in (("direct", pc.pet_direct), ("annualised", pc.pet_annualised)):
    d = sp.diff(expr, T).subs({T: 25, u: 3, V: 2, g: gam})
    Rc = sp.nsolve(d, R, 1000)
    print(f"{name:10s}: dPET/dT1|VPD = 0 at Rn = {float(Rc):.2f} MJ m-2 yr-1 (negative below)")
for name, expr in (("direct", pc.pet_direct), ("annualised", pc.pet_annualised)):
    s = float(sp.diff(expr, V).subs({T: 15, u: 2, V: 2, R: 3000, g: gam}))
    print(f"{name:10s}: dPET/dVPD at T1=15, u=2 = {s:.3f} mm/yr/kPa")
# bilinear toy model: E(x) = sum D_k x_k + b03 x0 x3, x_k from 0 (1980) to 1 (2010); change = E(1)-E(0)
D = [Fr(10), Fr(0), Fr(0), Fr(10), Fr(0)]; b = Fr(4)
def E(x): return sum(D[k]*x[k] for k in range(5)) + b*x[0]*x[3]
Ectl = E([1]*5) - E([0]*5)
Esim = []
for i in range(5):
    x1 = [1]*5; x1[i] = 0          # factor i held at its 1980 value
    Esim.append(E(x1) - E([0]*5))
n = 5
C = [(sum(Esim[k] for k in range(n) if k != i) - (n - 2)*Esim[i])/(n - 1) for i in range(n)]
print("bilinear toy: E_CTL =", Ectl, " E_sim =", [str(e) for e in Esim], " C =", [str(c) for c in C], " sum C =", sum(C))
# classical alternative (E_CTL - E_sim_i) for comparison
print("               E_CTL - E_sim_i =", [str(Ectl - e) for e in Esim])
tab = {"GLEAM3.0a": ([30.34, 4.03, 0.79, 27.32, 0.06], [25.07, 7.27, 0.08, 4.87, 0.18]),
       "EartH2Observe-En": ([42.70, 4.65, 0.44, 24.88, 0.06], [19.94, 4.90, 0.02, 2.30, 0.10]),
       "GLDAS2.0-Noah": ([31.27, 4.17, 0.93, 20.88, 0.10], [23.67, 13.73, 0.01, 5.17, 0.07]),
       "MERRA-Land": ([26.77, 5.60, 0.08, 29.09, 0.06], [30.43, 6.46, 0.22, 0.87, 0.42])}
for k, (p, m) in tab.items():
    print(f"Table 2 {k:17s}: row sum = {sum(p)+sum(m):.2f} %, P(+)+P(-) = {p[0]+m[0]:.2f} %")
