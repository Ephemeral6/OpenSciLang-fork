# Exact-rational recomputation of the worked examples (own code, trapezoid rule, Eq. (1)/(3) of
# Trajkovic et al., Metals 2025, 15, 410) and of the integer bounds of the eta_only contract.
from fractions import Fraction as Fr

W, B = Fr(108, 10), Fr(27, 10)                       # Table 3 model, mm

def eta3(x):
    return Fr(197, 100) - Fr(328, 100) * x + Fr(191, 100) * x * x

def trap(u, f):
    return sum((u[i + 1] - u[i]) * (f[i] + f[i + 1]) / 2 for i in range(len(u) - 1))

for a0, u, f in [(Fr(594, 100), [0, 1, 3, 4], [0, 10, 30, 25]),
                 (Fr(54, 10), [0, 2, 5], [0, 600, 1200])]:
    A = trap([Fr(v) for v in u], [Fr(v) for v in f])
    x = a0 / W
    e = eta3(x)
    b0 = W - a0
    J = e * A / (B * b0)
    Aback = J * B * b0 / e
    print(f"a0={float(a0)} x={x} eta={e} ({float(e)}) A_pl={A} b0={b0} J_pl={J} N/mm"
          f" = {float(J):.6f}; J*1000={J*1000} J/m^2; inverse A={Aback}")
print("triangle with same end points (0,0)-(5,1200):", Fr(1, 2) * 5 * 1200)

# monotonicity bracket 1.91(x+y)-3.28 maximal at x+y=1.2
print("bracket max:", Fr(191, 100) * Fr(12, 10) - Fr(328, 100))
print("eta range:", eta3(Fr(6, 10)), eta3(Fr(4, 10)), "vs 431/625 =", Fr(431, 625), "2409/2500 =", Fr(2409, 2500))

Wum = 10800
worst = 0
for aum in range(4320, 6481):                         # 2W<=5a<=3W
    num = 197 * Wum**2 + 191 * aum**2 - 328 * aum * Wum
    den = 100 * Wum**2
    assert num > 0 and 431 * den <= 625 * num and 2500 * num <= 2409 * den
    assert Fr(num, den) == eta3(Fr(aum, Wum))
    worst = max(worst, 197 * Wum**2 + 191 * aum**2)
print("max positive partial sum", worst, "< 4e10:", worst < 4 * 10**10, "; u64 max", 2**64 - 1)
print("guards: 5*4320=%d 2W=%d; 5*6480=%d 3W=%d; 5*4319=%d; 5*6481=%d"
      % (5 * 4320, 2 * Wum, 5 * 6480, 3 * Wum, 5 * 4319, 5 * 6481))
