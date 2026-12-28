"""Toy two-layer cases A-E (u = -0.2 %, b = +0.6 %) and PREM mass ratio for case E."""
from fractions import Fraction as F
from scipy.integrate import quad

u, b = F(-1, 5), F(3, 5)
avg = lambda w: u + (b - u) * w
print("A:", float(avg(F(1, 10))), float(avg(F(3, 4))), "| same-layer -0.2:", float(u + (u - u) * F(1, 10)))
print("B:", [round(float(avg(F(w).limit_denominator())), 4) for w in (0, 0.1, 0.2, 0.25, 0.3, 0.5, 0.75, 1)], "zero at w =", -u / (b - u))
print("C: bottom value for zero mean, w=0.1:", float(u - u / F(1, 10)), " w=0.75:", u - u / F(3, 4), float(u - u / F(3, 4)))
Rc = 3480.0
for top in (391.0, 891.0):
    th = 100 / top
    vol = ((Rc + 100) ** 3 - Rc**3) / ((Rc + top) ** 3 - Rc**3)
    print(f"D: window {top:.0f}: thickness frac {th:.6f}, volume frac {vol:.6f}, means {float(u)+float(b-u)*th:+.5f} / {float(u)+float(b-u)*vol:+.5f}")
V = lambda t: (Rc + t) ** 3 - Rc**3
for t in (2000 / 3, 667.0):
    a, c = 0.005 * V(t), 0.01 * V(350)
    # variant: reference density 10 % higher in the bottom 350 km, in both windows
    a10 = 0.005 * (V(t) + 0.1 * V(350))
    print(f"E: t={t:.4f}: 0.005V(t)={a:.2f} 0.01V(350)={c:.2f} ratio {c / a:.6f}  bottom-350km ref +10% ratio {1.1 * c / a10:.6f}")
def rho(r):
    x = r / 6371.0
    return 7.9565 - 6.4761 * x + 5.5283 * x**2 - 3.0807 * x**3
M = lambda t: quad(lambda h: rho(Rc + h) * (Rc + h) ** 2, 0, t)[0]
print(f"E PREM: 2M(350)/M(2000/3) = {2 * M(350) / M(2000 / 3):.6f}; needed lower/upper solid-angle ratio k = M(2000/3)/M(350) - 1 = {M(2000 / 3) / M(350) - 1:.5f}")
