"""Part A (Joukowsky) and Part B (mesh-unit) checks for Water 2024, 16, 3492.
Standard library only. Run: python -I checks.py
Figure readings below come from digitize.py (fig8_output.txt)."""
import math

print("== A. Joukowsky pressure rise ==")
B = 2.1e9
fig_peak, fig_trough, fig_base = 7.907, 2.013, 4.988   # bar, centre-line readings (fig8_output.txt)
print(f"figure 8 pipe: rise {fig_peak-fig_base:.3f} bar, drop {fig_base-fig_trough:.3f} bar")
for rho in (997.0, 998.2, 1000.0):
    a = math.sqrt(B / rho)
    for dv in (0.2, 0.8):
        dp = rho * a * dv / 1e5
        ok = abs((fig_peak - fig_base) - dp) <= 0.15
        print(f"rho0={rho:6.1f}  a={a:7.1f} m/s  dv={dv}  dp={dp:6.3f} bar  within 0.15 of figure rise: {ok}")
print("-- negative controls (wall elasticity; other bulk modulus) --")
rho = 998.2
for name, E, e, D in [("steel D=0.1 m e=5 mm", 2.0e11, 0.005, 0.1),
                      ("PVC D=0.1 m e=5 mm", 3.0e9, 0.005, 0.1)]:
    a = math.sqrt(B / rho / (1 + B * D / (E * e)))
    dp = rho * a * 0.2 / 1e5
    print(f"{name}: a={a:7.1f} m/s dp={dp:.3f} bar  within 0.15: {abs((fig_peak-fig_base)-dp) <= 0.15}")
for Bx in (2.0e9, 2.2e9):
    dp = math.sqrt(Bx * rho) * 0.2 / 1e5
    print(f"B={Bx/1e9} GPa: dp={dp:.3f} bar (not separable from 2.1 GPa at this reading accuracy)")
print("period check (rigid wall): 4L/a for L=6.5 m: %.4f s, L=26.5 m: %.4f s"
      % (4 * 6.5 / math.sqrt(B / rho), 4 * 26.5 / math.sqrt(B / rho)))

print("\n== B. Mesh size units ==")
h = 0.1
for L, V, A in [(6.5, 0.0026, 1.35), (26.5, 0.0106, 5.51)]:
    w = V / (L * h)
    Acalc = 2 * (L * h + L * w + h * w)
    print(f"pipe L={L}: span w = V/(L h) = {w*1000:.3f} mm; area 2(Lh+Lw+hw) = {Acalc:.4f} m^2 (table {A})")
print("TV+pipes: V = 0.0058 + 20*h*w = %.4f (table 0.0138); A = 2.98 + 2*(20*h+20*w) = %.3f (table 7.15)"
      % (0.0058 + 20 * h * 0.004, 2.98 + 2 * (20 * h + 20 * 0.004)))

def estimate(L, s, h1, g=1.2, layers=None):
    """cells/nodes of a straight 2D channel, one cell in span.
    Inflation from each wall: h1*g^k until layer >= s (or fixed number of layers)."""
    n, tot, t = 0, 0.0, h1
    while (layers is None and t < s) or (layers is not None and n < layers):
        tot += t; n += 1; t *= g
        if tot > h / 2: break
    core = max(h - 2 * tot, 0.0)
    ny = 2 * n + max(round(core / s), 0)
    nx = round(L / s)
    return n, tot, ny, nx, nx * ny, 2 * (nx + 1) * (ny + 1)

table = {6.5: (65969, 135240), 26.5: (268509, 550200)}
for label, s, h1, layers in [("target 4 mm, first 0.4 mm (m-reading)", 0.004, 0.0004, None),
                             ("same, ANSYS default 5 layers (control)", 0.004, 0.0004, 5),
                             ("literal 0.004 mm, first 0.0004 mm", 0.004e-3, 0.0004e-3, None)]:
    for L in (6.5, 26.5):
        n, tot, ny, nx, cells, nodes = estimate(L, s, h1, layers=layers)
        tc, tn = table[L]
        print(f"{label}; L={L}: layers/side={n}, inflation={tot*1000:.2f} mm, ny={ny}, nx={nx}, "
              f"cells={cells:.4g} ({cells/tc-1:+.1%}), nodes={nodes:.4g} ({nodes/tn-1:+.1%})")

print("-- y+ cross-check (U = 1 m/s, nu = 1.0e-6 m^2/s, eps = 0.1 mm) --")
def colebrook(Re, rel):
    f = 0.02
    for _ in range(100):
        f = (-2 * math.log10(rel / 3.7 + 2.51 / (Re * math.sqrt(f)))) ** -2
    return f
nu, U = 1.0e-6, 1.0
for Dh in (0.1, 0.2):
    Re = U * Dh / nu
    f = colebrook(Re, 1e-4 / Dh)
    ut = U * math.sqrt(f / 8)
    print(f"Dh={Dh} m: Re={Re:.0f}, f={f:.4f}, u_tau={ut:.4f} m/s; y+(0.4 mm)={0.0004*ut/nu:.1f}, "
          f"y+(0.2 mm, cell centre)={0.0002*ut/nu:.1f}, y+(0.0004 mm)={0.0004e-3*ut/nu:.3f}")
