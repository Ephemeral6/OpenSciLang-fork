"""Mesh / Joukowsky checks for Zeidan et al., Water 2024, 16, 3492 (Table 1, p. 4; Sec. 2, p. 5).

Standard library only: python -I mesh_checks.py
"""
from math import isqrt, sqrt, log10

# Table 1: name, length (m), nodes, elements, volume (m^3), area (m^2)
T1 = [("Pipe (Short)", 6.5, 135240, 65969, 0.0026, 1.35),
      ("Tesla Valve", 6.5, 289760, 141643, 0.0058, 2.98),
      ("Pipe (Long)", 26.5, 550200, 268509, 0.0106, 5.51),
      ("Tesla Valve with Pipes", 26.5, 714596, 348977, 0.0138, 7.15)]
h = 0.100  # pipe height (m), p. 4

print("1) one-cell-thick nx*ny hexahedral grid: E = nx*ny, N = 2(nx+1)(ny+1)")
for name, L, N, E, V, A in T1:
    s = N // 2 - 1 - E          # nx + ny
    disc = s * s - 4 * E
    r = isqrt(disc) if disc >= 0 else -1
    if N % 2 == 0 and r * r == disc:
        nx, ny = (s + r) // 2, (s - r) // 2
        ok = nx * ny == E and 2 * (nx + 1) * (ny + 1) == N
        print(f"  {name}: nx+ny={s}, disc={disc}={r}^2 -> nx={nx}, ny={ny}; "
              f"check E={nx*ny}, N={2*(nx+1)*(ny+1)} {ok}; L/nx={1000*L/nx:.4f} mm")
    else:
        print(f"  {name}: nx+ny={s}, disc={disc} not a perfect square (sqrt={sqrt(abs(disc)):.3f})")

print("2) rows across 100 mm: first 0.4 mm, growth 1.2, core cells 4 mm")
print(f"  uniform 4 mm: {h/0.004:.0f} rows")
for n in range(3, 18):
    t = sum(0.0004 * 1.2 ** k for k in range(n))
    core = h - 2 * t
    rows = 2 * n + max(0, round(core / 0.004))
    print(f"  {n:2d} layers/side: layer stack {1000*t:.2f} mm, core {1000*core:.2f} mm -> {rows} rows")

print("3) span thickness and areas")
for name, L, N, E, V, A in T1:
    if "Pipe (" in name:
        w = V / (L * h)
        Ab = 2 * (L * h + L * w + h * w)
        print(f"  {name}: V/(L h) = {1000*w:.3f} mm; area 2(Lh+Lw+hw) = {Ab:.4f} m^2 (Table {A})")
w_lit = 0.004e-3
print(f"  literal 0.004 mm: short-pipe volume {6.5*h*w_lit:.2e} m^3; "
      f"cells ~ {(6.5/w_lit)*(h/w_lit):.1e}")
print(f"  TV + added long-pipe area: 2.98 + (5.51 - 1.35) = {2.98 + 5.51 - 1.35:.2f} m^2 (Table 7.15); "
      f"volume 0.0058 + 0.0080 = {0.0058 + 0.0106 - 0.0026:.4f} (Table 0.0138)")

print("4) y+ at U = 1 m/s, first cell 0.4 mm (cell-centre 0.2 mm and wall-adjacent 0.4 mm)")
for nu in (0.89e-6, 1.0e-6):
    Re = 1.0 * 0.2 / nu  # Dh = 2h for a wide channel
    f = 0.02
    for _ in range(50):  # Colebrook, eps = 0.1 mm
        f = (-2 * log10(0.1e-3 / 0.2 / 3.7 + 2.51 / (Re * sqrt(f)))) ** -2
    ut = sqrt(f / 8) * 1.0
    Rex = 1.0 * 0.1 / nu
    cf = (2 * log10(Rex) - 0.65) ** -2.3  # Schlichting flat plate
    ut2 = sqrt(cf / 2) * 1.0
    print(f"  nu={nu:.2e}: Colebrook f={f:.4f}, y+={0.2e-3*ut/nu:.1f}-{0.4e-3*ut/nu:.1f}; "
          f"Schlichting cf={cf:.5f}, y+={0.2e-3*ut2/nu:.1f}-{0.4e-3*ut2/nu:.1f}")
print(f"  literal 0.0004 mm: y+ ~ {0.4e-6*ut/1.0e-6:.3f}")

print("5) Joukowsky dp = dv*sqrt(B*rho0), period 4L/a")
for B in (2.0e9, 2.1e9, 2.2e9):
    for rho in (997.0, 1000.0):
        a = sqrt(B / rho)
        print(f"  B={B/1e9:.1f} GPa rho0={rho:.0f}: a={a:.1f} m/s, dp(0.2)={0.2*rho*a/1e5:.4f} bar, "
              f"dp(0.8)={0.8*rho*a/1e5:.3f} bar, 4L/a: 6.5 m {4*6.5/a:.4f} s, 26.5 m {4*26.5/a:.4f} s")
a0 = sqrt(2.1e9 / 997)
print(f"  ideal first trough after inlet reflection: 5 - dp = {5 - 0.2*sqrt(2.1e9*1000)/1e5:.3f}"
      f"-{5 - 0.2*sqrt(2.1e9*997)/1e5:.3f} bar")
print(f"  a needed for 4*6.5/a = 0.060 s: {4*6.5/0.060:.0f} m/s -> dp(0.2) = {0.2*997*4*6.5/0.060/1e5:.3f} bar")
print(f"  length for 4L/a = 0.059 s at a={a0:.0f}: {0.059*a0/4:.1f} m")
