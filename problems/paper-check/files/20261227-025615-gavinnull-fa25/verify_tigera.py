"""Independent recomputation of numbers in Tigera, Benson & Mays, Hydrology 2023, 10, 98.

Reads only raw inputs from the Supporting-Information workbook (pixel counts in sheet
'Image Analysis', columns D, G, N, Q; scale 1306 px per 2 in) and recomputes everything else.
Usage: python -I verify_tigera.py Tigera-Benson-Mays-Supporting-Information-2023-03-26.xlsx
Needs openpyxl and scipy.
"""
import math
import statistics as st
import sys

import openpyxl
from scipy import stats

xlsx = sys.argv[1]
wb = openpyxl.load_workbook(xlsx, data_only=False)

# ---------------------------------------------------------------- 1. Peclet numbers
print("== 1. Peclet number, Eq. (2) Pe = vL/D, radial flow in a 12 mm deep cell")
b, n, L, D = 1.2, 0.36, 0.1, 2.14e-5          # cm, -, cm, cm^2/s  (paper Sec. 2.1, 2.3)
Q = {1: 60, 2: 30, 3: 15, 4: 7.5}              # mL/min (Table 1)


def radius(V):                                  # cm, theoretical cylinder holding V mL at porosity n
    return math.sqrt(V / (math.pi * n * b))


def pe(q_mlmin, r_cm, kind="pore"):
    darcy = q_mlmin / 60 / (2 * math.pi * r_cm * b)   # cm/s
    v = darcy / n if kind == "pore" else darcy
    return v * L / D


print(f"r(40 mL) = {10*radius(40):.3f} mm (paper: 54 mm)")
for k in Q:
    print(f"exp {k}: Pe(pore, r=r40) = {pe(Q[k], radius(40)):7.2f}  Pe(pore, r=5.4 cm) = {pe(Q[k], 5.4):7.2f}"
          f"  | neg. controls: Darcy v {pe(Q[k], radius(40), 'darcy'):6.2f}, r=2*r40 {pe(Q[k], 2*radius(40)):6.2f}")
for k, V in [(4, 30), (4, 40), (3, 60)]:
    print(f"exp {k} at {V} mL: Pe = {pe(Q[k], radius(V)):.2f}")
# Pe ~ Q / sqrt(V): volume in exp 3 matching exp 4 at V4
for V4 in (30, 40):
    print(f"exp 3 volume matching exp 4 at {V4} mL: {V4 * (Q[3] / Q[4])**2:.1f} mL")

# ---------------------------------------------------------------- 2. viscosity / mobility ratio
print("\n== 2. Eq. (3) viscosity and R = ln(mu1/mu2), Eq. (1)")


def mu(t, c):
    return 4.2844e-5 + 1.0 / (0.157 * (t + 64.993)**2 - c)


for c, lab in [(91.296, "paper Eq.(3) constant 91.296"), (91.926, "workbook constant 91.926")]:
    m11, m73, m0, m100, m20 = (mu(t, c) for t in (11, 73, 0, 100, 20))
    print(f"{lab}: mu(20C)={m20*1e3:.5f} mPa s, mu(11)={m11*1e3:.5f}, mu(73)={m73*1e3:.5f}, "
          f"R={math.log(m11/m73):.4f}; mu(0)={m0*1e3:.4f}, mu(100)={m100*1e3:.4f}, Rmax={math.log(m0/m100):.4f}")
print(f"rounded values in text: R = ln(1.3e-3/3.9e-4) = {math.log(1.3/0.39):.4f}; ln(1.8/0.28) = {math.log(1.8/0.28):.4f}")
print(f"neg. controls: inverted ratio {math.log(mu(73, 91.296)/mu(11, 91.296)):.3f}, "
      f"log10 {math.log10(mu(11, 91.296)/mu(73, 91.296)):.3f}")

# ---------------------------------------------------------------- 3. density (secondary formula)
print("\n== 3. density drop, Sharqawy et al. (2010) pure-water polynomial (coefficients from memory)")


def rho_sh(t):
    return 999.9 + 2.034e-2*t - 6.162e-3*t**2 + 2.261e-5*t**3 - 4.657e-8*t**4


print(f"positive control rho(4)={rho_sh(4):.3f}, rho(25)={rho_sh(25):.3f}")
for th in (72, 73):
    rc, rh = rho_sh(11), rho_sh(th)
    print(f"11->{th} C: /cold {100*(rc-rh)/rc:.3f} %, /hot {100*(rc-rh)/rh:.3f} %, /1000 {100*(rc-rh)/1000:.3f} %")

# ---------------------------------------------------------------- 4. image analysis
print("\n== 4. image analysis from raw pixel counts")
ws = wb["Image Analysis"]
px_per_mm = 1306 / 2 / 25.4
mm_per_px = 1 / px_per_mm
first_row = {1: 8, 2: 23, 3: 38, 4: 53}
data = {}   # (run, V, scen, method) -> (area_mm2, perim_mm)
for run, r0 in first_row.items():
    for i, V in enumerate(range(10, 70, 10)):
        for j, scen in enumerate(("BL", "TR")):
            row = r0 + 2*i + j
            assert ws[f"C{row}"].value == scen and ws[f"M{row}"].value == scen
            assert (ws[f"B{r0+2*i}"].value, ws[f"L{r0+2*i}"].value) == (V, V)
            data[(run, V, scen, "bin")] = (ws[f"D{row}"].value * mm_per_px**2, ws[f"G{row}"].value * mm_per_px)
            data[(run, V, scen, "mor")] = (ws[f"N{row}"].value * mm_per_px**2, ws[f"Q{row}"].value * mm_per_px)
print(f"scale: {mm_per_px:.6f} mm/px")

print("-- Table 2 (60 mL, mean +/- SE over 4 runs)")
for scen, lab in (("BL", "control"), ("TR", "test")):
    out = []
    for m in ("bin", "mor"):
        a = [data[(r, 60, scen, m)][0] for r in range(1, 5)]
        out.append(f"{m}: {st.mean(a):.1f} +/- {st.stdev(a)/2:.1f} (sd {st.stdev(a):.1f}, pop-SE {st.pstdev(a)/2:.1f})")
    print(f"{lab:8s}", " | ".join(out))
allA = [data[(r, 60, s, m)][0] for r in range(1, 5) for s in ("BL", "TR") for m in ("bin", "mor")]
cyl = 60000 / (n * 12) * 1.0
print(f"all 16 final areas: mean {st.mean(allA):.1f}, SE {st.stdev(allA)/4:.1f}; theory cylinder {cyl:.1f}; ratio {st.mean(allA)/cyl:.3f}")

print("-- Welch t tests on 60 mL areas (n=4 vs 4)")
g = {(s, m): [data[(r, 60, s, m)][0] for r in range(1, 5)] for s in ("BL", "TR") for m in ("bin", "mor")}
for x, y in [(("BL", "bin"), ("TR", "bin")), (("BL", "mor"), ("TR", "mor")),
             (("BL", "bin"), ("BL", "mor")), (("TR", "bin"), ("TR", "mor"))]:
    t, p = stats.ttest_ind(g[x], g[y], equal_var=False)
    print(f"{x} vs {y}: t={t:.3f}, p={p:.3f}")
for x, y in [(("BL", "bin"), ("TR", "bin")), (("BL", "mor"), ("TR", "mor"))]:
    t, p = stats.ttest_rel(g[x], g[y])
    print(f"paired by run {x} vs {y}: t={t:.3f}, p={p:.3f}")

print("-- run 4 perimeters (mm) and areas")
print(" V  method  P_ctrl   P_test   dP%    A_test/A_ctrl  shape-normalised dP% (P/sqrt(A))  P_theory  P_ctrl/P_theory")
for m in ("bin", "mor"):
    for V in range(10, 70, 10):
        Ac, Pc = data[(4, V, "BL", m)]
        At, Pt = data[(4, V, "TR", m)]
        Pth = 2 * math.pi * 10 * radius(V)
        print(f"{V:3d} {m}  {Pc:8.1f} {Pt:8.1f} {100*(Pt/Pc-1):6.2f}   {At/Ac:6.3f}         "
              f"{100*((Pt/math.sqrt(At))/(Pc/math.sqrt(Ac))-1):6.2f}                 {Pth:6.1f}   {Pc/Pth:5.3f}")
for m in ("bin", "mor"):
    Vmax = max(range(10, 70, 10), key=lambda V: data[(4, V, "TR", m)][1])
    Pt, Pc = data[(4, Vmax, "TR", m)][1], data[(4, Vmax, "BL", m)][1]
    Pcmax = max(data[(4, V, "BL", m)][1] for V in range(10, 70, 10))
    print(f"{m}: test max {Pt:.1f} mm at {Vmax} mL, control same V {Pc:.1f} -> +{100*(Pt/Pc-1):.2f} %;"
          f" vs control max {Pcmax:.1f} -> +{100*(Pt/Pcmax-1):.2f} %")

print("-- 60 mL perimeter change test vs control, runs 1-4 (%)")
for r in range(1, 5):
    print(f"run {r}: bin {100*(data[(r,60,'TR','bin')][1]/data[(r,60,'BL','bin')][1]-1):7.2f}  "
          f"mor {100*(data[(r,60,'TR','mor')][1]/data[(r,60,'BL','mor')][1]-1):7.2f}  | max over V: "
          + "  ".join(f"{m} {max(100*(data[(r,V,'TR',m)][1]/data[(r,V,'BL',m)][1]-1) for V in range(10,70,10)):6.2f}"
                      for m in ("bin", "mor")))

print("\n== 5. self-diffusion sanity check: Stokes-Einstein scaling D ~ T/mu from D(25 C) = 2.299e-5 cm^2/s")
mu_iapws = {11: 1.26915, 22: 0.95440, 25: 0.89002, 73: 0.38751}   # mPa s, IAPWS-2008 (water_props-output.txt)
for t in (11, 22, 73):
    Dt = 2.299e-5 * (t + 273.15) / 298.15 * mu_iapws[25] / mu_iapws[t]
    print(f"D({t} C) ~ {Dt:.3e} cm^2/s; Pe(exp 4, 40 mL) with this D = {pe(Q[4], radius(40)) * D / Dt:.1f}")

print("\n-- cross-check against values cached in the workbook (computed by its formulas)")
wv = openpyxl.load_workbook(xlsx, data_only=True)["Image Analysis"]
print("W3,Y3,AA3,AC3 =", [round(wv[c].value, 2) for c in ("W3", "Y3", "AA3", "AC3")],
      "W4,Y4,AA4,AC4 =", [round(wv[c].value, 2) for c in ("W4", "Y4", "AA4", "AC4")],
      "R1,R2 =", [round(wv[c].value, 2) for c in ("R1", "R2")])
mr = openpyxl.load_workbook(xlsx, data_only=True)["Mobility Ratio"]
print("Mobility Ratio sheet cached: B12,B14,B15,B23 =", [mr[c].value for c in ("B12", "B14", "B15", "B23")])
print("Mobility Ratio sheet formula B12:", wb["Mobility Ratio"]["B12"].value)
