"""Independent recomputation for Tigera, Benson & Mays, Hydrology 2023, 10, 98.
Usage: python -I check_tigera.py SUPPORTING.xlsx
Reads only raw pixel counts (columns D, G, N, Q of sheet 'Image Analysis') and
recomputes everything else from the paper's stated inputs.
Requires openpyxl. Standard library otherwise."""
import sys, math, statistics as st
import openpyxl

# ---------- 1. Paper inputs (Sec. 2.1, 2.3) ----------
b_cm, n, L_cm, D_cm2s = 1.2, 0.36, 0.1, 2.14e-5
Q_mlmin = {1: 60, 2: 30, 3: 15, 4: 7.5}
TABLE1 = {1: 320, 2: 160, 3: 80, 4: 40}

def radius_cm(V_ml):          # cylinder of height b, porosity n
    return math.sqrt(V_ml / (math.pi * b_cm * n))

def pe(Q, V_ml, velocity="pore"):
    q = (Q / 60) / (2 * math.pi * radius_cm(V_ml) * b_cm)   # Darcy flux cm/s
    v = q / n if velocity == "pore" else q
    return v * L_cm / D_cm2s

out = []
P = out.append
P("== 1. Characteristic radius and Peclet numbers (Table 1) ==")
P(f"r(40 mL) = {radius_cm(40)*10:.2f} mm (paper: 54 mm)")
for k in Q_mlmin:
    P(f"exp {k}: Pe(r at 40 mL) = {pe(Q_mlmin[k],40):7.2f}  Pe(r=5.4 cm exact) = "
      f"{(Q_mlmin[k]/60)/(2*math.pi*5.4*b_cm*n)*L_cm/D_cm2s:7.2f}  table = {TABLE1[k]}")
P("negative control (Darcy flux instead of pore velocity): " +
  ", ".join(f"{pe(Q_mlmin[k],40,'darcy'):.1f}" for k in Q_mlmin))
P("negative control (diameter instead of radius, 2r): " +
  ", ".join(f"{pe(Q_mlmin[k],40)/2:.1f}" for k in Q_mlmin))

P("\n== 2. Critical Peclet range (Sec. 4) ==")
for V in (30, 40, 60):
    P(f"exp 4, V={V} mL: Pe = {pe(7.5,V):.2f};  exp 3, V={V} mL: Pe = {pe(15,V):.2f}")
V160 = 40 * (pe(15, 40) / pe(7.5, 40)) ** 2
P(f"exp 3 volume at which Pe equals exp-4 Pe at 40 mL: {V160:.1f} mL (paper: 160 mL)")
P(f"exp 3 volume at which Pe equals exp-4 Pe at 30 mL: {30*4:.1f} mL")

P("\n== 3. Viscosity (Eq. 3, Sharqawy et al. 2010) and mobility ratio ==")
def mu(T):
    return 4.2844e-5 + 1.0 / (0.157 * (T + 64.993) ** 2 - 91.296)
for T in (0, 11, 22, 73, 100):
    P(f"mu({T} C) = {mu(T):.4e} Pa s")
P(f"R(11,73) = {math.log(mu(11)/mu(73)):.4f} (paper 1.2);  R(0,100) = {math.log(mu(0)/mu(100)):.4f} (paper 1.9)")
P(f"R from rounded mu (1.3e-3/3.9e-4) = {math.log(1.3e-3/3.9e-4):.4f}")
P(f"negative control (ratio inverted, invading/defending): R = {math.log(mu(73)/mu(11)):.4f}")
P(f"negative control (log10 instead of ln): R = {math.log10(mu(11)/mu(73)):.4f}")

P("\n== 4. Density decrease (Sec. 2.2: '2.4% from 11 C to 72 C') ==")
def rho_kell(T):  # Kell 1975, kg/m3, 1 atm
    return (999.83952 + 16.945176*T - 7.9870401e-3*T**2 - 46.170461e-6*T**3
            + 105.56302e-9*T**4 - 280.54253e-12*T**5) / (1 + 16.879850e-3*T)
P(f"positive control: rho(4 C) = {rho_kell(4):.3f}, rho(25 C) = {rho_kell(25):.3f}, rho(100 C) = {rho_kell(100):.3f}")
for Th in (72, 73):
    rc, rh = rho_kell(11), rho_kell(Th)
    P(f"11->{Th} C: (rc-rh)/rc = {100*(rc-rh)/rc:.3f} %, (rc-rh)/rh = {100*(rc-rh)/rh:.3f} %")
P(f"22->73 C (room -> hot): {100*(rho_kell(22)-rho_kell(73))/rho_kell(22):.3f} %")

P("\n== 5. Self-diffusion of water at 22 C (Speedy-Angell fit; parameters from memory, see record) ==")
def Dsa(Tc, D0=1.635e-8, Ts=215.05, g=2.063):
    return D0 * ((Tc + 273.15) / Ts - 1) ** g * 1e4   # cm2/s
for Tc in (11, 22, 25, 73):
    P(f"D({Tc} C) = {Dsa(Tc):.3e} cm2/s")

# ---------- 6. Image analysis from raw pixel counts ----------
wb = openpyxl.load_workbook(sys.argv[1], data_only=True)
ws = wb["Image Analysis"]
px_per_2in = ws["I1"].value
mm_per_px = 50.8 / px_per_2in
P("\n== 6. Image analysis (raw pixel counts; scale %d px per 2 in -> %.6f mm/px) ==" % (px_per_2in, mm_per_px))
start = {1: 8, 2: 23, 3: 38, 4: 53}
data = {}
for run, r0 in start.items():
    for i in range(6):
        V = 10 * (i + 1)
        for sc, row in (("BL", r0 + 2*i), ("TR", r0 + 2*i + 1)):
            data[(run, V, sc)] = dict(
                Abin=ws[f"D{row}"].value * mm_per_px**2, Pbin=ws[f"G{row}"].value * mm_per_px,
                Amor=ws[f"N{row}"].value * mm_per_px**2, Pmor=ws[f"Q{row}"].value * mm_per_px)
            assert ws[f"B{r0+2*i}"].value == V
P("exp 4 perimeters (mm): V  binBL  binTR  d%   morBL  morTR  d%")
for V in range(10, 70, 10):
    a, t = data[(4, V, "BL")], data[(4, V, "TR")]
    P(f"  {V:2d} {a['Pbin']:7.1f} {t['Pbin']:7.1f} {100*(t['Pbin']/a['Pbin']-1):6.1f}  "
      f"{a['Pmor']:6.1f} {t['Pmor']:6.1f} {100*(t['Pmor']/a['Pmor']-1):6.1f}")
tb = max(range(10, 70, 10), key=lambda V: data[(4, V, "TR")]["Pbin"])
tm = max(range(10, 70, 10), key=lambda V: data[(4, V, "TR")]["Pmor"])
P(f"binary: max test {data[(4,tb,'TR')]['Pbin']:.1f} mm at {tb} mL; control same V {data[(4,tb,'BL')]['Pbin']:.1f}; "
  f"ratio-1 = {100*(data[(4,tb,'TR')]['Pbin']/data[(4,tb,'BL')]['Pbin']-1):.2f} %  (paper 5883, 4005, 47 %)")
P(f"morph : max test {data[(4,tm,'TR')]['Pmor']:.1f} mm at {tm} mL; control same V {data[(4,tm,'BL')]['Pmor']:.1f}; "
  f"ratio-1 = {100*(data[(4,tm,'TR')]['Pmor']/data[(4,tm,'BL')]['Pmor']-1):.2f} %  (paper 649, 416, 56 %)")
P("negative control (max test / max control over all V): binary %.1f %%, morph %.1f %%" % (
  100*(data[(4,tb,'TR')]['Pbin']/max(data[(4,V,'BL')]['Pbin'] for V in range(10,70,10))-1),
  100*(data[(4,tm,'TR')]['Pmor']/max(data[(4,V,'BL')]['Pmor'] for V in range(10,70,10))-1)))
P("negative control (both at 60 mL): binary %.1f %%, morph %.1f %%" % (
  100*(data[(4,60,'TR')]['Pbin']/data[(4,60,'BL')]['Pbin']-1), 100*(data[(4,60,'TR')]['Pmor']/data[(4,60,'BL')]['Pmor']-1)))

P("\nruns 1-3 at 60 mL, test vs control perimeter (paper: lower, comparable, lower):")
for run in (1, 2, 3):
    a, t = data[(run, 60, "BL")], data[(run, 60, "TR")]
    P(f"  run {run}: binary {100*(t['Pbin']/a['Pbin']-1):6.1f} %, morph {100*(t['Pmor']/a['Pmor']-1):6.1f} %")

P("\nTable 2 (final 60 mL areas, mean +- SE over the 4 runs):")
groups = {}
for key, sc, col in (("control binary", "BL", "Abin"), ("control morph", "BL", "Amor"),
                     ("test binary", "TR", "Abin"), ("test morph", "TR", "Amor")):
    xs = [data[(r, 60, sc)][col] for r in (1, 2, 3, 4)]
    groups[key] = xs
    P(f"  {key:15s} mean {st.mean(xs):7.1f}  SE(sd/sqrt4) {st.stdev(xs)/2:6.1f}  "
      f"[neg. control: SD {st.stdev(xs):6.1f}; pop-SE {st.pstdev(xs)/2:6.1f}]")
P("  paper: control 6610+-150 / 6540+-202; test 6108+-654 / 6025+-728")
allx = sum(groups.values(), [])
P(f"  all 16 final areas: mean {st.mean(allx):.1f}, SE {st.stdev(allx)/4:.1f}  (paper text: ~6300 +- 200)")
theo60 = 60000 / (12 * n)
P(f"  theoretical cylinder area at 60 mL = {theo60:.1f} mm2; ratio mean/theory = {st.mean(allx)/theo60:.3f} (paper: ~half)")

def welch(x, y):
    mx, my = st.mean(x), st.mean(y)
    vx, vy = st.variance(x)/len(x), st.variance(y)/len(y)
    t = (mx - my) / math.sqrt(vx + vy)
    df = (vx+vy)**2 / (vx**2/(len(x)-1) + vy**2/(len(y)-1))
    return t, df
for a_, b_ in (("control binary", "test binary"), ("control morph", "test morph"),
               ("control binary", "control morph"), ("test binary", "test morph")):
    t, df = welch(groups[a_], groups[b_])
    P(f"  Welch t {a_} vs {b_}: t = {t:.3f}, df = {df:.2f}")
P("  (two-sided 5% critical t: df=3 -> 3.182, df=6 -> 2.447)")

P("\ntheoretical cylinder perimeter vs exp-4 morph control (Sec. 3.2 'slightly larger'):")
for V in range(10, 70, 10):
    th = 2 * math.pi * radius_cm(V) * 10
    P(f"  V={V}: theory {th:6.1f} mm, control {data[(4,V,'BL')]['Pmor']:6.1f} mm, ratio {data[(4,V,'BL')]['Pmor']/th:.3f}")
print("\n".join(out))
