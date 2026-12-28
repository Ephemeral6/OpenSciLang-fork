"""Independent recomputation for OpenSciLang record legacy-5c0ad26a07d9.

Source: Energies 2024, 17(12), 2854 (doi:10.3390/en17122854).
Table 1 (Crodatherm47): cp 1900 J/kgK solid / 2000 J/kgK liquid;
melting temperature 45 (solid) / 47 (liquid) degC; latent heat 210-213 kJ/kg.
Sec. 3.2 (Figure 4 text): phase change region "at 46 degC", melting range "up to 48 degC, as defined in the simulation".
Eq. (17): cp = cp_s (T<Tm), cp_m + dh/dTm (in melting range), cp_l (T>Tm); i.e. latent heat spread uniformly.
cp_m is not given numerically in the paper; scanned below.
"""
from scipy.integrate import quad

m = 2.0                 # kg
cp_s, cp_l = 1.9, 2.0   # kJ/kgK (Table 1)


def cp_app(T, Ts, Tl, L, cp_m):
    if T < Ts:
        return cp_s
    if T > Tl:
        return cp_l
    return cp_m + L / (Tl - Ts)


def Q(T0, T1, Ts, Tl, L, cp_m):
    pts = [p for p in (Ts, Tl) if T0 < p < T1]
    v, _ = quad(cp_app, T0, T1, args=(Ts, Tl, L, cp_m), points=pts or None, limit=200)
    return m * v


windows = {"Table 1 (45-47)": (45.0, 47.0), "Fig.4 sim (46-48)": (46.0, 48.0)}
print("Heating 45 -> 46 degC, m = 2 kg")
for L in (210.0, 213.0):
    for cp_m in (1.9, 1.95, 2.0):
        row = [f"{Q(45, 46, *w, L, cp_m):8.2f}" for w in windows.values()]
        print(f"  L={L:5.1f} cp_m={cp_m:4.2f}:  " + "  ".join(f"{k}={r} kJ" for k, r in zip(windows, row)))

print("Heating across both full windows, 45 -> 48 degC")
for L in (210.0, 213.0):
    for cp_m in (1.9, 1.95, 2.0):
        a, b = (Q(45, 48, *w, L, cp_m) for w in windows.values())
        print(f"  L={L:5.1f} cp_m={cp_m:4.2f}:  A={a:8.2f}  B={b:8.2f}  A-B={a - b:5.2f} kJ")

print("Heating 44 -> 50 degC (L=210, cp_m=1.95)")
for k, w in windows.items():
    q = Q(44, 50, *w, 210.0, 1.95)
    steps = sum(Q(a, a + 1, *w, 210.0, 1.95) for a in range(44, 50))
    sens = q - m * 210.0
    print(f"  {k}: Q={q:.2f}  sensible={sens:.2f}  stepwise-sum={steps:.2f}  reverse={-q:.2f} kJ")
q46 = Q(44, 50, 46, 48, 210.0, 1.95)
print(f"  omitted / correct / doubled latent: {q46 - 420:.1f} / {q46:.1f} / {q46 + 420:.1f} kJ")

# Specific enthalpy on a 0.1 K grid from 40 degC, compared with the piecewise-linear
# closed form pcm_h from the target record's Rattle draft (J/kg; transcribed from original.json)
worst = 0.0
hmax = 0.0
for s10 in (450, 460):
    for L in (210, 211, 212, 213):
        for t10 in range(400, 601):
            ts, tl = s10 / 10, s10 / 10 + 2
            h = 1000 * Q(40.0, t10 / 10, ts, tl, float(L), 1.95) / m if t10 > 400 else 0.0
            if t10 <= s10:
                f = 190 * (t10 - 400)
            elif t10 <= s10 + 20:
                f = 190 * (s10 - 400) + (195 + 50 * L) * (t10 - s10)
            else:
                f = 190 * (s10 - 400) + (195 + 50 * L) * 20 + 200 * (t10 - s10 - 20)
            worst = max(worst, abs(h - f))
            hmax = max(hmax, h)
print(f"grid enthalpy: max |quad - closed form| = {worst:.2e} J/kg; max h = {hmax:.1f} J/kg")
print("upper bound s=450,L=213:", 50 * 190 + 20 * (195 + 50 * 213) + 130 * 200,
      " s=460:", 60 * 190 + 20 * (195 + 50 * 213) + 120 * 200)
print("max |m*dh| for m=1e6:", 10**6 * 252400, " i32 max:", 2**31 - 1, " i64 max:", 2**63 - 1)

# Controls
# positive: integrating over the whole window alone must return m*(L + cp_m*dT)
for w in windows.values():
    q = Q(w[0], w[1], *w, 210.0, 1.95)
    print("control full-window", w, round(q, 4), "expected", round(m * (210 + 1.95 * (w[1] - w[0])), 4))
# negative: below any window is pure sensible heat m*cp_s*dT
print("control 40->44 (sensible only):", round(Q(40, 44, 45, 47, 210, 1.95), 4), "expected", m * cp_s * 4)
