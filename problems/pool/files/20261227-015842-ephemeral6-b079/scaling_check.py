"""Recheck of Canet, Bortolotti & Bottasso (2021) WES 6, 601, Table 6 (scaling factors) against Table 7 diameters."""
D_full = 178.3
D = {"W": 54.0, "S": 27.0, "T": 2.8}
# Table 6 as printed (denominators of 1:x)
table6 = {
  "Length":    ("n",     1.0, {"W": 3.30, "S": 6.60, "T": 63.68}),
  "Time":      ("sqrt",  0.5, {"W": 1.82, "S": 2.57, "T": 7.98}),
  "Mass":      ("n^3",   3.0, {"W": 36,   "S": 288,  "T": 258214}),
  "Rotor speed": ("sqrt", 0.5, {"W": 1.82, "S": 2.57, "T": 7.98}),
  "Wind speed":  ("sqrt", 0.5, {"W": 1.82, "S": 2.57, "T": 7.98}),
  "Reynolds":  ("n^1.5", 1.5, {"W": 6,    "S": 16.97, "T": 508}),
  "Stiffness": ("n^5",   5.0, {"W": 392,  "S": 12558, "T": 32360}),
}
def decimals(x):
    s = repr(float(x)); return 0 if float(x).is_integer() else len(s.split(".")[1])
def check(r_of, exp_override=None, label=""):
    bad = []
    for q, (lab, e, cols) in table6.items():
        for m, printed in cols.items():
            ee = exp_override.get((q, m), e) if exp_override else e
            val = r_of(m) ** ee
            h = 0.5 * 10 ** (-decimals(printed))
            # allow round-half either way: |val - printed| <= h (+1e-9)
            if abs(val - printed) > h + 1e-9:
                bad.append((q, m, printed, round(val, 4)))
    print(f"{label}: cells not reproduced -> {bad}")
    return bad
exact = lambda m: D_full / D[m]
print("r exact:", {m: exact(m) for m in D})
check(exact, label="exact diameter ratio, printed exponents")
rT = exact("T")
print("T stiffness target r^5 = %.6e ; ratio printed/target = r^5/32360 = %.2f" % (rT**5, rT**5/32360))
print("with 63.68: r^5 = %.6e ; ratio = %.2f" % (63.68**5, 63.68**5/32360))
print("r^2.5 exact = %.3f ; 63.68^2.5 = %.3f" % (rT**2.5, 63.68**2.5))
print("63.68 +- 0.005 -> r^5 in [%.5e, %.5e]" % (63.675**5, 63.685**5))
# negative / alternative controls
check(exact, exp_override={("Stiffness", "T"): 2.5}, label="T stiffness exponent 2.5 (exact r)")
check(lambda m: {"W": 3.30, "S": 6.60, "T": 63.68}[m], label="rounded length ratios from Table 6")
check(lambda m: {"W": 3.30, "S": 6.60, "T": 63.68}[m], exp_override={("Stiffness", "T"): 2.5}, label="rounded ratios + T exponent 2.5")
# Table 7 consistency (Froude): rpm ~ sqrt(r), mass ~ r^3, hub ~ r, freq ~ sqrt(r)
full = dict(hub=119.0, mass=42496, rpm=8.9, f_flap=0.57, f_edge=0.72)
t7 = {"W": dict(hub=36.04, mass=1180, rpm=16.2, f_flap=1.04, f_edge=1.31),
      "S": dict(hub=18.02, mass=148,  rpm=22.9, f_flap=1.46, f_edge=1.85),
      "T": dict(hub=1.87,  mass=0.16, rpm=71.1, f_flap=4.52, f_edge=5.77)}
for m in D:
    r = exact(m)
    pred = dict(hub=full["hub"]/r, mass=full["mass"]/r**3, rpm=full["rpm"]*r**.5,
                f_flap=full["f_flap"]*r**.5, f_edge=full["f_edge"]*r**.5)
    print(m, {k: (t7[m][k], round(pred[k], 4), "%+.2f%%" % (100*(t7[m][k]/pred[k]-1))) for k in pred})
# Frequency implied by the paper's own relation f ~ sqrt(EJ / (rho l^6)), rho ratio = 1 under Froude
for lab, Kratio in (("K ratio = r^-5", rT**-5), ("K ratio = 1/32360", 1/32360)):
    fr = (Kratio / rT**-6) ** 0.5
    print("%s: f_M/f_P = %.4f -> flap %.3f Hz, edge %.3f Hz (Table 7: 4.52, 5.77)" % (lab, fr, 0.57*fr, 0.72*fr))
