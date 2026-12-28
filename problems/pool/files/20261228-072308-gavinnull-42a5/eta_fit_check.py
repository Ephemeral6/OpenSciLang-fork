# Independent check of Trajkovic et al., Metals 2025, 15, 410:
# Table 4 (eta_pl at Jpl = 1300 N/mm) vs Eq. (3) quadratic fit; least-squares refit.
import numpy as np

x = np.array([0.40, 0.45, 0.50, 0.55, 0.60])          # a0/W, Table 4
eta = np.array([0.971, 0.873, 0.812, 0.756, 0.689])   # eta_pl, Table 4

def eq3(r):                                           # Eq. (3), as printed
    return 1.97 - 3.28 * r + 1.91 * r**2

print("a0/W  table   Eq3     Eq3-table  rel%")
for r, e in zip(x, eta):
    f = eq3(r)
    print(f"{r:.2f}  {e:.3f}  {f:.4f}  {f - e:+.4f}  {100*(f-e)/e:+.2f}")

c = np.polyfit(x, eta, 2)                             # c2, c1, c0
print("LSQ quadratic: eta = %.4f %+.4f r %+.4f r^2" % (c[2], c[1], c[0]))
res = eta - np.polyval(c, x)
print("LSQ residuals:", np.round(res, 4), " max |res| = %.4f" % abs(res).max())
c3 = np.round(c, 2)
print("LSQ coeffs rounded to 2 d.p.: %.2f %+.2f r %+.2f r^2" % (c3[2], c3[1], c3[0]))
print("rounded-LSQ residuals:", np.round(eta - np.polyval(c3, x), 4))

# Off-node comparison: piecewise-linear table interpolation vs Eq. (3) vs unrounded LSQ fit
for r in (0.53, 0.54):
    print(f"a0/W={r}: linear interp {np.interp(r, x, eta):.4f}, Eq3 {eq3(r):.4f}, LSQ {np.polyval(c, r):.4f}")

# Geometry: model (Table 3) vs tested specimens (Table 2)
model = dict(D=82.6, W=10.8, B=2.7)
spec = {"PRNT 26": (82.60, 2.70, 12.00, 6.47), "PRNT 27": (82.60, 2.70, 12.00, 6.46),
        "PRNT 28": (82.60, 2.70, 12.20, 6.48)}
print("model W/B=%.3f D/W=%.3f" % (model["W"] / model["B"], model["D"] / model["W"]))
for k, (D, B, W, a0) in spec.items():
    print(f"{k}: a0/W={a0/W:.4f} W/B={W/B:.3f} D/W={D/W:.3f} b0={W-a0:.2f} mm"
          f" (model b0 at same a0/W: {model['W']*(1-a0/W):.2f} mm)")
