# Independent recomputation from arXiv:2508.06341v2 (Matur, Hawke, Andersson),
# Table 1 (HR, 221 m, 300 km detector, 7 ms post-merger) and Table 2 (MR/LR).
# Values typed by hand from the PDF text; units as in the table headers.
import itertools
import numpy as np

a = np.array([0.0, 0.1, 0.2, 0.3, 0.4, 0.5])
# Table 1, Q2.6a0 ... Q2.6a05 (with neutrino transport, HR)
M_fast = np.array([1.570, 0.047, 0.280, 1.190, 2.250, 1.290])  # 1e-5 Msun
M_ej = np.array([0.020, 0.056, 0.047, 0.120, 0.296, 0.589])     # 1e-2 Msun
M_disk = np.array([0.028, 0.056, 0.061, 0.104, 0.129, 0.151])   # Msun


def r2(x, y):
    slope, icpt = np.polyfit(x, y, 1)
    res = y - (slope * x + icpt)
    return 1 - np.sum(res**2) / np.sum((y - y.mean())**2), slope, icpt


def show(name, x, y):
    r, s, c = r2(x, y)
    print(f"{name:34s} R2={r:.4f} slope={s:+.4f} intercept={c:+.4f}")
    return r


print("Positive controls (paper Sec. 3.1 quotes R2 ~0.77 for M_ej, 0.97 for M_disk, first six models):")
show("M_ej  a=0..0.5", a, M_ej)
show("M_disk a=0..0.5", a, M_disk)
print()
print("Target:")
r_all = show("M_fast a=0..0.5 (6 pts)", a, M_fast)
r_drop = show("M_fast a=0.1..0.5 (5 pts)", a[1:], M_fast[1:])

# Rounding sensitivity: each tabulated value uncertain by +-0.0005 (last digit)
lo6 = hi6 = r_all
lo5 = hi5 = r_drop
for signs in itertools.product([-1, 1], repeat=6):
    y = M_fast + 0.0005 * np.array(signs)
    v6 = r2(a, y)[0]
    v5 = r2(a[1:], y[1:])[0]
    lo6, hi6 = min(lo6, v6), max(hi6, v6)
    lo5, hi5 = min(lo5, v5), max(hi5, v5)
print(f"rounding range (+-0.0005 on each value, corner search): 6 pts [{lo6:.4f},{hi6:.4f}], 5 pts [{lo5:.4f},{hi5:.4f}]")

# Negative control: shuffled M_fast should not reproduce R2 0.6387 generically
rng = np.random.default_rng(0)
vals = [r2(a[1:], rng.permutation(M_fast[1:]))[0] for _ in range(2000)]
print(f"negative control: R2 of 2000 random permutations of the 5 pts: median={np.median(vals):.4f}")
print()

print("Resolution comparisons (Table 2):")
d0 = abs(1.570 - 0.544)
print(f"|HR-MR| M_fast at a=0            = {d0:.3f} e-5 Msun (LR 0.286 -> |HR-LR| = {abs(1.570-0.286):.3f})")
steps = np.diff(M_fast)
for i, s in enumerate(steps):
    print(f"step a={a[i]:.1f}->{a[i+1]:.1f}: {s:+.3f} e-5 Msun, |step|<={d0:.3f}? {abs(s) <= d0}")
print(f"count |step| <= {d0:.3f}: {int(np.sum(np.abs(steps) <= d0))} of {len(steps)}")
print(f"net change a=0.1->0.5: {M_fast[5]-M_fast[1]:+.3f} e-5 Msun")
print(f"sum of positive steps a=0.1->0.5: {steps[1:][steps[1:] > 0].sum():+.3f} e-5 Msun")
print(f"net change a=0->0.5:   {M_fast[5]-M_fast[0]:+.3f} e-5 Msun")
print(f"a=0.8 M_ej MR/HR = 5.186/0.780 = {5.186/0.780:.3f}")
print(f"a=0.8 M_ej NN/HR = 3.38/0.780  = {3.38/0.780:.3f}")
print(f"a=0.8 MR M_ej / a=0.7 HR M_ej = 5.186/2.050 = {5.186/2.050:.3f} (text: 'approximately 2.5')")
print(f"a=0 M_ej |HR-MR| = {abs(0.020-0.029):.3f} vs step a=0.1->0.2 |{0.047-0.056:.3f}| (1e-2 Msun)")
print()

print("Further Table 1 items (a=0..0.8, HR):")
a9 = np.arange(9) / 10
cols = {
    "M_ej": [0.020, 0.056, 0.047, 0.120, 0.296, 0.589, 1.230, 2.050, 0.780],
    "M_fast": [1.570, 0.047, 0.280, 1.190, 2.250, 1.290, 9.070, 26.150, 88.630],
    "M_fb": [0.110, 0.250, 0.290, 0.560, 1.050, 1.730, 2.690, 3.690, 1.610],
    "M_disk": [0.028, 0.056, 0.061, 0.104, 0.129, 0.151, 0.110, 0.143, 0.153],
    "M_sp1": [0.021, 0.029, 0.104, 0.152, 0.102, 0.276, 0.556, 1.652, 2.373],
    "M_sp2": [0.42, 1.00, 1.82, 2.46, 5.80, 12.20, 29.10, 47.40, 72.30],
}
for k, v in cols.items():
    v = np.array(v)
    dec = [f"{a9[i]:.1f}->{a9[i+1]:.1f}" for i in range(8) if v[i+1] < v[i]]
    print(f"{k:7s} R2(a=0..0.5)={r2(a, v[:6])[0]:.4f} decreasing steps: {dec}")
sp1 = np.array(cols["M_sp1"][:8]) * 1e-2
sp2 = np.array(cols["M_sp2"][:8]) * 1e-4
print(f"M_sp1 range excl a08: {sp1.min():.3e}..{sp1.max():.3e} Msun (text Sec.3.2: 2.1e-3..1.652e-2)")
print(f"M_sp2 range excl a08: {sp2.min():.3e}..{sp2.max():.3e} Msun (text Sec.3.2: 4.21e-5..4.74e-3)")
print(f"M_sp1/M_sp2 at max {sp1.max()/sp2.max():.3f}, at min {sp1.min()/sp2.min():.3f}")
print(f"M_fast(a=0.8) = {88.630e-5:.3e} Msun (abstract of v2 PDF: ~3e-4); NN {27.700e-5:.3e}; MR {22.60e-5:.3e}")
print(f"Roberts+2016 0.08 Msun vs Q2.6a07 M_ej {2.050e-2:.4f} Msun: ratio {0.08/2.050e-2:.3f} (text: 'our model yields about four times more')")

# OLS slope standard error, M_fast
for lab, x, y in [("6 pts", a, M_fast), ("5 pts", a[1:], M_fast[1:])]:
    n = len(x)
    s, c = np.polyfit(x, y, 1)
    sxx = np.sum((x - x.mean())**2)
    se = np.sqrt(np.sum((y - s*x - c)**2) / (n - 2) / sxx)
    print(f"M_fast {lab}: slope/se = {s/se:.3f}; slope/(|HR-MR|/sqrt(Sxx)) = {s/(d0/np.sqrt(sxx)):.3f}")
print()

print("Kerr / units (M_BH = 3.6 Msun gravitational mass, fixed):")
G, c_, Ms = 6.67430e-11, 299792458.0, 1.98847e30
mc = (3.6*1.4)**0.6 / 5.0**0.2
print(f"chirp mass = {mc:.4f} Msun; Q = {3.6/1.4:.4f}")
L1 = G*Ms/c_**2  # m per Msun
for aa in (0.0, 0.5, 0.8):
    mirr = 3.6*np.sqrt((1+np.sqrt(1-aa**2))/2)
    z1 = 1 + (1-aa**2)**(1/3)*((1+aa)**(1/3)+(1-aa)**(1/3))
    z2 = np.sqrt(3*aa**2+z1**2)
    risco = 3 + z2 - np.sqrt((3-z1)*(3+z1+2*z2))
    print(f"a={aa}: M_irr={mirr:.4f} Msun, areal horizon radius 2GM_irr/c^2={2*mirr*L1/1e3:.3f} km, r_isco={risco:.4f} M = {risco*3.6*L1/1e3:.3f} km")
rho = Ms*1e3/(L1*100)**3
print(f"density unit Msun/(GMsun/c^2)^3 = {rho:.4e} g/cm^3; 6.2e6 g/cm^3 = {6.2e6/rho:.4e} code units")
T5 = 5.0*G*Ms/c_**3
print(f"G(5 Msun)/c^3 = {T5*1e6:.3f} us; 7 ms = {7e-3/T5:.1f} M_tot; 13 ms = {13e-3/T5:.1f} M_tot")
print(f"221 m = {221/(3.6*L1):.4f} M_BH; 346 m = {346/(3.6*L1):.4f} M_BH; 4.5 km = {4500/(3.6*L1):.4f} M_BH; GM_BH/c^2 = {3.6*L1/1e3:.3f} km")
print()
print("Other Table 1/2 ratios:")
print(f"a=0 relative |HR-MR|/HR: M_ej {0.009/0.020:.3f}, M_fast {1.026/1.570:.3f}, M_fb {0.025/0.110:.3f}, M_disk {0.001/0.028:.3f} (text: ~45 and 65 per cent)")
print(f"a=0 HR/NN: M_fast {1.570/0.612:.3f}, M_ej {0.020/0.019:.3f}, M_sp1 {0.021/0.013:.3f}; NN/HR M_sp2 {3.31/0.42:.3f}")
print(f"a07/a01: M_sp1 {1.652/0.029:.2f}, M_sp2 {47.40/1.00:.2f}; a07/a04: M_sp1 {1.652/0.102:.2f}, M_sp2 {47.40/5.80:.2f} (text Sec.3.2: ~47 and ~8 'in both')")
print(f"a=0.8 |HR-MR|/HR: M_fast {abs(88.63-22.60)/88.63:.3f}, M_fb {abs(1.610-1.204)/1.610:.3f}, M_disk {abs(0.153-0.103)/0.153:.3f}")
