"""Independent numerical checks for legacy-406113f254d9 (Steidl et al. 2025).

Usage: python -I -B check_math.py      (Python >= 3.9, numpy)
No author code is imported or run. velocity_loss below is my own numpy
re-implementation of the logic read in losses_new.py (Zenodo code.zip).
"""
from fractions import Fraction as F
import math
import numpy as np

fails = []
def req(c, msg):
    print(("  PASS " if c else "  FAIL ") + msg)
    if not c:
        fails.append(msg)

# ---------------------------------------------------------------- 1. Eq. (3)/(6)
print("[1] Eq. (3) bound and Eq. (6) loss, l_lower = 0.7")
l = F(7, 10)
betas = [F(k, 100) for k in range(10, 100)]          # beta in [0.10, 0.99]
grid = [F(k, 10) for k in range(-2000, 2001)]        # v_bar in [-200, 200] step 0.1

def eq3_nonempty(vs, c):
    # set {v : c*vs < v <= vs} is non-empty iff c*vs < vs
    return c * vs < vs

def eq6(vs, v, c):
    b1, b2 = v > vs, v < c * vs
    return b1, b2

for vs, label in [(F(-100), "v_s=-100 (negative)"), (F(100), "v_s=+100 (positive control)")]:
    empty_count = sum(1 for b in betas if not eq3_nonempty(vs, l + (1 - l) * b))
    c = l + (1 - l) * F(1, 2)
    zero_hits = sum(1 for v in grid if not any(eq6(vs, v, c)))
    both = sum(1 for v in grid if all(eq6(vs, v, c)))
    print(f"  {label}: Eq.(3) empty for {empty_count}/{len(betas)} beta; beta=0.5 grid: '0 else' hits={zero_hits}, both-branch hits={both}")
    if vs < 0:
        req(empty_count == len(betas), "Eq.(3) empty for every beta when v_s<0")
        req(zero_hits == 0, "Eq.(6) zero branch unreachable on grid when v_s<0")
        req(both == 149, "both branches active on the open interval (-100,-85): 149 grid points")
    else:
        req(empty_count == 0, "positive control: Eq.(3) non-empty when v_s>0")
        req(zero_hits == 151, "positive control: zero branch hit on [85,100]: 151 grid points")
# witness values
vs, c, v = F(-100), F(85, 100), F(-90)
p1, p2 = (vs - v) ** 2, (c * vs - v) ** 2
print(f"  witness v_s=-100, beta=0.5 (c=0.85), v_bar=-90: branch1={p1}, branch2={p2}")
req(p1 == 100 and p2 == 25, "witness penalties 100 and 25 (m/yr)^2")
req(((1 - c) * vs) ** 2 == 225, "endpoint penalty ((1-c) v_s)^2 = 225")
# beta = 1 edge: interval (v_s, v_s] is empty for any sign
req(not eq3_nonempty(F(50), F(1)), "edge: beta=1 makes Eq.(3) empty even for v_s>0 (strict < with <=)")

def velocity_loss_np(v_surf, v_d, lower, beta):
    """my re-implementation of losses_new.velocity_loss (read, not run)"""
    s_s, s_d = np.sign(v_surf), np.sign(v_d)
    cf = lower + (1 - lower) * beta
    too_high = np.where(np.abs(v_surf) < np.abs(v_d), v_d - v_surf, 0.0)
    too_low = np.where((cf * v_surf - v_d) * s_s > 0, cf * v_surf - v_d, 0.0)
    diff = cf * v_surf - v_d
    return np.square(np.where(s_s * s_d < 0, diff, too_high + too_low))

vg = np.linspace(-120, -80, 4001)
L = velocity_loss_np(np.full_like(vg, -100.0), vg, 0.7, 0.5)
inside = (vg >= -100) & (vg <= -85)
req(np.all(L[inside] == 0) and np.all(L[~inside] > 0), "code-logic loss is 0 exactly on [-100,-85] and >0 outside (sign-aware)")
Lp = velocity_loss_np(np.full_like(vg, 100.0), -vg, 0.7, 0.5)
req(np.array_equal(L, Lp), "code-logic loss is mirror-symmetric (v_s -> -v_s)")

# ---------------------------------------------------------------- 2. Fourier B
print("[2] Fourier matrix variance")
rng = np.random.default_rng(42)
z = rng.standard_normal(2_000_000)
v10, vs10 = np.var(z * 10.0), np.var(z * math.sqrt(10.0))
print(f"  var(randn*10) = {v10:.2f}; control var(randn*sqrt(10)) = {vs10:.3f}")
req(abs(v10 - 100) < 0.5, "randn * gaussian_scale(10) has variance ~100, not 10")
req(abs(vs10 - 10) < 0.05, "control: scaling by sqrt(10) gives variance ~10")

# ---------------------------------------------------------------- 3. autograd partial vs total
print("[3] derivative w.r.t. coordinate column only vs total spatial derivative")
class D:
    """forward-mode dual number a + b*eps"""
    def __init__(s, a, b=0.0): s.a, s.b = a, b
    def __add__(s, o): o = o if isinstance(o, D) else D(o); return D(s.a + o.a, s.b + o.b)
    __radd__ = __add__
    def __sub__(s, o): o = o if isinstance(o, D) else D(o); return D(s.a - o.a, s.b - o.b)
    def __mul__(s, o): o = o if isinstance(o, D) else D(o); return D(s.a * o.a, s.a * o.b + s.b * o.a)
    __rmul__ = __mul__

Lx, Wy = 5000.0, 2000.0
def d_border(x, y):  # distance to rectangle border, evaluated on duals (region where x is the nearest side)
    return x if isinstance(x, D) else min(x, Lx - x, y, Wy - y)

def net(x, y, vsx, db, use_aux=True):
    """toy network outputs (H, vbar_x, vbar_y). use_aux=False -> explicit coordinate dependence only."""
    if use_aux:
        return 0.2 * db, 0.9 * vsx, D(0.0)
    return 0.2 * x + 0.0 * y, D(45.0) + 0.0 * x, D(0.0)

def div_flux(x0, y0, use_aux, mode):
    # mode 'partial': seed only the coordinate input, aux inputs held fixed (what autograd(...)[:, x_idx] does)
    # mode 'total'  : seed the coordinate and propagate through a(x, y)
    out = {}
    for axis in ("x", "y"):
        X = D(x0, 1.0 if axis == "x" else 0.0)
        Y = D(y0, 1.0 if axis == "y" else 0.0)
        if mode == "partial":
            db = D(d_border(x0, y0), 0.0)
        else:
            db = X if axis == "x" else D(d_border(x0, y0), 0.0)  # at (500,1000) nearest side is x=0, so d=x
        vsx = D(50.0, 0.0)
        H, vx, vy = net(X, Y, vsx, db, use_aux)
        out[axis] = (H, vx, vy)
    H, vx, vy = out["x"]
    Hy, _, vyy = out["y"]
    div = H.b * vx.a + H.a * vx.b + Hy.b * vy.a + H.a * vyy.b
    smooth = H.b ** 2 + Hy.b ** 2
    return div, smooth

dp, sp = div_flux(500.0, 1000.0, True, "partial")
dt, st = div_flux(500.0, 1000.0, True, "total")
print(f"  aux-dependent toy net at (500,1000): partial div={dp:.3f}, L_smooth={sp:.3f}; total div={dt:.3f}, L_smooth={st:.3f}")
req(dp == 0 and sp == 0, "partial derivative reports div=0 and L_smooth=0")
req(abs(dt - 9.0) < 1e-12 and abs(st - 0.04) < 1e-12, "total derivative gives div=+9.0 m/yr (L_mc=81) and |grad H|^2=0.04")
dp2, _ = div_flux(500.0, 1000.0, False, "partial")
dt2, _ = div_flux(500.0, 1000.0, False, "total")
req(abs(dp2 - dt2) < 1e-12, f"positive control: net without aux dependence -> partial == total ({dp2:.3f})")
# 1-D witness of the original record: H(x)=200(1-((x-2500)/2500)^2), v_s=100 x/5000, vbar=0.8 v_s(x)
x0 = 2500.0
H0, dH = 200 * (1 - ((x0 - 2500) / 2500) ** 2), 200 * (-2 * (x0 - 2500) / 2500 ** 2)
vs0, dvs = 100 * x0 / 5000, 100 / 5000
part = dH * 0.8 * vs0 + H0 * 0.0
tot = dH * 0.8 * vs0 + H0 * 0.8 * dvs
print(f"  1-D witness at x=2500: partial d(vH)/dx={part:.3f}, total={tot:.3f} m/yr")
req(abs(part) < 1e-12 and abs(tot - 3.2) < 1e-12, "1-D witness: omitted term H*0.8*v_s' = 3.20 m/yr")

# ---------------------------------------------------------------- 4. mass budget floor
print("[4] zero-net SMB minus dh/dt: floor on mean squared mass-conservation residual")
rng = np.random.default_rng(1)
n = 50 * 20                       # 10 km^2 at 100 m cells
dhdt = -0.5 + 0.3 * rng.standard_normal(n)
dhdt -= dhdt.mean() + 0.5         # mean exactly -0.5 m/yr
b_eq = rng.standard_normal(n); b_eq -= b_eq.mean()        # sum b = 0 (code)
a_code = b_eq - dhdt
print(f"  mean(a_code) = {a_code.mean():+.6f} m/yr; net source = {a_code.sum()*1e4:.3e} m^3/yr")
req(abs(a_code.mean() - 0.5) < 1e-12, "mean apparent MB = -mean(dh/dt) = +0.5 m/yr")
req(abs(a_code.sum() * 1e4 - 5.0e6) < 1e-3, "phantom source 5.0e6 m^3/yr over 10 km^2")
floor = a_code.mean() ** 2
worst = []
for k in range(200):              # random zero-sum divergence fields (land-terminating: integral = 0)
    d = rng.standard_normal(n) * rng.uniform(0.1, 5); d -= d.mean()
    worst.append(np.mean((d - a_code) ** 2))
d_best = a_code - a_code.mean()   # best zero-sum field
best = np.mean((d_best - a_code) ** 2)
print(f"  floor (mean a)^2 = {floor:.4f}; best zero-sum div gives {best:.4f}; min over 200 random = {min(worst):.4f}")
req(abs(best - 0.25) < 1e-12 and min(worst) >= floor - 1e-12, "every zero-sum divergence has mean L_mc >= 0.25 (attained by projection)")
b_ok = b_eq + dhdt.mean()         # negative control: SMB total equals total dh/dt
a_ok = b_ok - dhdt
d_ok = a_ok - a_ok.mean()
print(f"  control: sum(b) = sum(dh/dt) -> mean(a) = {a_ok.mean():+.2e}, residual {np.mean((d_ok - a_ok) ** 2):.2e}")
req(abs(a_ok.mean()) < 1e-12, "control: consistent SMB gives zero floor")

# ---------------------------------------------------------------- 5. beta_calc
print("[5] beta_calc = tanh(-4000 x + 1.5)*0.45 + 0.55")
bmax = math.tanh(1.5) * 0.45 + 0.55
xthr = (1.5 - math.atanh((0.9 - 0.55) / 0.45)) / 4000
b001 = math.tanh(-4000 * 0.001 + 1.5) * 0.45 + 0.55
print(f"  beta(0+) = {bmax:.4f}; beta > 0.9 for x < {xthr:.4e} yr/m; beta(0.001) = {b001:.4f}; inf limit = {0.55-0.45:.2f}")
req(abs(bmax - 0.9573) < 5e-5 and abs(xthr - 1.1507e-4) < 1e-8, "beta reaches 0.9573 > 0.9 for x < 1.1507e-4")

print("\nFAILED:" if fails else "\nall checks passed", fails if fails else "")
