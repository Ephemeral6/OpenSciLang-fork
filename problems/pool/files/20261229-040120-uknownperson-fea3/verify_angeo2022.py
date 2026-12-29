"""Independent stdlib verification of core claims in legacy-e90406c6ee87
(Karlsson et al., 2022, Ann. Geophys. 40, 687-699, https://doi.org/10.5194/angeo-40-687-2022).
No local paths or external dependencies.
"""
import math


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def norm(a):
    return math.sqrt(dot(a, a))


print("=== 1. Three-component reversal counterexample ===")
b1 = (2.0, -1.0, 1.0)
b2 = (-1.0, 2.0, -1.0)
n_hat = (1.0 / math.sqrt(2.0), 1.0 / math.sqrt(2.0), 0.0)
print("Component products (all < 0):", [b1[i] * b2[i] for i in range(3)])
projs = [dot(tuple((1 - k / 10) * b1[i] + (k / 10) * b2[i] for i in range(3)), n_hat) for k in range(11)]
print(f"Linear interp B(t).n_hat min={min(projs):.12f}, max={max(projs):.12f}, 1/sqrt(2)={1/math.sqrt(2):.12f}")

print("\n=== 2. Rankine-Hugoniot Eq. (8) & theta_Bn sweep ===")
gamma = 5.0 / 3.0
m_sn, m_a0 = 5.0, 5.0


def r_tan(X, ma0, th):
    c = math.cos(th)
    if abs(c) < 1e-12:
        return 1.0
    man2 = (ma0 / c) ** 2
    return (man2 - 1.0) / (man2 - X)


def pd_energy(X, msn, ma0, th):
    c = math.cos(th)
    if abs(c) < 1e-12:
        br = (1.0 - 1.0 / (X * X)) - 2.0 * (X - 1.0) / (ma0 * ma0)
    else:
        r = r_tan(X, ma0, th)
        br = (1.0 - 1.0 / (X * X)) + (math.tan(th) ** 2) * (1.0 - r * r)
    return X + 0.5 * (gamma - 1.0) * X * msn * msn * br


def pd_momentum(X, msn, ma0, th):
    r = r_tan(X, ma0, th)
    return 1.0 + gamma * msn * msn * (1.0 - 1.0 / X) - 0.5 * gamma * (msn / ma0) ** 2 * math.sin(th) ** 2 * ((X * r) ** 2 - 1.0)


def solve_x(th):
    hi = min(4.0 - 1e-9, (m_a0 / math.cos(th)) ** 2 - 1e-6) if abs(math.cos(th)) > 1e-12 else 4.0 - 1e-9
    lo = 1.0 + 1e-6
    grid = [lo + (hi - lo) * i / 500 for i in range(501)]
    f = lambda X: pd_energy(X, m_sn, m_a0, th) - pd_momentum(X, m_sn, m_a0, th)
    for a, b in zip(grid, grid[1:]):
        if f(a) * f(b) <= 0.0:
            for _ in range(80):
                mid = 0.5 * (a + b)
                if f(a) * f(mid) <= 0.0:
                    b = mid
                else:
                    a = mid
            return 0.5 * (a + b)
    raise RuntimeError("No root")


for deg in (0.0, 60.0, 90.0):
    th = math.radians(deg)
    xr = solve_x(th)
    print(
        f"  theta_Bn={deg:4.0f} deg: X_root={xr:.5f}, p_d/p_u={pd_energy(xr, m_sn, m_a0, th):.6f} "
        f"(mom={pd_momentum(xr, m_sn, m_a0, th):.6f}) | fixed X=3.5: "
        f"p_energy={pd_energy(3.5, m_sn, m_a0, th):.6f}, p_momentum={pd_momentum(3.5, m_sn, m_a0, th):.6f}"
    )

x60 = solve_x(math.radians(60.0))
p60 = pd_energy(x60, m_sn, m_a0, math.radians(60.0))
vu = 800_000.0
msu = 10.0
r60 = r_tan(x60, m_a0, math.radians(60.0))
vd = math.hypot(400_000.0 / x60, 400_000.0 * math.tan(math.radians(60.0)) * r60)
p60_si = x60 + 0.5 * (gamma - 1.0) * x60 * msu ** 2 * vu ** 2 * (1.0 - (vd / vu) ** 2)
p60_km = x60 + 0.5 * (gamma - 1.0) * x60 * msu ** 2 * (vu / 1000.0) ** 2 * (1.0 - (vd / vu) ** 2)
print(f"  Printed Eq.(8) SI={p60_si:.4e} ({p60_si/p60:.3e}x), km/s={p60_km:.4e} ({p60_km/p60:.3e}x)")
p0_s, p90_s = pd_energy(solve_x(0.0), m_sn, m_a0, 0.0), pd_energy(solve_x(math.pi / 2), m_sn, m_a0, math.pi / 2)
p0_f, p90_f = pd_energy(3.5, m_sn, m_a0, 0.0), pd_energy(3.5, m_sn, m_a0, math.pi / 2)
print(f"  0->90 deg drop: self-consistent={(p90_s/p0_s-1)*100:.2f}%, fixed X=3.5={(p90_f/p0_f-1)*100:.2f}%")

print("\n=== 3. Representative Eqs. (10)-(12) frame mismatch ===")
cone = math.radians(38.0)
v_un, v_ut = -400.0 * math.cos(cone), 400.0 * math.sin(cone)
nh = (0.0, 0.0, 1.0)
vp = (v_ut, 0.0, v_un)
vpn = (0.0, 0.0, v_un)
for th_d, v_au in ((60.0, 120.0), (60.0, 220.0), (45.0, 180.0)):
    th = math.radians(th_d)
    bu = (4.0 * math.sin(th), 0.0, 4.0 * math.cos(th))
    bun = dot(nh, bu)
    vht11 = tuple(c / bun for c in cross(nh, cross(vpn, bu)))
    vht_t = tuple(c / bun for c in cross(nh, cross(vp, bu)))
    vpp12 = tuple(vp[i] - vht11[i] for i in range(3))
    vppt = tuple(vp[i] - vht_t[i] for i in range(3))
    ang = math.degrees(math.acos(min(1.0, abs(dot(vpp12, bu)) / (norm(vpp12) * norm(bu)))))
    emv = norm(cross(vpp12, bu)) * 1e-3
    br_t = 3.5 * (dot(vppt, vppt) - v_au ** 2) / (dot(vppt, vppt) - 3.5 * v_au ** 2)
    br_12 = 3.5 * (dot(vpp12, vpp12) - v_au ** 2) / (dot(vpp12, vpp12) - 3.5 * v_au ** 2)
    print(
        f"  th={th_d:.0f}, v_Au={v_au:.0f}: |v''| true={norm(vppt):.2f} vs Eq12={norm(vpp12):.2f}, "
        f"misalign={ang:.2f} deg, |E''|={emv:.3f} mV/m, Bdt/But true={br_t:+.4f} vs Eq12={br_12:+.4f}"
    )
