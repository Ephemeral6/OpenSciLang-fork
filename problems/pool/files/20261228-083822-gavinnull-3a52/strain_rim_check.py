# Arithmetic checks for legacy-2d8bccab471a (standard library only).
# Inputs are the values printed in Hill Landberg et al., Nano Lett. 25, 16304-16310 (2025):
#   p. 16307: p-down -0.06 %, p-up +0.06 % (Fig. 3f); e:0V vs e:6V mean difference 0.025 %
#   p. 16306: rim ~0.75 um, device radius 10 um (~14 %), ~1 um (>90 %)
#   p. 16306 (Fig. 1f text): FFT lobes ~+-5 um^-1 -> ~100 nm domains
#   p. 16307 (Fig. 3d text): fringes ~30 um^-1 in qx -> ~105 nm stripes
# Method: annulus area pi*(R^2 - r^2) cross-checked by counting grid cells,
# threshold radius by bisection, widths as half the real-space period,
# XLD contrast as the squared projection of E onto +P and -P.
import math

print("PFM region gap: 0.06 - (-0.06) =", round(0.06 + 0.06, 10), "percentage points")
# printed values to 2 decimals: |p-down|, p-up each in [0.055, 0.065)
print("gap range from rounding:", round(0.055 + 0.055, 10), "to", round(0.065 + 0.065, 10))


def ring_share(R, w):
    return (math.pi * R * R - math.pi * (R - w) ** 2) / (math.pi * R * R)


def ring_share_grid(R, w, n=2000):
    # count cell centres of an n x n grid over [-R, R]^2
    h = 2 * R / n
    inner2, outer2 = (R - w) ** 2, R * R
    disc = ring = 0
    for i in range(n):
        x2 = (-R + (i + 0.5) * h) ** 2
        for j in range(n):
            d2 = x2 + (-R + (j + 0.5) * h) ** 2
            if d2 <= outer2:
                disc += 1
                if d2 > inner2:
                    ring += 1
    return ring / disc


w = 0.75
for R in (10.0, 1.0, 5.0):
    print(f"R={R} um, w={w} um: formula {ring_share(R, w) * 100:.4f} %, grid {ring_share_grid(R, w) * 100:.2f} %")
for ww in (0.5, 1.0):
    print(f"R=10 um, w={ww} um: {ring_share(10.0, ww) * 100:.4f} %")

a, b = w, 100.0  # ring_share decreases with R; find R where it equals 0.9
for _ in range(200):
    m = (a + b) / 2
    a, b = (m, b) if ring_share(m, w) > 0.9 else (a, m)
print(f"ring share > 90 % for R below {a:.4f} um (bisection)")

for k, label in ((5.0, "FFT lobe"), (30.0, "qx fringe")):
    p_cyc, p_rad = 1e3 / k, 2 * math.pi * 1e3 / k
    print(f"{label} {k} um^-1: half-period {p_cyc / 2:.1f} nm if cycles/um, {p_rad / 2:.1f} nm if rad/um")

E = (1.0, 0.0)
for deg in (0, 45, 90, 137):
    P = (math.cos(math.radians(deg)), math.sin(math.radians(deg)))
    proj = [(E[0] * s * P[0] + E[1] * s * P[1]) ** 2 for s in (1, -1)]
    print(f"angle {deg} deg: 1-(E.P)^2 = {1 - proj[0]:.12f}, 1-(E.(-P))^2 = {1 - proj[1]:.12f}")
