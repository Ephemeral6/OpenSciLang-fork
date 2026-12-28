# Independent check of McArthur et al. (2023, TC 17, 4705) eqs. (7)-(9) / (C1)-(C5).
# Written from the paper text only; no code from the record under review is used.
import math
import numpy as np
import mpmath as mp

mp.mp.dps = 50


def params_x(rl, gam, eps, Hs, Ht):
    # Eq. (9)/(C4)
    return (math.log((1 - rl) / eps - 1) + math.log(gam - rl) - math.log(1 - gam)) / (math.log(Ht) - math.log(Hs))


def Htil(rl, gam, x, Ht):
    # Eq. (8)/(C3), explicit form
    return ((1 - gam) / (gam - rl)) ** (1 / x) * Ht


def ratio_explicit(H, rl, gam, eps, Hs, Ht):
    # N_E / p_i from Eq. (7) using explicit H~
    x = params_x(rl, gam, eps, Hs, Ht)
    Ht_ = Htil(rl, gam, x, Ht)
    return (1 - rl) * Ht_ ** x / (Ht_ ** x + H ** x)


def ratio_stable(H, rl, gam, eps, Hs, Ht):
    # Same quantity, using (H/H~)^x = (H/Ht)^x (gam-rl)/(1-gam)
    x = params_x(rl, gam, eps, Hs, Ht)
    q = (H / Ht) ** x * (gam - rl) / (1 - gam)
    return (1 - rl) / (1 + q)


def ratio_mp(H, rl, gam, eps, Hs, Ht):
    rl, gam, eps, Hs, Ht, H = map(mp.mpf, (rl, gam, eps, Hs, Ht, H))
    x = (mp.log((1 - rl) / eps - 1) + mp.log(gam - rl) - mp.log(1 - gam)) / (mp.log(Ht) - mp.log(Hs))
    Ht_ = ((1 - gam) / (gam - rl)) ** (1 / x) * Ht
    return (1 - rl) * Ht_ ** x / (Ht_ ** x + H ** x), x, Ht_


P = dict(rl=0.7, gam=0.96, eps=0.05, Hs=500.0, Ht=2800.0)  # Sect. 4.3, p. 4714
x = params_x(**P)
Ht_ = Htil(P["rl"], P["gam"], x, P["Ht"])
print("x  = %.9f   closed form ln(32.5)/ln(5.6) = %.9f" % (x, math.log(32.5) / math.log(5.6)))
print("H~ = %.6f m" % Ht_)
for H in (500.0, 2800.0):
    r = ratio_explicit(H, **P)
    rm, _, _ = ratio_mp(H, **P)
    print("H=%6.0f  N_E/p_i = %.15f  1/ratio = %.12f  mp: %s" % (H, r, 1 / r, mp.nstr(rm, 20)))
rm, xm, Hm = ratio_mp(1000, **P)
print("mpmath x = %s  H~ = %s" % (mp.nstr(xm, 15), mp.nstr(Hm, 15)))

# Pressure at H = 2800 m (rho_i is not given in the paper's text; 910 kg/m^3 is an assumption)
for rho in (910.0, 917.0):
    print("rho_i=%g g=9.81: N_E(2800) = %.4f Pa" % (rho, rho * 9.81 * 2800 * ratio_explicit(2800.0, **P)))
print("rho_i implied by 999835.2 Pa: %.6f kg/m^3" % (999835.2 / (9.81 * 2800 / 25)))

# Monotonicity on a grid, baseline parameters
Hg = np.linspace(1.0, 5000.0, 50000)
rg = np.array([ratio_stable(h, **P) for h in Hg])
print("baseline: max diff over grid = %.3e (negative => strictly decreasing)" % np.max(np.diff(rg)))

# Domain scan in eps: x > 0  <=>  eps < gam - rl (with 0 < eps < 1 - rl)
bad = 0
for eps in np.linspace(1e-4, 0.2999, 3000):
    xe = params_x(P["rl"], P["gam"], eps, P["Hs"], P["Ht"])
    if (xe > 0) != (eps < P["gam"] - P["rl"]):
        bad += 1
print("eps scan (3000 pts in (0,0.3)): mismatches between x>0 and eps<gam-rl: %d" % bad)

# Decreasing for all sampled eps in (0, gam-rl) and anchors reproduced
worst = 0.0
inc = 0
for eps in np.linspace(1e-4, 0.2599, 200):
    Q = dict(P, eps=eps)
    rs = np.array([ratio_stable(h, **Q) for h in np.linspace(10, 5000, 500)])
    inc += int(np.any(np.diff(rs) >= 0))
    worst = max(worst, abs(ratio_stable(500.0, **Q) - (1 - 0.7 - eps)), abs(ratio_stable(2800.0, **Q) - 0.04))
print("eps in [1e-4,0.2599], 200 values: non-decreasing cases = %d, worst anchor error = %.3e" % (inc, worst))

# Underflow near the domain edge
eps = 0.2599
xe = params_x(P["rl"], P["gam"], eps, P["Hs"], P["Ht"])
print("eps=0.2599: x = %.6e, explicit H~ = %r" % (xe, Htil(P["rl"], P["gam"], xe, P["Ht"])))
try:
    print("  explicit ratio at 500 m: %r" % ratio_explicit(500.0, **dict(P, eps=eps)))
except Exception as e:
    print("  explicit ratio at 500 m raises %s: %s" % (type(e).__name__, e))
print("  stable ratio at 500/2800 m: %.12f / %.12f (expect %.4f / 0.04)" % (
    ratio_stable(500.0, **dict(P, eps=eps)), ratio_stable(2800.0, **dict(P, eps=eps)), 0.3 - eps))
rmp, xmp, Hmp = ratio_mp(500.0, **dict(P, eps=eps))
print("  mpmath: H~ = %s, ratio at 500 m = %s" % (mp.nstr(Hmp, 8), mp.nstr(rmp, 15)))

# Further items (written after reading the record, own code)
xe = params_x(P["rl"], P["gam"], 0.26, P["Hs"], P["Ht"])  # exact value is 0
try:
    print("eps=0.26: float x = %r, explicit H~ = %r" % (xe, Htil(P["rl"], P["gam"], xe, P["Ht"])))
except Exception as e:
    print("eps=0.26: float x = %r, explicit H~ raises %s: %s" % (xe, type(e).__name__, e))
for eps in (0.25, 0.27):
    Q = dict(P, eps=eps)
    print("eps=%.2f x=%.9f ratio at H=100,500,2800,1e4: %s" % (
        eps, params_x(**Q), [round(ratio_stable(h, **Q), 6) for h in (100.0, 500.0, 2800.0, 1e4)]))
for h in (1.0, 100.0, 1000.0, 4000.0, 1e5):
    print("H=%8g m  N_E/p_i = %.12f" % (h, ratio_stable(h, **P)))
# N_E(H) itself (Pa) is not monotone for x>1: maximum at y = u (H/Ht)^x = 1/(x-1)
u = 0.26 / 0.04
Hmax = 2800.0 * (1 / ((x - 1) * u)) ** (1 / x)
print("x>1, N_E(H) [rho_i=910,g=9.81] peaks at H = %.3f m, N_E = %.1f Pa" % (Hmax, 910 * 9.81 * Hmax * ratio_stable(Hmax, **P)))
# N_O = rho_i g H + rho_w g B and minimum cap, with assumed rho_w=1028, g=9.81
NO = lambda H, B: 910 * 9.81 * H + 1028 * 9.81 * B
print("N_O(1028,-910) = %.6f Pa; N_O(1000,500) = %.1f Pa, implied p_w = %.1f Pa" % (NO(1028, -910), NO(1000, 500), 910 * 9.81 * 1000 - NO(1000, 500)))
for c in (0.004, 0.01):
    print("cap c=%g: max(N_O(1028,-910), c p_i) = %.4f Pa; max(-0.4e6, c p_i(4000)) = %.4f Pa" % (
        c, max(NO(1028, -910), c * 910 * 9.81 * 1028), max(-4e5, c * 910 * 9.81 * 4000)))
for n in (0.4e6, 0.25e6):
    for f in (1.005, 1.015):
        print("N=-%.2f MPa, p_w/p_i=%.3f -> H = %.0f m" % (n / 1e6, f, n / (f - 1) / (910 * 9.81)))

# Negative control: drop the ln(gam-rl)-ln(1-gam) term in Eq. (9)
xw = math.log((1 - 0.7) / 0.05 - 1) / math.log(5.6)
Hw = Htil(0.7, 0.96, xw, 2800.0)
print("neg. control (wrong x=%.6f): ratio at 500 m = %.6f (not 0.25)" % (xw, 0.3 * Hw ** xw / (Hw ** xw + 500 ** xw)))
