"""Secondary checks: Eq.(15) typo impact, exact equal-X invariant, literal reading,
series-resistance illustration, integer-interface arithmetic."""
import itertools
from fractions import Fraction as Fr
from fivephase_check import ROWS, X, NAMES

xs = [X[n] for n in NAMES]
PSI, PHI, THE, GAM = range(4)


def term(f, order, xs, typo=False):
    # order: list of defect indices in the order they are added
    prod, added = 1, 0
    for i in order:
        denom = 1 - added
        prod *= (1 - f[i] / denom) ** xs[i]
        added += f[i]
    return prod


def avg(f, xs, typo=False):
    tot = 0
    for order in itertools.permutations(range(4)):
        if typo and order == (PHI, GAM, PSI, THE):
            # Eq.(15) C term 2 as printed: Theta(f3/(1-(f1+f2+f4))) Psi(f1/(1-(f2+f4)))
            # Gamma(f4/(1-f3)) Phi(f2)  [order of addition Phi, Gamma, Psi, Theta]
            t = ((1 - f[THE] / (1 - f[PSI] - f[PHI] - f[GAM])) ** xs[THE]
                 * (1 - f[PSI] / (1 - f[PHI] - f[GAM])) ** xs[PSI]
                 * (1 - f[GAM] / (1 - f[THE])) ** xs[GAM]
                 * (1 - f[PHI]) ** xs[PHI])
        else:
            t = term(f, order, xs)
        tot += t
    return tot / 24


maxd = 0
for name, k0, kt, *fp in ROWS:
    f = [v / 100 for v in fp]
    a, b = k0 * avg(f, xs), k0 * avg(f, xs, typo=True)
    maxd = max(maxd, abs(a - b))
    print(f"{name:13s} correct={a:.4f} with_Eq15_typo={b:.4f} diff={b-a:+.4f}")
print(f"max |typo effect| = {maxd:.4f} W/(m K)")

# exact equal-X invariant and literal reading, rational arithmetic
f = [Fr(1, 10), Fr(1, 10), Fr(1, 10), Fr(1, 5)]
ex = sum(term(f, o, [2] * 4) for o in itertools.permutations(range(4))) / 24
lit = 0
for o in itertools.permutations(range(4)):
    p, added = Fr(1), Fr(0)
    for i in o:
        p *= (1 - f[i]) ** 2 / (1 - added)
        added += f[i]
    lit += p
print("equal X=2 dilution:", ex, "expected", (1 - sum(f)) ** 2, "literal:", lit / 24)

# two-phase reduction, exact
f = [Fr(1, 10), Fr(1, 5), Fr(0), Fr(0)]
five = sum(term(f, o, [7, 2, 2, 2]) for o in itertools.permutations(range(4))) / 24
eq10 = Fr(1, 2) * ((1 - f[0] / (1 - f[1])) ** 7 * (1 - f[1]) ** 2 + (1 - f[1] / (1 - f[0])) ** 2 * (1 - f[0]) ** 7)
print("two-phase reduction:", five, eq10, five == eq10)

# series-resistance illustration (inputs are illustrative: lam_s=2.8, lam_p=0.025, l=1 um)
for L in (Fr(1, 2000), Fr(1, 1000)):
    ka = L / ((L - Fr(1, 10**6)) / Fr(14, 5) + Fr(1, 10**6) / Fr(1, 40))
    print("series k_app L =", float(L), "m:", float(ka))

# integer interface arithmetic
print("k0=2800 mW, f=0.5, X=2:", Fr(2800) * Fr(1, 2) ** 2, "mW/(m K)")
print("q(500um), q(1000um) for 0.7 W/(m K), dT=100 K:", 0.7 * 100 / 5e-4, 0.7 * 100 / 1e-3)
print("bit widths:", (10**6 * 10**28).bit_length(), (10**28).bit_length(), (10**19).bit_length(), (10**9).bit_length())
v = Fr(2800 * 7545**7, 10**28)
print("X=7 p=2455bp k0=2800:", float(v), "floor uW:", (v * 1000).numerator // (v * 1000).denominator)
