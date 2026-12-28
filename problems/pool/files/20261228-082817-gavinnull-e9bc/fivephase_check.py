"""Independent recomputation of the five-phase model of Ghai, Chen & Baddour,
Coatings 2019, 9, 101 (Eq. 11-16), against Table 8 and Table 9.

Phase assignment (Sec. 4, Eq. 13-16 and Sec. 4.2 / Table 3):
  f1 -> Psi, microcracks (<100 nm),       X = 7
  f2 -> Phi, open randomly oriented pores, X = 1.66
  f3 -> Theta, non-flat porosity,          X = 1.7
  f4 -> Gamma, penny-shaped cracks,        X = 2 (Table 4 range 1.2-2)
Each defect function: G(f) = (1 - f)^X  (Eq. 11).
Iterative dilution (Eq. 8-10): the defect added j-th gets argument
f_j / (1 - sum of fractions added before it). Eq. 12: average of 24 orders.
"""
import itertools, math

X = {"Psi": 7.0, "Phi": 1.66, "Theta": 1.7, "Gamma": 2.0}

# (name, k0 W/(m K), table k, f_microcrack, f_open, f_nonflat, f_penny) in %
ROWS = [
    ("Molybdenum",   142, 15.76, 13,   9,    13,   15.5),
    ("8YSZ",         2.8, 1.18,  6.2,  1.25, 14.3, 2.8),
    ("8YSZ (H.T)",   2.8, 1.60,  2.8,  5.2,  11.7, 1),
    ("22MSZ",        2.2, 1.14,  5,    4.5,  6.9,  2.5),
    ("22MSZ (H.T)",  2.2, 1.35,  3,    10.4, 1.4,  2),
    ("25CSZ",        2.8, 1.175, 6.5,  3.9,  8.3,  5),
    ("25CSZ (H.T)",  2.8, 1.93,  1.9,  5.1,  3.8,  3.1),
    ("HOSP",         2.8, 1.12,  9.4,  3.6,  3.5,  2.5),
    ("HOSP (H.T)",   2.8, 1.36,  8,    2.2,  3,    1.2),
    ("FC",           2.8, 1.2,   7.2,  6,    3.1,  5),
    ("FC (H.T)",     2.8, 1.79,  2,    5.8,  4.7,  4.4),
    ("AS",           2.8, 1.33,  6.87, 4.99, 4.05, 2),
    ("AS (H.T)",     2.8, 1.56,  4.8,  2,    7.8,  1.5),
]
NAMES = ["Psi", "Phi", "Theta", "Gamma"]


def dilution(f, xs):
    tot = 0.0
    for order in itertools.permutations(range(4)):
        prod, added = 1.0, 0.0
        for i in order:
            prod *= (1 - f[i] / (1 - added)) ** xs[i]
            added += f[i]
        tot += prod
    return tot / 24


def literal(f, xs):
    # Typeset reading of Eq. 13-16: G_i(f_i) / (1 - sum of f added before it),
    # i.e. the division sits outside the function.
    tot = 0.0
    for order in itertools.permutations(range(4)):
        prod, added = 1.0, 0.0
        for i in order:
            prod *= (1 - f[i]) ** xs[i] / (1 - added)
            added += f[i]
        tot += prod
    return tot / 24


def simple_product(f, xs):
    return math.prod((1 - fi) ** x for fi, x in zip(f, xs))


def main():
    xs = [X[n] for n in NAMES]
    xs12 = xs[:3] + [1.2]
    print(f"{'sample':13s} {'table':>6s} {'dil24':>8s} {'dev%':>7s} "
          f"{'single-order min..max':>21s} {'literal':>8s} {'prod':>8s} {'dil(XG=1.2)':>11s}")
    worst = 0.0
    for name, k0, kt, *fp in ROWS:
        f = [v / 100 for v in fp]
        kd = k0 * dilution(f, xs)
        dev = 100 * (kd - kt) / kt
        worst = max(worst, abs(dev))
        singles = []
        for order in itertools.permutations(range(4)):
            prod, added = 1.0, 0.0
            for i in order:
                prod *= (1 - f[i] / (1 - added)) ** xs[i]
                added += f[i]
            singles.append(k0 * prod)
        print(f"{name:13s} {kt:6.3f} {kd:8.4f} {dev:+7.3f} "
              f"{min(singles):10.4f}..{max(singles):9.4f} "
              f"{k0*literal(f, xs):8.4f} {k0*simple_product(f, xs):8.4f} "
              f"{k0*dilution(f, xs12):11.4f}")
    print(f"max |dev| (24-order average, X_Gamma=2): {worst:.3f}%")

    # Controls
    # 1) single phase f=(0.2,0,0,0): must equal (1-0.2)^7
    print("control single phase:", dilution([0.2, 0, 0, 0], xs), 0.8 ** 7)
    # 2) equal X: iterative dilution of any order equals (1-f_total)^X exactly
    print("control equal X=1.5:", dilution([0.05, 0.06, 0.07, 0.08], [1.5] * 4), (1 - 0.26) ** 1.5)
    # 3) two-phase reduction matches Eq. 10
    f1, f2 = 0.1, 0.05
    eq10 = 0.5 * ((1 - f1 / (1 - f2)) ** 7 * (1 - f2) ** 1.66 + (1 - f2 / (1 - f1)) ** 1.66 * (1 - f1) ** 7)
    print("control Eq.10:", dilution([f1, f2, 0, 0], xs), eq10)


if __name__ == "__main__":
    main()
