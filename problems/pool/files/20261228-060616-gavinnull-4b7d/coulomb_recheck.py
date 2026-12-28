"""Independent recomputation of Coulomb (1785) Premier Memoire, pp. 573-576, three torsion trials.
Inputs (Mem. Acad. R. Sci. 1785, p. 573-574): micrometer 0, 126, 567 deg; separations 36, 18, 8.5 deg.
Exponent n defined by F ~ r^-n, fitted by unweighted least squares on (ln r, ln F).
"""
import math
import numpy as np

m = np.array([0.0, 126.0, 567.0])   # micrometer twist, deg
d = np.array([36.0, 18.0, 8.5])     # separation angle, deg
R = 48.0                            # arm, lignes (4 pouces, p. 573)


def fit(F, r):
    x, y = np.log(r), np.log(F)
    return -np.polyfit(x, y, 1)[0]


def two(F, r, i, j):
    return math.log(F[i] / F[j]) / math.log(r[j] / r[i])


def sphere_ratio(r_over_a, iters=200):
    """F r^2 / Q^2 for two equal conducting spheres (radius 1) with equal charge, image-charge series."""
    r = r_over_a
    gen = [(1.0, 0.0)]          # (charge, offset from own centre toward the other sphere)
    allq = list(gen)
    for _ in range(iters):
        new = []
        for q, x in gen:
            s = r - x               # distance from the other sphere's charge (mirror) to this centre
            new.append((-q / s, 1.0 / s))
        gen = new
        allq += new
        if max(abs(q) for q, _ in new) < 1e-15:
            break
    Q = sum(q for q, _ in allq)
    F = sum(qi * qj / (r - xi - xj) ** 2 for qi, xi in allq for qj, xj in allq)
    return F * r * r / (Q * Q)


def model(delta=0.0, geom=False, lam=0.0, times=(0.0, 1.0, 2.0), a=None):
    tau = m + d - delta                      # torsion relative to the true zero
    tau = tau * np.exp(lam * np.array(times))  # undo charge loss (q^2 decays as exp(-lam t))
    if geom:
        th = np.radians(d)
        r = 2 * R * np.sin(th / 2)           # chord (Troisieme Remarque, p. 575-576)
        F = tau / np.cos(th / 2)             # lever arm R cos(theta/2)
    else:
        r = d.copy()
        F = tau.copy()
    if a is not None:                        # finite conducting spheres of radius a (lignes)
        F = F / np.array([sphere_ratio(ri / a) for ri in r])
    return F, r


print("== raw ==")
tau = m + d
print("total torsion", tau, " tau*d^2", tau * d ** 2)
pred3 = tau[0] * d[0] ** 2 / d[2] ** 2
print("inverse-square prediction trial 3: %.3f ; deficit %.2f %%" % (pred3, 100 * (1 - tau[2] / pred3)))
F, r = model()
print("3-pt n = %.4f ; n12 = %.4f ; n23 = %.4f ; n13 = %.4f" % (fit(F, r), two(F, r, 0, 1), two(F, r, 1, 2), two(F, r, 0, 2)))
F2 = np.array([36.0, 144.0, 576.0])
print("control with Coulomb's printed 576: 3-pt n = %.4f, tau3*d3^2 = %.1f" % (fit(F2, d), 576 * 8.5 ** 2))

print("== leak rate from Deuxieme Remarque (30 deg sep, 50 deg torsion, -1 deg in 3 min) ==")
for label, tot0 in (("50 = total torsion", 50.0), ("50 = micrometer", 80.0)):
    dl = math.log((tot0 - 1) / tot0) + 2 * math.log(29.0 / 30.0)   # inverse-square equilibrium tau*d^2 ~ q^2
    print("%-20s lam = %.4f /min (%.2f %%/min)" % (label, -dl / 3, 100 * (1 - math.exp(dl / 3))))

print("== sphere-ratio controls ==")
for x in (1000.0, 10.0, 5.0, 3.0):
    print("r/a=%g  F r^2/Q^2 = %.5f" % (x, sphere_ratio(x)))

print("== corrections ==")
for geom in (False, True):
    F, r = model(geom=geom)
    print("geom=%s  n=%.4f n12=%.4f" % (geom, fit(F, r), two(F, r, 0, 1)))
rows = []
for lam in (0.0, 0.0268, 0.0293):
    for a in (None, 1.0, 1.5):
        for delta in (0.0, 2.0, 2.4, 3.0, 3.6):
            F, r = model(delta=delta, geom=True, lam=lam, a=a)
            rows.append((lam, a, delta, fit(F, r), two(F, r, 0, 1), two(F, r, 1, 2)))
print("lam     a     delta   n3pt    n12     n23")
for row in rows:
    lam, a, delta, n3, n12, n23 = row
    print("%.4f  %-4s  %.1f    %.4f  %.4f  %.4f" % (lam, a, delta, n3, n12, n23))
print("== zero shift alone (no other corrections) ==")
for delta in (-3.0, -2.0, 2.0, 3.0):
    F, r = model(delta=delta)
    print("delta=%+.1f n=%.4f n12=%.4f" % (delta, fit(F, r), two(F, r, 0, 1)))
