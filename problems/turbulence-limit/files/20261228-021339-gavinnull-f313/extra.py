"""Extra checks: exact 5% quantile of chi2_4+(1+rho)chi2_1+(1-rho)chi2_1 (Imhof inversion),
and S1/S2 B-G chi2 with pooled s rounded to 0.0625 / 0.125 (to test 1a36's rounding note).
Usage: python -I extra.py   (no data needed; peaks hard-coded from recheck.log)"""
import numpy as np
from scipy import integrate, optimize, stats

rho = 1 / np.sqrt((1 + 50.4 / 105.6) * (1 + 50.4 / 135.9))
lam = np.array([1, 1, 1, 1, 1 + rho, 1 - rho])


def cdf(x):  # Imhof (1961) for sum lam_j chi2_1
    def g(u):
        th = 0.5 * np.sum(np.arctan(lam * u)) - 0.5 * x * u
        r = np.prod((1 + lam**2 * u**2) ** 0.25)
        return np.sin(th) / (u * r)
    v, _ = integrate.quad(g, 0, np.inf, limit=500)
    return 0.5 - v / np.pi


q = optimize.brentq(lambda x: cdf(x) - 0.05, 0.5, 3)
print(f'rho={rho:.4f}  exact 5% quantile={q:.4f}  (chi2_6: {stats.chi2.ppf(0.05, 6):.4f})')
for g in (0.03348, 0.034):  # G estimate unrounded (recheck.log) vs hard-coded 0.034
    v = np.array([0.04476, 0.11934, 0.03970, g, 0.06690, 0.00164])
    print(f'pooled s with G={g}: {np.sqrt(np.mean(v**2)):.5f}')
P =np.array([7.42343, 7.97278, 8.38672, 8.69968, 9.09203, 9.40401])
R = np.array([495.6, 1132.2, 1972.0, 3026.8, 6006.4, 12054.5])
T = np.array([192.9, 50.4, 45.1, 26.9, 18.2, 6.99])
for s in (0.06248, 0.0625, 0.06253, 0.125, 0.1246):
    sg = np.sqrt(s**2 / T + 0.004**2)
    out = []
    for X in (np.column_stack([np.ones(6), np.log(R)]), np.column_stack([np.ones(6), -R**-0.25])):
        W = 1 / sg**2
        b = np.linalg.solve(X.T @ (X * W[:, None]), X.T @ (W * P))
        out.append(np.sum(((P - X @ b) / sg) ** 2))
    print(f's={s}: chi2 log={out[0]:.2f} inv4={out[1]:.2f}')
