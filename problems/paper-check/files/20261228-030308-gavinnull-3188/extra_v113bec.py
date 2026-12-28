"""Extra checks (run after the blind pass), reusing recompute_v113bec.py.
Usage: python extra_v113bec.py NASA_PAGE.html JPL_APPROX_POS.html
"""
import sys

from recompute_v113bec import PLANETS, hz, jpl_a, model_K, nasa_temps, rng, table


def venus_k(a, A, TC=464.0, T=5772.0, R=6.957e8):
    return 1.13 * (TC + 273.15) / model_K(a, A=A, T=T, R=R)


def solve_A(a, target=3.17, **kw):
    lo, hi = 0.3, 0.95
    for _ in range(200):
        mid = (lo + hi) / 2
        if venus_k(a, mid, **kw) < target:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


obs = nasa_temps(sys.argv[1])
a = jpl_a(sys.argv[2], 1)
print("D [K] per planet (baseline):")
for r in table(obs, a):
    print("  %-8s %.3f" % (r["p"], abs(r["mk"] - (r["oc"] + 273.15))))
print("k making Earth model = 288.15 K: %.4f" % (1.13 * 288.15 / model_K(a["Earth"])))
print("\n8-case grid (excl. Venus): T, R, %C lo-hi (rounded ints), %K lo-hi (argmin planet)")
klo, khi = [], []
for T in (5770.0, 5772.0, 5778.0, 5780.0):
    for R in (6.957e8, 6.96e8):
        rs = table(obs, a, T=T, R=R)
        c, k = rng(rs, "pc"), rng(rs, "pk")
        cmin = min((r for r in rs if r["p"] != "Venus"), key=lambda r: r["pc"])["p"]
        klo.append(k[0]); khi.append(k[1])
        print("  T=%.0f R=%.3e  C %.4f-%.4f (%s; round %d-%d, trunc %d-%d)  K %.4f-%.4f" % (
            T, R, c[0], c[1], cmin, round(c[0]), round(c[1]), int(c[0]), int(c[1]), k[0], k[1]))
print("  K lower end over grid: %.4f .. %.4f ; K upper end over grid: %.4f .. %.4f" % (
    min(klo), max(klo), min(khi), max(khi)))
aV = a["Venus"]
print("\nVenus k: A=0.306 %.4f ; A=0.75 %.4f ; A=0.76 %.4f ; A=0.77 %.4f" % (
    venus_k(aV, 0.306), venus_k(aV, 0.75), venus_k(aV, 0.76), venus_k(aV, 0.77)))
print("A giving k=3.17: %.4f" % solve_A(aV))
print("A=0.75, Venus 462 C: k=%.4f ; A=0.745, T=5778: k=%.4f" % (
    venus_k(aV, 0.75, TC=462.0), venus_k(aV, 0.745, T=5778.0)))
print("offset 273 control: %%C %.3f-%.3f" % rng(table(obs, a, off=273.0), "pc"))
