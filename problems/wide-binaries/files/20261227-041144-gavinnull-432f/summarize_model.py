"""Print selected rows of model.json (pure Python).  Usage: python summarize_model.py model.json"""
import json
import math
import sys

m = json.load(open(sys.argv[1]))


def at(grid, eta, field):
    if eta == 0:
        return grid[0][field]
    e = [r["eta"] for r in grid[1:]]
    y = [r[field] for r in grid[1:]]
    le = math.log10(eta)
    for i in range(len(e) - 1):
        a, b = math.log10(e[i]), math.log10(e[i + 1])
        if a <= le <= b:
            t = (le - a) / (b - a)
            return y[i] + t * (y[i + 1] - y[i])
    raise ValueError(eta)


def model(em, g, b, f=1.0, x=0.0):
    for mod in m["models"]:
        if (mod["emodel"], mod["gamma"], mod["b"], mod["f"], mod["xcut"]) == (em, g, b, f, x):
            return mod["grid"]
    raise KeyError((em, g, b, f, x))


print("seed", m["seed"], "N", m["N"], "numpy", m["numpy"])
print("\n[A] a3a9 set-up: thermal(0.999), gamma=-1.6, outer cut x=s/a2=0.2, b=3")
G = model("thermal999", -1.6, 3.0, 1.0, 0.2)
print("eta    keep    P(u>1) change   (a3a9 table: keep, change)")
a3a9 = {10.97: (0.307, 67.7), 5.49: (0.538, 49.6), 2.74: (0.782, 23.0), 2.19: (0.843, 16.0),
        1.37: (0.930, 6.7), 1.10: (0.954, 4.2), 0.69: (0.982, 1.4), 0.55: (0.989, 0.8),
        0.34: (0.995, 0.2), 0.17: (0.997, 0.1)}
for eta, (k, c) in a3a9.items():
    print(f"{eta:6.2f} {at(G, eta, 'keep'):.3f}  {100*(at(G, eta, 'ratio_u>1.0')-1):+6.1f}%    ({k:.3f}, {c:+.1f}%)")
print("P(u>1) no cut:", G[0]["P_u>1.0_nocut"])

print("\n[B] scale-free tables, b=3, f=1")
for em, g in [("thermal999", -1.0), ("thermal999", -1.5), ("uniform999", -1.0), ("a132_999", -1.0)]:
    G = model(em, g, 3.0)
    print(f"{em} gamma={g}: P(u>1)={G[0]['P_u>1.0_nocut']:.5f} P(u>1.2)={G[0]['P_u>1.2_nocut']:.6f} median={G[0]['median_nocut']:.4f}")
    print("   eta   keep/keep0  ratio(u>1)  ratio(u>1.2) [se]   median")
    k0 = G[0]["keep"]
    for eta in (0.01, 0.03, 0.1, 0.3, 0.5, 1.0, 1.4, 2.0, 3.0, 5.0, 10.0):
        print(f"  {eta:5.2f}  {at(G, eta, 'keep')/k0:.5f}   {at(G, eta, 'ratio_u>1.0'):.5f}    "
              f"{at(G, eta, 'ratio_u>1.2'):.5f} [{at(G, eta, 'ratio_u>1.2_se'):.5f}]  {at(G, eta, 'median'):.4f}")

print("\n[C] b=6 (theta<4 arcsec) and f=1.3 (errors underestimated by 30%), thermal gamma=-1")
G6 = model("thermal999", -1.0, 6.0)
G13 = model("thermal999", -1.0, 3.0, 1.3)
for eta in (0.1, 0.3, 1.0, 3.0, 10.0):
    print(f"  eta={eta:5.2f}  b=6 ratio(u>1.2)={at(G6, eta, 'ratio_u>1.2'):.5f}   f=1.3 ratio(u>1.2)={at(G13, eta, 'ratio_u>1.2'):.5f} keep/keep0={at(G13, eta, 'keep')/G13[0]['keep']:.4f}")
