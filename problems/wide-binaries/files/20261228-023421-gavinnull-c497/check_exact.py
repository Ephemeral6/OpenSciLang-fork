"""Controls on eps_nu.csv and cell-by-cell comparison with 02e1's eps_quad.csv (data only, not its program).
Usage: python check_exact.py eps_nu.csv [path/to/eps_quad.csv]
"""
import csv, math, sys
from scipy import integrate, special

R = list(csv.DictReader(open(sys.argv[1])))
get = lambda m, g, x: next(r for r in R if r["model"] == m and float(r["gamma"]) == g and float(r["x"]) == x)
print("circ g=-2 x=0.5 :", get("circ", -2.0, 0.5)["eps"], "closed", f"{1/3 - math.sqrt(3)/(2*math.pi):.12g}")
print("circ g=-1 x=0.3 :", get("circ", -1.0, 0.3)["eps"], "closed", f"{1 - math.sqrt(0.91):.12g}")
viol = [r for r in R if not (float(r["lower"]) <= float(r["eps"]) * (1 + 1e-9) <= float(r["upper"]) * (1 + 2e-9))]
print("rows", len(R), "bound violations", len(viol))
# negative control: replace the upper-bound constant by the circular value 1
ecc = [r for r in R if r["model"] != "circ" and float(r["x"]) < 1]
bad = [r for r in ecc if float(r["eps"]) > float(r["x"]) ** (1 - float(r["gamma"]))]
print("neg control (const->1): eccentric rows", len(ecc), "exceeding wrong bound", len(bad))
# negative control: t uniform on [0,1] instead of P(t<=y)=1-sqrt(1-y^2); circular gamma=-1 -> eps = x
print("neg control (t uniform), circ g=-1 x=0.3: 0.3 vs correct", get("circ", -1.0, 0.3)["eps"])
# E_pinf[1/g] at gamma=-1, thermal: E[t^-1]/E[t^0] * <rho^-1> ; t-density y/sqrt(1-y^2)
Et = lambda m: integrate.quad(lambda y: y ** (m + 1) / math.sqrt(1 - y * y), 0, 1)[0]
print("E[1/g] gamma=-1 =", Et(-1) / Et(0), "pi/2 =", math.pi / 2, " closed B ratio:",
      special.beta(0.5, 0.5) / special.beta(1, 0.5))
if len(sys.argv) > 2:
    Q = list(csv.DictReader(open(sys.argv[2])))
    name = {"circular": "circ", "uniform": "uniform", "thermal": "thermal"}
    worst = worst_c = 0.0; n = 0
    for q in Q:
        m = name.get(q["model"], "a1.32" if "1.32" in q["model"] else q["model"])
        try:
            r = get(m, float(q["gamma"]), float(q["x"]))
        except StopIteration:
            continue
        n += 1
        worst = max(worst, abs(float(r["eps"]) / float(q["eps_exact"]) - 1))
        c = float(q["Einvsqrt"]) / float(q["Erhobeta_quad"])
        worst_c = max(worst_c, abs(float(r["upper_const"]) / c - 1))
    print("cells compared", n, "max rel diff eps", f"{worst:.2e}", "max rel diff upper const", f"{worst_c:.2e}")
