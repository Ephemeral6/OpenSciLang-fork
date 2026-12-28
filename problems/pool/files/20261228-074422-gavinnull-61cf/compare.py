# Comparison step: recompute each number stated in the record legacy-15dfbcacd6dc
# (draft.artifact) with exact rationals. C_m = 1/E_r - C_i = (1-X) C_f + X C_s.
from fractions import Fraction as F

nu = F(3, 10)
ci = (1 - F(7, 100)**2) / 1140              # indenter 1140 GPa, nu 0.07
c = lambda E: (1 - nu**2) / E               # film/substrate compliance, GPa^-1
cAl, cCu, cPI = c(F(704, 10)), c(130), c(F(361, 100))

# 1. Al/PI with X = 1/4
x = F(1, 4)
cm = (1 - x)*cAl + x*cPI
Er = 1/(cm + ci)
print("1. C_m =", cm, " match 739193/10165760:", cm == F(739193, 10165760))
print("   E_r =", Er, float(Er), " match:", Er == F(6353600000, 467541649))
cf_back = (cm - x*cPI)/(1 - x)
print("   recovered E_f =", (1 - nu**2)/cf_back)

# 2. Cu film giving the same C_m: X = (C_m - C_Cu)/(C_PI - C_Cu)
xCu = (cm - cCu)/(cPI - cCu)
print("2. X_Cu =", xCu, " match 795277/2965952:", xCu == F(795277, 2965952),
      " same E_r:", 1/(ci + (1 - xCu)*cCu + xCu*cPI) == Er)

# 3. C_s = 1/4, three (X, C_f) pairs
for X, Cf in [(F(0), F(1, 20)), (F(1, 6), F(1, 100)), (F(9, 49), F(1, 200))]:
    print("3. X =", X, "C_f =", Cf, "-> C_m =", (1 - X)*Cf + X*F(1, 4))

# 4. interval [l,u] maps to width (u-l)/(1-X); C_m = 2 +/- 0.001, C_s = 2
for X in [F(0), F(99, 100)]:
    lo = (F(2) - F(1, 1000) - X*2)/(1 - X)
    hi = (F(2) + F(1, 1000) - X*2)/(1 - X)
    print("4. X =", X, "C_f in [", lo, ",", hi, "] half-width", (hi - lo)/2)

# 5. negative case C_m = 1, C_s = 4, X = 0.5
print("5. C_f =", (F(1) - F(1, 2)*4)/(1 - F(1, 2)))

# 6. feasible X set for unknown X (brute check on a rational grid)
def feasible(cm, cs, X):
    if X == 1:
        return cm == cs
    return (cm - X*cs)/(1 - X) > 0
grid = [F(k, 1000) for k in range(1001)]
for cm_, cs_ in [(F(1), F(4)), (F(5), F(2)), (F(2), F(2))]:
    ok = [X for X in grid if feasible(cm_, cs_, X)]
    print(f"6. C_m={cm_}, C_s={cs_}: feasible grid X in [{ok[0]}, {ok[-1]}],"
          f" C_m/C_s={cm_/cs_}, X=1 feasible: {feasible(cm_, cs_, F(1))}")

# 7. integer kernel example
cf_, cs_, k = 10000, 100000, 250000
N = (1000000 - k)*cf_ + k*cs_
print("7. N =", N, " C_m =", N*1e-12, "GPa^-1 =", N*1e-12*1e-9, "Pa^-1",
      " max N =", 10**6 * 10**6)
