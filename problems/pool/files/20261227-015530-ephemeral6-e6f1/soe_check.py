"""Independent recheck of Bašić et al. (2023) Batteries 9, 459, Table 4 'Conventional' row vs Eq. (15).
Inputs transcribed from the published PDF (pages 9, 10, 12)."""
from itertools import product
data = {
  # T: N, C, P (Table 2, Wh); n, c, p (Table 4, fraction); h (p.9 one-way), r (p.9 round trip);
  #    a = charge eff at 0.5P, b = discharge eff at 0.2P (Table 3)
  "0C":  dict(N=8.64,  C=9.86,  P=10.05, n=.1111, c=.0905, p=.0273, h=.9300, r=.8648, a=.959, b=.974),
  "25C": dict(N=10.80, C=10.53, P=10.68, n=.0656, c=.0638, p=.0184, h=.9482, r=.8991, a=.966, b=.986),
}
def conv_soe(d, D, h, C):       # Eq. (15) with Conventional triplet; Q = d + D
    Q = d + D
    return (h*Q - D/h) / C
for T, v in data.items():
    N, C, P, n, c, p, h, r, a, b = (v[k] for k in "N C P n c p h r a b".split())
    d = N*n
    print(f"== {T}: d = Q-D = {d:.6f} Wh")
    # positive control (a): h=1, C=N reproduces Nominal for any D
    print("  check h=1,C=N ->", [round(100*conv_soe(d, D, 1.0, N), 4) for D in (0, 5, 10)], "(should all be", 100*n, ")")
    # threshold on D for c > 0
    print("  c>0 requires D < %.4f Wh" % (h*d/(1/h - h)))
    # Route 1: Proposed row lower bound on D (charge eff >= a, discharge eff >= b)
    D1 = (a*d - P*p) / (1/b - a)
    print("  route1 (Proposed row): D >= %.4f Wh -> c <= %.3f%%" % (D1, 100*conv_soe(d, D1, h, C)))
    # positive control (b): constant-efficiency solution of the Proposed row
    Q = (d/b - P*p) / (1/b - a); Dc = Q - d
    print("  const-eff solution: Q = %.3f, D = %.3f Wh; check p = %.4f%%" % (Q, Dc, 100*(a*Q - Dc/b)/P))
    # Route 2: full 0-100-0 cycle; energy leaving the cell ~ E_av^Prop; D = eta_dis * E, eta_dis in [b, 1]
    for E in (P, C):
        for eta in (b, 1.0):
            D2 = eta*E
            print("  route2 E=%.2f eta_dis=%.3f: D=%.3f -> c = %.3f%%" % (E, eta, D2, 100*conv_soe(d, D2, h, C)))
    # Rounding-interval version of route 1 (worst case towards larger c)
    best = -1e9
    for N_, n_, P_, p_, a_, b_, h_, C_ in product((N-.005, N+.005), (n-.00005, n+.00005), (P-.005, P+.005),
            (p-.00005, p+.00005), (a-.0005, a+.0005), (b-.0005, b+.0005), (h-.0001, h+.0001), (C-.005, C+.005)):
        d_ = N_*n_; D_ = (a_*d_ - P_*p_)/(1/b_ - a_)
        best = max(best, conv_soe(d_, D_, h_, C_))
    print("  route1 with rounding: max c = %.3f%%" % (100*best))
    # Which simple formulas reproduce the printed Conventional value (rounded to 2 dp in %)?
    cands = {"h*d/C": h*d/C, "d/C": d/C, "h^2*d/C": h*h*d/C, "d/(h*C)": d/(h*C), "r*d/C": r*d/C,
             "h*d/N": h*d/N, "sqrt(r)*d/C": r**.5*d/C}
    for k, val in cands.items():
        print("   %-12s %8.4f%%  matches table %s: %s" % (k, 100*val, 100*c, abs(100*val - 100*c) <= 0.005 + 1e-12))
# negative control: if the table had printed -5.01% the h*d/C match must fail
v = data["0C"]; print("neg control, table c=-5.01%: h*d/C match =", abs(100*v['h']*v['N']*v['n']/v['C'] - (-5.01)) <= 0.005)
