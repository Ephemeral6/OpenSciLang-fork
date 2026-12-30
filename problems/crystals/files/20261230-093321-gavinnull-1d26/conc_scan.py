"""How far below 0.95 can the lower gap bound t_min go before the concavity
check of mixcert.py (y >= 0.14, j >= 2, all shifts) fails?  Each line is a
rigorous check of the same inequality at Z0 = 2 delta t_min.
Usage: python3 conc_scan.py   (needs mixcert.py in the same directory)"""
from flint import arb
from mixcert import conc_check, DEL, Y0

for tm in (95, 90, 85, 80, 78, 76, 74, 72, 70):
    t = arb(tm) / 100
    lhs, rhs, beta, _, _ = conc_check(Y0, 2 * DEL * t)
    ok = bool(lhs.upper() < rhs.lower() and beta.lower() > 0)
    print("t_min = %.2f : LHS <= %.4f, 2.8 pi/A = %.4f, beta >= %.2f, holds: %s"
          % (tm / 100, float(lhs.upper()), float(rhs.lower()), float(beta.lower()), ok))
