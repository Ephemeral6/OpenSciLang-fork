"""Independent check of legacy-abb378de93f5 (Ilyin 2022, Mathematics 10:3928, D1Q3 single-node collision).
Usage: python check_lbm.py
"""
import mpmath as mp
from fractions import Fraction as Q
mp.mp.dps = 50
out = []
def say(s): print(s); out.append(s)

f0 = [Q(6, 24), Q(12, 24), Q(6, 24)]
c = [-1, 0, 1]
# Eq.(3)-(4) at u=0, rho=1, c=1, cs^2=1/3
cs2 = mp.mpf(1)/3; u = 0; rho = 1
fp = rho/mp.mpf(3)*((u - cs2)/(2*cs2) + mp.sqrt(1 + u**2/cs2))
fm = rho/mp.mpf(3)*(-(u + cs2)/(2*cs2) + mp.sqrt(1 + u**2/cs2))
fz = 2*rho/mp.mpf(3)*(2 - mp.sqrt(1 + u**2/cs2))
say(f"Eq.(3)-(4) at u=0: f-1={mp.nstr(fm,15)} f0={mp.nstr(fz,15)} f+1={mp.nstr(fp,15)}  (expect 1/6, 2/3, 1/6)")
feq = [Q(1, 6), Q(4, 6), Q(1, 6)]

def H(f, w):
    return mp.fsum(mp.mpf(fi.numerator)/fi.denominator * mp.log((mp.mpf(fi.numerator)/fi.denominator)/(mp.mpf(wi.numerator)/wi.denominator)) for fi, wi in zip(f, w))
def F(s):
    return [fi + s*(ei - fi) for fi, ei in zip(f0, feq)]
def P(a):
    return (2*a)**a * (12 - a)**(12 - a)

H0 = H(f0, feq)
say(f"H(f0) = {mp.nstr(H0,20)};  P(6) = {P(6)};  (log P(6) - 12 log 8)/12 = {mp.nstr((mp.log(P(6)) - 12*mp.log(8))/12,20)}")

def report(alpha, beta, w=feq, sign=1):
    end = F(alpha); act = F(alpha*beta)
    # identity F(alpha*beta) = (1-beta) f + beta F(alpha)
    assert act == [(1-beta)*a + beta*b for a, b in zip(f0, end)]
    mass = sum(act); mom = sum(ci*fi for ci, fi in zip(c, act))
    Hs = [sign*H(v, w) for v in (f0, end, act)] if min(end) > 0 else [sign*H(f0, w), None, sign*H(act, w)]
    a_end = end[0]*24; a_act = act[0]*24
    pe = P(int(a_end)) if a_end.denominator == 1 and a_end > 0 else None
    pa = P(int(a_act)) if a_act.denominator == 1 and a_act > 0 else None
    e2 = None if Hs[1] is None else Hs[1] <= Hs[0]
    say(f"alpha={alpha} beta={beta}: end 24f={[str(x*24) for x in end]} act 24f={[str(x*24) for x in act]} mass={mass} mom={mom} "
        f"P_end={pe} P_act={pa} | Eq(2) holds={e2} | actual H<=H0: {Hs[2] <= Hs[0]} (dH_act={mp.nstr(Hs[2]-Hs[0],8)})")
    return e2, Hs[2] <= Hs[0]

say("== cases of the original record ==")
r1 = report(Q(3, 2), Q(2, 3))
r2 = report(Q(5, 2), Q(3, 5))
r3 = report(Q(5, 2), Q(4, 5))
r4 = report(Q(3), Q(1, 2))
say(f"P(4) = {P(4)} (equilibrium)")
say("== negative controls ==")
w_uni = [Q(1, 3)]*3
report(Q(5, 2), Q(3, 5), w=w_uni)
report(Q(5, 2), Q(3, 5), sign=-1)

say("== critical alpha of Eq.(2) and the paper's Proposition 1 for this state ==")
fM = [mp.mpf(x.numerator)/x.denominator for x in f0]
eM = [mp.mpf(x.numerator)/x.denominator for x in feq]
x = [(e - f)/f for f, e in zip(fM, eM)]
def Hal(al):
    return mp.fsum(fi*(1 + al*xi)*mp.log((fi*(1 + al*xi))/ei) for fi, xi, ei in zip(fM, x, eM))
root = mp.findroot(lambda al: Hal(al) - Hal(0), 1.8)
say(f"x = {[mp.nstr(v,8) for v in x]};  exact root of H(alpha)=H(0): alpha_root = {mp.nstr(root,15)}")
say(f"H(2)-H(0) = {mp.nstr(Hal(2)-Hal(0),12)}  (>0 means standard alpha=2 violates Eq.(2))")
astar = min(f/(f - e) for f, e in zip(fM, eM) if f - e > 0)
dot = lambda g, sel=lambda xi: True: mp.fsum(fi*g(xi) for fi, xi in zip(fM, x) if sel(xi))
neg = lambda xi: xi < 0; pos = lambda xi: xi >= 0
A1 = dot(lambda t: t*mp.log(1 + t))
alow = A1/(dot(lambda t: t**2)/2 - dot(lambda t: t**3, neg)/3 + 4*dot(lambda t: t**4, neg)/3)   # Eq.(16)
abar = 2*A1/dot(lambda t: t**2, neg)                                                          # Eq.(18)
Ha2 = dot(lambda t: t*mp.log(1 + 2*t)) - A1
Hbar = dot(lambda t: t**2/(1 + alow*t), pos) + dot(lambda t: t**2/(1 + 2*t), neg)            # Eq.(20)
D = Ha2**2 - 2*Hbar*(Hal(2) - Hal(0))
aLD = 2 + (-Ha2 + mp.sqrt(D))/Hbar if D >= 0 else alow
say(f"alpha* (Eq.17) = {mp.nstr(astar,12)}; alpha_low (Eq.16) = {mp.nstr(alow,12)}; alpha_bar (Eq.18) = {mp.nstr(abar,12)}")
say(f"H_alpha(2) = {mp.nstr(Ha2,12)}; Hbar = {mp.nstr(Hbar,12)}; D = {mp.nstr(D,12)}; Proposition 1 case 2 alpha = {mp.nstr(aLD,12)}")
say(f"H(alpha_LD)-H(0) = {mp.nstr(Hal(aLD)-Hal(0),12)};  H(alpha_low)-H(0) = {mp.nstr(Hal(alow)-Hal(0),12)}")
say(f"ordering alpha_low <= alpha_LD <= alpha_root: {alow <= aLD <= root}")

with open("check_lbm_output.txt", "w", encoding="utf-8") as fh:
    fh.write("\n".join(out) + "\n")
