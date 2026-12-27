"""Exact re-evaluation of the transfer formula (4) and final comparisons of
kelvin-x-split with the constants as stated in proof.md, rounded outward.
lambda_{b+1} >= (lam/(1+lam*k/(1-f)) - d - eps_m)/(1+j).
"""
from fractions import Fraction as F

EM, J = F(".001209"), F(".000002062")


def low(lam, k, f=F(0), d=F(0)):
    return (lam / (1 + lam * k / (1 - f)) - d - EM) / (1 + J)


cases = [
    ("B first, sec.5.3", F("1.125"), F(".000265536"), 0, 0, F("1.12345")),
    ("X fifth, sec.5.2", F("3.64"), F(".000265536"), F(".022"), F(".006908"), F("3.62828")),
    ("A first, sec.6", F("1.010"), F(".00054965"), F(".03035326"), F(".00460516"), F("1.003605")),
    ("B first, sec.6", F("1.2125"), F(".00054965"), 0, 0, F("1.210480")),
    ("X 1st, sec.7.4", F(".92"), F(".000265536"), F(".022"), F(".006908"), F(".91165")),
    ("X 3rd, sec.7.4", F("1.125"), F(".000265536"), F(".022"), F(".006908"), F("1.11653")),
]
for name, lam, k, f, d, claim in cases:
    b = low(lam, F(k), F(f), F(d))
    print(f"{name}: bound {float(b):.9f}  claimed > {claim}  {'OK' if b > claim else 'FAIL'}")
    assert b > claim
# A sec.6 with the cruder table value k' < .000550
b = low(F("1.010"), F(".000550"), F(".03035326"), F(".00460516"))
print("A sec.6 with k'=.000550:", float(b), "> 1.003605:", b > F("1.003605"))
b = low(F("1.2125"), F(".000550"))
print("B sec.6 with k'=.000550:", float(b), "> 1.210480:", b > F("1.210480"))
r = F("1.210480") / F("1.098988")
print("ratio", float(r), r > F("1.1014"))
for L, U in [(F("1.003605"), F("1.098988")), (F("1.210480"), F("1.315077"))]:
    print("projection mass >", float((F("3.62") - U) / (F("3.62") - L)))
# ordering needed for multiplicity: A upper < B lower < everything else
assert F("1.10") < F("1.12345") < F("1.734") and F("1.316") < F("1.734") < F("2.55") < F("3.10")
print("PASS")
