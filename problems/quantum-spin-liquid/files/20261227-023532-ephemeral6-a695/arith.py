"""Arithmetic checks on printed values (Wei et al. Table 3; concavity test for a value printed at J2=0.60)."""
from fractions import Fraction as Fr
E0, Ed = Fr("-17.7565894"), Fr("-17.7403613")
r = (Ed - E0) / abs(E0) * 10**4
h = Fr(1, 2) * Fr(1, 10**7)
lo = (Ed - h - (E0 + h)) / abs(E0 + h) * 10**4
hi = (Ed + h - (E0 - h)) / abs(E0 - h) * 10**4
print("Wei 0.60 relative diff (1e-4):", float(r), "range with half-ulp:", float(lo), float(hi), "printed 9.2")
# all seven rows
rows = [("0.40","-19.0708202","-19.0604506","5.4"),("0.45","-18.5636661","-18.5496834","7.5"),("0.50","-18.1371475","-18.1179292","10.6"),
        ("0.55","-17.8263972","-17.8000652","14.8"),("0.60","-17.7565894","-17.7403613","9.2"),("0.65","-18.2371629","-18.2368670","0.16"),("0.70","-19.0800441","-19.0787294","0.69")]
for g,a,b,p in rows:
    a,b=Fr(a),Fr(b); print(g, "per-site", float(a/36), "rel", float((b-a)/abs(a)*10**4), "printed", p)
# concavity: e(0.60) >= [e(0.55)+e(0.65)]/2, Schulz Table II N=36 (lower of A1/B1 columns where two exist)
e55, e65a, e65b = Fr("-0.495178"), Fr("-0.506588"), Fr("-0.506582")
mid = (e55 + min(e65a, e65b)) / 2
print("concavity bound for e(0.60):", float(mid), " Morita printed -0.50381 is below by", float(mid - Fr("-0.50381")))
print("Schulz e(0.60)=-0.493239 satisfies bound:", Fr("-0.493239") >= mid)
