"""Read-only audit of P1 search rounding and generated Lean endpoint data.
No imports from search, generation, or Lean. Run at repository root.
"""
from fractions import Fraction as Q
from pathlib import Path
import hashlib
import json
import re
import sys

def check(ok, field):
    if not ok:
        raise ValueError(field)

here = Path(__file__).resolve().parent
lp = json.loads((here / "lp-12-384.json").read_text(), parse_float=Q)
raw = (here / "p1.json").read_bytes()
p = json.loads(raw)
check(hashlib.sha256(raw.replace(b"\r\n", b"\n")).hexdigest() ==
      "6ef5f212761fa53024f17b557d107a5aa2180740c5e6342c6ef9cfdb07fdf9ac", "P1 hash")
q = 2**30
c, L, scale = Q(26,5), 256, Q(999925,1000000)
check((lp["N"],lp["m"],lp["cap"],lp["r0"],len(lp["T"])) ==
      (384,12,Q("0.57"),"0.975",384), "LP metadata")
check(Q(lp["r0"])*64/12 == c, "scale")
check(round(lp["D"]*scale*q*c**3)==p["D"], "D")
check(round(lp["w"]*scale*q*64/12)==p["A"], "A")
# Compute quantized heights independently from cumulative sums. No ties are present.
running, prev, alt = Q(0), 0, []
for x in lp["T"]:
    running += x*scale*q*c*c/(64*L)
    check(running.denominator != 2, "half-integer tie")
    now = round(running)
    alt.append(now-prev)
    prev = now
expected = dict(q=q,c=str(c),D=p["D"],m=12,A=p["A"],L=L,blocks=alt)
check(expected == p, "rounding")
print("LP -> P1: exact decimal inputs, cumulative rounding, all 384 blocks and metadata match")
if len(sys.argv) == 2 and sys.argv[1] == "--lp-only":
    sys.exit(0)
path = Path(sys.argv[1] if len(sys.argv)>1 else "Ramp/Data.lean")
s = path.read_text(encoding="utf-8")
print("Data.lean sha256_LF",hashlib.sha256(s.encode("utf-8")).hexdigest())

def pairs(label):
    text = s.split("def "+label+" : List Shell := [",1)[1].split("]",1)[0]
    z = [(int(a),int(n)) for a,n in re.findall(r"⟨(\d+),\s*(\d+),",text)]
    check(len(z)==text.count("⟨")==text.count("⟩"), "pair parser")
    return z

for key,val in [("dBall", p["D"]),("sShell", p["A"]),("sP",215255272472576)]:
    check(re.search(r"^def "+key+r" : ℤ := "+str(val)+"$",s,re.M),key)
P, N = pairs("P"),pairs("Nn")
check(pairs("S")==[(p["A"],12*q//64)],"shell")
check(len(P)==len(N)==366 and sum(w for w,_ in P)==215255272472576,"pair totals")
rows = [0]*384
for (a,x),(b,y) in zip(P,N):
    check(0 < x < y <= 6*q and a==b>0 and 64*x%q==64*y%q==0, "structure")
    for i in range(x*64//q,y*64//q):
        rows[i]+=a
check(rows==[64*L*x for x in p["blocks"]],"density")
print("Data.lean: D, sShell, sP, S, 366 pairs' weights and coordinates, all 384 heights match.")
print("No test of packed coefficients, rotations, compiled proof or Lean dependencies.")
