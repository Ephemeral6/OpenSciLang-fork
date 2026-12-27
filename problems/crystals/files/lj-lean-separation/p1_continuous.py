"""Check the CONTINUOUS radial blocks of p1.json in Ramp.Defs coordinates.
Run with Python 3.9+ from any directory, using the adjacent verify513.py.
"""
import hashlib
import json
import runpy
import time
from fractions import Fraction as Q
from pathlib import Path

here = Path(__file__).resolve().parent
api = runpy.run_path(str(here / "verify513.py"))
need, fmt = api["need"], api["fmt"]
start = time.perf_counter()
raw = (here / "p1.json").read_bytes()
sha = hashlib.sha256(raw).hexdigest()
print("sha256", sha)
need(hashlib.sha256(raw.replace(b"\r\n", b"\n")).hexdigest() ==
     "6ef5f212761fa53024f17b557d107a5aa2180740c5e6342c6ef9cfdb07fdf9ac", "data changed")
p = json.loads(raw, object_pairs_hook=api["unique"])
q, D, m, A, L, bs = (p[k] for k in ("q", "D", "m", "A", "L", "blocks"))
c = Q(p["c"])
need((q,D,m,A,L,c,len(bs)) == (2**30,3043742161980,12,76520226013,256,Q(26,5),384),
     "metadata")
need(all(type(n) is int and n >= 0 for n in [q,D,m,A,L]+bs) and bs[0] == 0, "data")
# r in [j/64,(j+1)/64], radial measure (64*L*bs[j]/q)*r dr.
H = [64*L*v for v in bs]
jumps = [v-u for u,v in zip([0]+H,H+[0])]
P = sum(max(0,j) for j in jumps)
Nn = sum(max(0,-j) for j in jumps)
need(P == Nn, "jump totals")
# Pair increases to decreases FIFO, splitting amounts when necessary.
queue, pairs = [], []
for i,x in enumerate(jumps):
    if x > 0:
        queue.append([i,x])
    while x < 0:
        j,u = queue[0]
        z = min(u,-x)
        pairs.append((j,i,z))
        x += z
        queue[0][1] -= z
        if u == z:
            queue.pop(0)
need(not queue and all(0<j<i<=384 and z>0 for j,i,z in pairs), "invalid pair")
need([sum(z for j,i,z in pairs if j<=k<i) for k in range(384)] == H, "reconstruction")
print("A D L q c", A, D, L, q, c, "positive blocks", sum(x>0 for x in bs))
print("sP=sN",P,"number of jumps +/-",sum(i>0 for i in jumps),sum(i<0 for i in jumps),
      "FIFO pairs",len(pairs))
def slack(K):
    return q*K**3 - 8*A*K**2 - (384*D+64*(P+Nn))*K - 512*D
K = 5466
need(slack(K) > 0, "tail")
print("tail slack K=5466",slack(K),"K=5465",slack(K-1),"K=5464",slack(K-2))
print("tail lower bound",fmt(Q(slack(K),q*K**3),18))
v = api["Data"](6,Q(1,64),Q(D,q),Q(1),((Q(m,64),Q(A*m,64*q)),),
                tuple((Q(j+1,64),Q(b*L,2*q)) for j,b in enumerate(bs) if b))
print("F0",v.origin(),fmt(v.origin(),18))
def from_pairs(n):
    h = Q(1,64)
    return (Q(A,q)*(m*h)**(1-n) + Q(D,q)/((n-3)*6**(n-3)) +
            sum(Q(z,q)*((j*h)**(2-n)-(i*h)**(2-n))/(n-2) for j,i,z in pairs))
a,b = v.moment(6),v.moment(12)
need(a == from_pairs(6) and b == from_pairs(12), "energy vs FIFO")
E = (b/c**12-2*a/c**6)/2
print("continuous E at c=26/5",fmt(E,23),fmt(E,23,True))
print("optimal E",fmt(-a*a/(2*b),23,True))
need(E < -Q("9.11589"), "objective")
# N here is the transform length. No change to the #513 verifier on disk.
spectrum = api["spectrum"]
spectrum.__globals__["N"] = 1024
spectrum(v, Q(1,32768))
print("PASS continuous P1, seconds %.3f"%(time.perf_counter()-start))
