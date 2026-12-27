"""Compare the ramp pairs in the record's Ramp/Data.lean (read as text data) with p1.json.
Each list entry starts with <A, n, ...>; pair i of P and Nn gives density (A/q) r on (P.n/Q, Nn.n/Q].
Usage: python lean_data_cmp.py Data.lean p1.json
"""
import json, re, sys
from fractions import Fraction as Fr

txt = open(sys.argv[1], encoding="utf-8").read()
d = json.load(open(sys.argv[2]))
q = d["q"]; Q = 2 ** 30


def block(name):
    m = re.search(r"^def %s : List Shell := \[(.*?)^def " % name, txt, re.S | re.M)
    return [(int(a), int(n)) for a, n in re.findall("⟨(\\d+), (\\d+),", m.group(1))]


S, P, Nn = block("S"), block("P"), block("Nn")
print("S:", S, " P,Nn lengths:", len(P), len(Nn))
for name, val in [("dBall", d["D"]), ("sShell", d["A"])]:
    v = int(re.search(r"^def %s : \S+ := (\d+)" % name, txt, re.M).group(1))
    print(name, v, "matches p1.json:", v == val)
assert S == [(d["A"], 3 * Q // 16)]
ok = all(p[0] == n[0] and p[0] >= 0 and 0 < p[1] <= n[1] for p, n in zip(P, Nn))
print("pairs valid (equal weights, nonneg, ordered):", ok)
# rebuild heights on each 1/64 block
h = [Fr(0)] * 384
for (a, lo), (_, hi) in zip(P, Nn):
    assert lo % (Q // 64) == 0 and hi % (Q // 64) == 0
    for j in range(lo // (Q // 64), hi // (Q // 64)):
        h[j] += Fr(a, q)
C = [Fr(64 * 256 * bj, q) for bj in d["blocks"]]
print("all 384 heights equal 64*256*b_j/q:", h == C)
sP = int(re.search(r"^def sP : \S+ := (\d+)", txt, re.M).group(1))
print("sP == sum of pair weights:", sP == sum(a for a, _ in P))
