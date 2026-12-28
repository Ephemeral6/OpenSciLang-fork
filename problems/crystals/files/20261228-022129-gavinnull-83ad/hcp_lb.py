# Rigorous lower bound for the HCP energy per atom, V = r^-12 - 2 r^-6, over c/a in [C1, C2] and all scales.
# In-plane spacing 1, layer spacing c/2. From an atom, layer j (j even: same sites, j odd: shifted) holds points
# with squared in-plane distance p2 = m^2+mn+n^2 (j even) or (3(2m+n+1)^2+(3n+1)^2)/12 (j odd); |v|^2 = p2 + j^2 c^2/4.
# S_n(c) = sum |v|^-n decreases in c. On [c1,c2]: S6 <= S6_trunc(c1) + tail(c1), S12 >= S12_trunc(c2);
# min over scale of (S12 y^2 - 2 S6 y)/2 is -S6^2/(2 S12). Tail: packing bound with minimal distance d (balls of
# radius d/2 are disjoint): sum_{|v|>Rc} |v|^-6 <= (24/d^3)(u^-3/3 + d u^-4/4 + d^2 u^-5/20), u = Rc - d.
# All sums in python-flint ball arithmetic (128 bits). Usage: python hcp_lb.py C1 C2 NSEG RC
import sys
from fractions import Fraction as Fr
from collections import Counter
from flint import arb, ctx

ctx.prec = 128
C1, C2, NSEG, RC = Fr(sys.argv[1]), Fr(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
J = int(2 * RC / C1) + 1; M = int(2 * RC) + 3
cnt = Counter()
for m in range(-M, M + 1):
    for n in range(-M, M + 1):
        pe = Fr(m * m + m * n + n * n); po = Fr(3 * (2 * m + n + 1) ** 2 + (3 * n + 1) ** 2, 12)
        for j in range(-J, J + 1):
            p2 = pe if j % 2 == 0 else po
            if (p2, j) == (0, 0):
                continue
            if p2 + j * j * C1 * C1 / 4 <= RC * RC + 1:   # superset; exact filtering below
                cnt[(p2, j * j)] += 1
items = sorted(cnt.items())
print(f"c/a in [{C1},{C2}], {NSEG} segments, Rc = {RC}: {sum(cnt.values())} vectors, {len(items)} distinct (p2, j^2)")
ab = lambda q: arb(q.numerator) / arb(q.denominator)
A = [(p2, Fr(jj, 4), ab(p2), ab(Fr(jj, 4)), mult) for (p2, jj), mult in items]

def sums(c, rc2):
    c2 = ab(c) ** 2; cc = c * c
    s6 = s12 = arb(0)
    for p2, q, p2a, qa, mult in A:
        if p2 + q * cc > rc2:
            continue
        x = p2a + qa * c2
        x3 = x ** 3
        s6 += mult / x3; s12 += mult / (x3 * x3)
    return s6, s12

worst = None
for i in range(NSEG):
    c1 = C1 + (C2 - C1) * i / NSEG; c2 = C1 + (C2 - C1) * (i + 1) / NSEG
    s6, _ = sums(c1, Fr(RC * RC))                  # all |v(c1)| <= Rc included exactly
    _, s12 = sums(c2, Fr(RC * RC))                 # any finite subset is a lower bound
    d = min(arb(1), (arb(1) / 3 + ab(c1) ** 2 / 4).sqrt())
    u = RC - d
    tail = 24 / d ** 3 * (1 / (3 * u ** 3) + d / (4 * u ** 4) + d * d / (20 * u ** 5))
    lb = -((s6 + tail) ** 2) / (2 * s12)
    if worst is None or lb.lower() < worst[0].lower():
        worst = (lb, c1, c2, tail)
lb, c1, c2, tail = worst
print(f"HCP energy per atom >= {float(lb.lower().mid()):.6f} for every c/a in the range and every scale "
      f"(weakest segment [{float(c1):.5f},{float(c2):.5f}], tail <= {float(tail.upper().mid()):.3e})")
print("above -8.644253056900:", lb.lower() > ab(Fr(-8644253056900, 10**12)))
