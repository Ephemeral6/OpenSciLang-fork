# Exact check of the Corollary I construction (Motte 1729, Vol. 1, p. 21, Pl. I Fig. 1).
# A body moved uniformly A->B by force M alone and A->C by force N alone in the same time;
# complete the parallelogram with AB || CD and AC || BD; the combined motion ends at D.
from fractions import Fraction as F
import random

random.seed(20261227)

def sub(p, q): return (p[0] - q[0], p[1] - q[1])
def add(p, q): return (p[0] + q[0], p[1] + q[1])
def cross(u, v): return u[0] * v[1] - u[1] * v[0]
def rnd(): return (F(random.randint(-50, 50), random.randint(1, 9)),
                   F(random.randint(-50, 50), random.randint(1, 9)))

def meet(p, u, q, v):
    """Intersection of line p + s*u and line q + t*v (non-parallel)."""
    s = cross(sub(q, p), v) / cross(u, v)
    return (p[0] + s * u[0], p[1] + s * u[1])

n_ok = n_neg = n_diff = n = 0
while n < 1000:
    A, B, C = rnd(), rnd(), rnd()
    AB, AC = sub(B, A), sub(C, A)
    if cross(AB, AC) == 0:
        continue                      # degenerate (collinear) case skipped
    n += 1
    # Newton's argument: after the given time the body is on the line through B parallel
    # to AC (line BD) and on the line through C parallel to AB (line CD); D is their meet.
    D = meet(B, AC, C, AB)
    ok = (D == add(A, add(AB, AC))    # AD = AB + AC
          and sub(D, C) == AB         # CD equal and parallel to AB
          and sub(D, B) == AC         # BD equal and parallel to AC
          and add(A, D) == add(B, C)) # diagonals AD and BC bisect each other
    # Uniform motion: position at fraction t of the time is A + t*(AB+AC), a straight line.
    t = F(random.randint(1, 99), 100)
    P = add(A, (t * (AB[0] + AC[0]), t * (AB[1] + AC[1])))
    ok = ok and cross(sub(P, A), sub(D, A)) == 0
    n_ok += ok
    # Negative control: reading "ABCD" as cyclic order puts D at A + C - B (AC a diagonal);
    # that point differs from the Corollary's end point unless AB = 0.
    Dcyc = add(A, sub(C, B))
    n_neg += (Dcyc != D)
    # Negative control: the difference AB - AC (the other diagonal, C->B) is never AD here.
    n_diff += (sub(AB, AC) == sub(D, A))

print(f"non-degenerate cases: {n}")
print(f"construction identities hold: {n_ok}/{n}")
print(f"negative control (cyclic-ABCD point differs from D): {n_neg}/{n}")
print(f"negative control (AB - AC equals AD): {n_diff}/{n}")

def sq(u): return u[0] * u[0] + u[1] * u[1]

# Worked example (units: metres, common time 1 s): 3 m east and 4 m north.
A, B, C = (F(0), F(0)), (F(3), F(0)), (F(0), F(4))
D = meet(B, sub(C, A), C, sub(B, A))
print(f"example: D = ({D[0]}, {D[1]}) m, |AD|^2 = {sq(sub(D, A))} m^2")
# Unequal times: 4 m north over 2 s is 2 m north over the common 1 s (uniform motion).
C1 = (F(0), F(4) / 2)
D1 = meet(B, sub(C1, A), C1, sub(B, A))
print(f"time-normalised: D = ({D1[0]}, {D1[1]}) m, |AD|^2 = {sq(sub(D1, A))} m^2")
# Oblique sides: |AD|^2 = |AB|^2 + |AC|^2 + 2 AB.AC, so the Pythagorean sum fails unless AB.AC = 0.
B2, C2 = (F(3), F(0)), (F(2), F(4))
D2 = meet(B2, C2, C2, B2)
print(f"oblique: |AD|^2 = {sq(D2)}, |AB|^2+|AC|^2 = {sq(B2) + sq(C2)}, "
      f"2AB.AC = {2 * (B2[0] * C2[0] + B2[1] * C2[1])}")
