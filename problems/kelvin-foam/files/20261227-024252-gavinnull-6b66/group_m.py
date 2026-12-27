"""Exact check of the M-point symmetry bookkeeping for the 64-cell Weaire-Phelan box.

Stdlib only (fractions).  Independent of the attachments of kelvin-m-triplet.
Coordinates: cube edge 2, A15 sites as in Jeong v2 Sec. 2.1, 64-cell box = 4^3.
Space group Pm-3n: point part O_h; elements of T_h (cyclic axis permutations with
any signs) carry no translation, the others carry tau = (1,1,1).

1. all 48 operations map the 8 sites (mod 2) onto themselves; controls fail;
2. the M sector u(x+2e_x) = -u, u(x+2e_y) = -u, u(x+2e_z) = u: list the 16
   coset representatives that preserve it and the +-1 cocycle;
3. the twisted group algebra has centre dimension 10, so the irreducible
   dimensions are 8 x 1 + 2 x 2 (sum of squares 16);
4. explicit relations R^2, R sx R^-1, R sy R^-1, R sz R^-1 and the resulting
   action on reflection signs; which sign blocks carry 1- or 2-dim irreps;
5. the cyclic permutation C(x,y,z) = (z,x,y) maps the three M arms onto each
   other, so whole-box multiplicities are 3 x (1 or 2) unless accidental.
"""
from fractions import Fraction as F
from itertools import permutations, product

H = F(1, 2)
SITES = [(0, 0, 0), (1, 1, 1), (H, 0, 1), (-H, 0, 1), (1, H, 0), (1, -H, 0), (0, 1, H), (0, 1, -H)]


def mod(v, n=2):
    return tuple(F(x) % n for x in v)


SITESET = {mod(s) for s in SITES}
TAU = (1, 1, 1)


def apply(op, x):
    A, b = op
    return tuple(sum(A[i][j] * x[j] for j in range(3)) + b[i] for i in range(3))


def mat(perm, signs):
    A = [[0] * 3 for _ in range(3)]
    for i in range(3):
        A[i][perm[i]] = signs[i]
    return tuple(tuple(r) for r in A)


def even(perm):
    return sum(1 for i in range(3) for j in range(i + 1, 3) if perm[i] > perm[j]) % 2 == 0


def compose(g, h):  # g after h
    A, b = g
    B, c = h
    AB = tuple(tuple(sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)) for i in range(3))
    return AB, tuple(sum(A[i][k] * c[k] for k in range(3)) + b[i] for i in range(3))


def is_symmetry(op):
    return {mod(apply(op, s)) for s in SITES} == SITESET


OPS = []
for perm in permutations(range(3)):
    for signs in product((1, -1), repeat=3):
        A = mat(perm, signs)
        b = (0, 0, 0) if even(perm) else TAU
        OPS.append((A, b))
ok = sum(is_symmetry(g) for g in OPS)
print("1. Pm-3n operations mapping the A15 sites onto themselves:", ok, "of", len(OPS))
assert ok == 48
# negative controls
swap0 = (mat((1, 0, 2), (1, 1, 1)), (0, 0, 0))
c3tau = (mat((2, 0, 1), (1, 1, 1)), TAU)
half = (mat((0, 1, 2), (1, 1, 1)), (1, 0, 0))
print("   controls (must be False): swap x,y without tau", is_symmetry(swap0),
      "| cyclic with tau", is_symmetry(c3tau), "| translation (1,0,0)", is_symmetry(half))
assert not (is_symmetry(swap0) or is_symmetry(c3tau) or is_symmetry(half))

PHASE = (1, 1, 0)  # M arm: antiperiodic in x and y under translation by 2


def chi(t, ph=PHASE):
    assert all(F(x) % 2 == 0 for x in t)
    return (-1) ** (sum(int(F(t[i]) / 2) * ph[i] for i in range(3)) % 2)


def preserves(op, ph=PHASE):
    A, _ = op
    # chi(A^{-1} t) == chi(t) for the generators t = 2 e_j
    for j in range(3):
        t = [0, 0, 0]
        t[j] = 2
        Ainv_t = tuple(sum(A[k][i] * t[k] for k in range(3)) for i in range(3))  # A^T = A^-1
        if chi(Ainv_t, ph) != chi(t, ph):
            return False
    return True


LITTLE = [g for g in OPS if preserves(g)]
print("2. operations preserving the M sector (1,1,0):", len(LITTLE))
assert len(LITTLE) == 16
idx = {g: i for i, g in enumerate(LITTLE)}


def reduce(g):
    """write g = T_t g_k with g_k a coset representative; return k, chi(t)."""
    A, b = g
    for k, (B, c) in enumerate(LITTLE):
        if B == A:
            t = tuple(b[i] - c[i] for i in range(3))
            assert all(F(x) % 2 == 0 for x in t)
            return k, chi(t)
    raise AssertionError


n = len(LITTLE)
table = [[reduce(compose(LITTLE[i], LITTLE[j])) for j in range(n)] for i in range(n)]
signs = sum(1 for i in range(n) for j in range(n) if table[i][j][1] == -1)
print("   cocycle entries equal to -1:", signs, "of", n * n)


# 3. centre of the twisted group algebra: z = sum_h z_h e_h with e_g z = z e_g for all g
def mul_basis(i, j):
    k, c = table[i][j]
    return k, c


rows = []
for g in range(n):
    # coefficient of e_m in (e_g z - z e_g)
    for m in range(n):
        row = [0] * n
        for h in range(n):
            k, c = mul_basis(g, h)
            if k == m:
                row[h] += c
            k, c = mul_basis(h, g)
            if k == m:
                row[h] -= c
        rows.append(row)


def rank(M):
    M = [[F(x) for x in r] for r in M]
    r = 0
    cols = len(M[0])
    for c in range(cols):
        p = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c] / M[r][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        r += 1
    return r


centre = n - rank(rows)
sols = [(x, y) for x in range(17) for y in range(5) if x + 4 * y == 16 and x + y == centre]
print("3. centre dimension", centre, "-> (number of 1-dim, 2-dim irreps) with sum d^2 = 16:", sols)
assert centre == 10 and sols == [(8, 2)]

# control: if the translation phases were ignored (chi = 1), the little cogroup D4h
# would have 10 classes as well but a different structure; check the X arm instead,
# where the record's predecessor reports pairing (R^2 = -1).


def op(perm, sg, b):
    return (mat(perm, sg), b)


sx = op((0, 1, 2), (-1, 1, 1), (0, 0, 0))
sy = op((0, 1, 2), (1, -1, 1), (0, 0, 0))
sz = op((0, 1, 2), (1, 1, -1), (0, 0, 0))
R = op((1, 0, 2), (1, 1, 1), TAU)
Rinv = op((1, 0, 2), (1, 1, 1), (-1, -1, -1))
assert compose(R, Rinv) == (mat((0, 1, 2), (1, 1, 1)), (0, 0, 0))


def word(g):
    A, b = g
    k, c = reduce(g)
    return c, LITTLE[k]


print("4. relations on the M sector (scalar = translation character):")
c, g = word(compose(R, R))
print("   R^2 =", c, "* identity" if g[0] == mat((0, 1, 2), (1, 1, 1)) else g)
assert c == 1 and g[0] == mat((0, 1, 2), (1, 1, 1))
rel = {}
for name, s, tgt in (("sx", sx, sy), ("sy", sy, sx), ("sz", sz, sz)):
    c, g = word(compose(compose(R, s), Rinv))
    tg = word(tgt)[1]
    assert g == tg
    rel[name] = c
    print(f"   R {name} R^-1 = {c:+d} * {'sy' if tgt is sy else 'sx' if tgt is sx else 'sz'}")
assert rel == {"sx": -1, "sy": -1, "sz": 1}
blocks = {}
for s in product((1, -1), repeat=3):
    img = (-s[1], -s[0], s[2])
    blocks[s] = img
fixed = [s for s in blocks if blocks[s] == s]
pairs = sorted({tuple(sorted((s, blocks[s]))) for s in blocks if blocks[s] != s})
lab = lambda s: "".join("+" if x > 0 else "-" for x in s)
print("   reflection signs (sx,sy,sz) -> (-sy,-sx,sz)")
print("   R-invariant blocks (R^2=+1 inside, split into R=+1 and R=-1, real 1-dim irreps):",
      [lab(s) for s in fixed])
print("   exchanged pairs (isospectral, 2-dim irreps):", [(lab(a), lab(b)) for a, b in pairs])
assert len(fixed) == 4 and len(pairs) == 2

# X arm control: phase (1,0,0) with swap of y,z plus tau squares to T(2,2,2) -> -1
PX = (1, 0, 0)
Rx = op((0, 2, 1), (1, 1, 1), TAU)
t = compose(Rx, Rx)[1]
print("   control at X (1,0,0): swap(y,z)+tau squared gives character", chi(t, PX),
      "(-1 forces even real multiplicity there)")
assert chi(t, PX) == -1

# 5. three M arms
C = op((2, 0, 1), (1, 1, 1), (0, 0, 0))
arms = []
for ph in ((1, 1, 0), (0, 1, 1), (1, 0, 1)):
    A = C[0]
    # phase vector transforms like a covector: new phase_j = old phase_i with A e_i = e_j
    newph = tuple(sum(abs(A[j][i]) * ph[i] for i in range(3)) for j in range(3))
    arms.append((ph, newph))
print("5. C(x,y,z)=(z,x,y) maps arms:", arms)
assert {a[1] for a in arms} == {(1, 1, 0), (0, 1, 1), (1, 0, 1)}
print("RESULT: per M arm the symmetry-forced real multiplicities are 1 (blocks +-+, +--, -++, -+-,"
      " each with R=+1 or R=-1) and 2 (pairs ++-/---, +++/--+); whole box 3 or 6.")
