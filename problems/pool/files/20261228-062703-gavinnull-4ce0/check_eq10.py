# Independent check of the electron-phonon term in Eq. (10) of
# Apostolov, Apostolova, Wesselinowa, Appl. Sci. 2024, 14, 1686 (doi:10.3390/app14051686):
#   T_el(i,j) = (1/N') sum_k A_ijk^2 (n_i - n_j) / (eps_ik - eps_jk - w0)
# Claim under test: for i = j strictly and w0 > 0 the numerator is zero (term = 0).
import random
import sympy as sp

n_i, n_j, e_ik, e_jk, A = sp.symbols("n_i n_j eps_ik eps_jk A", real=True)
w0 = sp.symbols("omega0", positive=True)
term = A**2 * (n_i - n_j) / (e_ik - e_jk - w0)

num, den = sp.fraction(sp.together(term))
print("numerator   :", num)
print("denominator :", den)
diag = {n_j: n_i, e_jk: e_ik}
print("numerator at i=j   :", sp.simplify(num.subs(diag)))
print("denominator at i=j :", sp.simplify(den.subs(diag)))
print("term at i=j        :", sp.simplify(term.subs(diag)))
print("w0=0 at i=j (0/0?) :", num.subs(diag), "/", den.subs(diag).subs(w0, 0))

# Numerical sweep: random diagonal (i=j) inputs give exactly 0; off-diagonal controls do not.
random.seed(1)
N = 10000
diag_max = 0.0
off_nonzero = 0
for _ in range(N):
    ni, nj = random.random(), random.random()
    ek, ejk = random.uniform(-2, 2), random.uniform(-2, 2)
    a, w = random.uniform(0.1, 5), random.uniform(1e-3, 0.1)
    d = a * a * (ni - ni) / (ek - ek - w)
    diag_max = max(diag_max, abs(d))
    o = a * a * (ni - nj) / (ek - ejk - w)
    if o != 0.0:
        off_nonzero += 1
print(f"diagonal cases: {N}, max |term| = {diag_max}")
print(f"off-diagonal controls: {off_nonzero}/{N} nonzero")

# Unit conversion used in the record's extension: 1 meV in cm^-1
h, c, e = 6.62607015e-34, 2.99792458e10, 1.602176634e-19  # J s, cm/s, C (exact SI)
MEV = 1e-3 * e / (h * c)
print(f"1 meV = {MEV:.6f} cm^-1")

# Synthetic scalar examples (record's extension model, my own implementation):
#   w^2 = w0^2 - 2 w0 S,  S = (S_epi + m^2 R - S_anh) [meV] * MEV  [cm^-1]
def w2(w0, m, R, epi=0.0, anh=0.0):
    S = (epi + m * m * R - anh) * MEV
    return w0 * w0 - 2 * w0 * S

cases = [
    ("harmonic", 445, 0, 0, 0),
    ("m=0 R=-2.23 epi=0.5", 445, 0, -2.23, 0.5),
    ("m=1 R=-2.23", 445, 1, -2.23, 0),
    ("m=1 R=-1.67", 445, 1, -1.67, 0),
    ("m=1 R=+2.23", 445, 1, 2.23, 0),
    ("m=0.8 R=-2.23 epi=0.5", 445, 0.8, -2.23, 0.5),
    ("EuSe w0=153 m=1 R=+2.23", 153, 1, 2.23, 0),
]
for lab, w0, m, R, epi in cases:
    v = w2(w0, m, R, epi)
    print(f"{lab:26s} w^2 = {v:14.3f} (cm^-1)^2  w = {v ** 0.5:.3f} cm^-1")
print(f"EuSe raw M=3.5, R=+2.23: w^2 = {w2(153, 3.5, 2.23):.3f} (cm^-1)^2")
print(f"meV mislabelled as cm^-1, m=1 R=-2.23: w = {(445**2 + 2 * 445 * 2.23) ** 0.5:.3f} cm^-1")
nu = 445 * c / 1e12
print(f"445 cm^-1 -> nu = {nu:.4f} THz, omega = {2 * 3.141592653589793 * nu:.4f} 1e12 rad/s")
