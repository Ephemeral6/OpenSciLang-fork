"""Independent check: 8-bit wrapped series sum, then widen, vs exact V = I * sum(R).

Physics: OpenStax University Physics Vol. 2, Eq. 9.11 (V = IR) and Eq. 10.2 (R_S = sum R_i).
Wrap semantics: numpy uint8 addition (two's-complement hardware wrap, mod 256).
Exact integer arithmetic, so the tolerance is 0.
"""
import numpy as np

R = np.arange(256, dtype=np.uint8)
A, B = np.meshgrid(R, R, indexing="ij")

with np.errstate(over="ignore"):
    narrow = (A + B).astype(np.int64)          # 8-bit sum, then widen
wide = A.astype(np.int64) + B.astype(np.int64)  # widen first (negative control)

for I in (1, 3, 7):
    v_true = I * wide
    v_narrow = I * narrow
    v_ctrl = I * (A.astype(np.int64) + B.astype(np.int64))
    lost = v_true - v_narrow
    bad = lost != 0
    assert np.array_equal(bad, wide >= 256)
    assert np.all(lost[bad] == 256 * I)
    assert np.array_equal(v_ctrl, v_true)
    print(f"I={I}: pairs={wide.size} wrong={int(bad.sum())} "
          f"lost_values={sorted(set(lost[bad].tolist()))} control_wrong={int((v_ctrl != v_true).sum())}")

# Boundary examples (two resistors, I = 1)
for a, b in [(127, 128), (128, 128), (200, 100), (255, 255), (255, 1)]:
    with np.errstate(over="ignore"):
        s8 = int(np.uint8(a) + np.uint8(b))
    print(f"R=({a},{b}) exact_sum={a + b} wrapped_sum={s8} V_true(I=1)={a + b} V_narrow(I=1)={s8}")

# First mismatch of (i, r1, r2) in lexicographic order, each in 0..255 (also 1..255)
for lo in (0, 1):
    first = next((i, a, b) for i in range(lo, 256) for a in range(lo, 256)
                 for b in range(lo, 256) if i * ((a + b) % 256) != i * (a + b))
    print(f"lexicographic first mismatch, ranges {lo}..255: {list(first)}")

# Three resistors: max 3*255 = 765, so the sum can wrap up to k = 2 times
T = np.arange(0, 256, 5, dtype=np.uint8)
X, Y, Z = np.meshgrid(T, T, T, indexing="ij")
with np.errstate(over="ignore"):
    n3 = (X + Y + Z).astype(np.int64)
w3 = X.astype(np.int64) + Y.astype(np.int64) + Z.astype(np.int64)
k = (w3 - n3) // 256
assert np.array_equal(n3, w3 % 256)
print(f"3 resistors (step 5): triples={w3.size} wrong={int((k > 0).sum())} "
      f"wrap_counts={sorted(set(k.ravel().tolist()))}")
