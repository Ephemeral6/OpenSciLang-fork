"""Independent check of legacy-0451dc201f71: integer-width variants of
circuit(i, r1, r2) = i * (r1 + r2) over all u8 triples.

Casts are emulated with explicit bit masks (numpy int64, no wrapping of int64
itself is possible: max |value| < 2**40). Enumeration order is lexicographic
in (i, r1, r2), matching itertools.product(range(256), repeat=3).
"""
import numpy as np

M16, M32 = 0xFFFF, 0xFFFFFFFF

def sext8(x, mask):          # u8 -> i8 -> unsigned of width given by mask
    return np.where(x >= 128, (x | (mask ^ 0xFF)) & mask, x)

def variants(i, a, b):
    s = a + b                                    # series, correct u16 (<= 510)
    return {
        "u16_product": (i * s) & M16,            # ((i as u16) * series) as u32
        "sign_extend_r": i * ((sext8(a, M16) + sext8(b, M16)) & M16),
        "sign_extend_i": (sext8(i, M32) * s) & M32,
        "swap_i_r1": a * (i + b),                # circuit(r1, i, r2)
        "wrap_17": (i * s) & ((1 << 17) - 1),
    }

def report(dom, label):
    d = np.asarray(dom, dtype=np.int64)
    i, a, b = (g.ravel() for g in np.meshgrid(d, d, d, indexing="ij"))
    ref = i * (a + b)
    print(f"[{label}] triples={ref.size} max_ref={int(ref.max())}")
    for name, v in variants(i, a, b).items():
        bad = np.nonzero(v != ref)[0]
        bad_check = np.nonzero((v != ref) | (v < 0) | (v > 130050))[0]
        first = None
        if bad.size:
            k = bad[0]
            first = (int(i[k]), int(a[k]), int(b[k]), int(ref[k]), int(v[k]))
        print(f"  {name}: bad={bad.size} first(i,r1,r2,expected,got)={first}"
              f" bad_incl_range={bad_check.size}")

report(range(256), "full u8^3")
report((0, 1, 2, 3, 4, 127, 128, 254, 255), "9-point sample")

# closed form for u16_product: count (i, s) with i*s >= 2**16, weighted by
# number of (r1, r2) pairs with r1 + r2 = s
N = lambda s: s + 1 if s <= 255 else 511 - s
cf = sum(N(s) * sum(1 for i in range(256) if i * s >= 65536) for s in range(511))
print("u16_product closed-form count:", cf)
print("128*510 =", 128 * 510, " 129*509 =", 129 * 509, " mod 2^16 =", (129 * 509) % 65536)

# voltage(i: u8, r: u16) computed in u16 alone
I = np.arange(256, dtype=np.int64)[:, None]
R = np.arange(65536, dtype=np.int64)[None, :]
bad = np.argwhere((I * R) & M16 != I * R)
i0, r0 = (int(x) for x in bad[0])
print("voltage u16: bad=", len(bad), " first (i,r)=", (i0, r0),
      " expected", i0 * r0, " got", (i0 * r0) & M16,
      " at (255,65535) got", (255 * 65535) & M16)
print("bit_length 130050 =", (130050).bit_length(), " 16711425 =", (16711425).bit_length())
