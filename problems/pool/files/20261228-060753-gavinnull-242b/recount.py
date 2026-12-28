"""Independent exact recount of the violation counts quoted in legacy-f61afbac5e96.
Domain A: i in 0..255, r in 0..65535 (voltage inputs). Domain B: a, b, c in 0..255."""
import numpy as np

I = np.arange(256, dtype=np.int64)[:, None]
R = np.arange(65536, dtype=np.int64)[None, :]
true = I * R
B = 255 * 65535
cands = {
    "ignore_i": lambda i, r: r + 0 * i,
    "zero": lambda i, r: 0 * i * r,
    "double": lambda i, r: 2 * i * r,
    "mod128": lambda i, r: (i % 128) * r,
    "u16wrap": lambda i, r: (i * r) % 65536,
    "half": lambda i, r: (i * r) // 2,
    "i_r2": lambda i, r: i * r * r,
    "true": lambda i, r: i * r,
}
print("A: name eq_viol bound_viol")
for k in ("ignore_i", "zero", "double", "mod128", "u16wrap", "half"):
    v = cands[k](I, R)
    print(k, int((v != true).sum()), int((v > B).sum()))

a = np.arange(256, dtype=np.int64)
print("B: name v(1,1) add_i_viol add_r_viol circuit(2,12,18) split_sum")
for k, f in cands.items():
    add_i = 0
    add_r = 0
    for x in a:  # loop over first index to keep memory small
        bb = a[:, None]
        cc = a[None, :]
        add_i += int((f(x + bb, cc) != f(x, cc) + f(bb, cc)).sum())
        add_r += int((f(x, bb + cc) != f(x, bb) + f(x, cc)).sum())
    print(k, int(f(1, 1)), add_i, add_r, int(f(2, 30)), int(f(2, 12) + f(2, 18)))

# D: mutant circuit (r1+r2) vs true i*(r1+r2) on 256^3
diff = 0
coinc_other = 0
for x in a:
    s = a[:, None] + a[None, :]
    d = s != x * s
    diff += int(d.sum())
    coinc_other += int((~d & ~((x == 1) | (s == 0))).sum())
print("D diff", diff, "coincidences outside i=1 or r1+r2=0:", coinc_other)
print("widths: series max", 510, (510).bit_length(), "voltage max", B, B.bit_length(), "circuit max", 255 * 510, (255 * 510).bit_length())
