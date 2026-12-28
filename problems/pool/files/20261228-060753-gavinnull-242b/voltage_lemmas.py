"""Check which candidate `voltage` specs satisfy the kernel's lemma statements.

Lemma statements are transcribed from kernel/proofs/Lib.antt and kernel/specs/Lib.antt
(Ephemeral6/OpenSciLang @ dea53ea, archived in problems/engineering/files/archive-ephemeral6-1).
No upstream code is executed; this only evaluates the statements over a finite grid of naturals.
"""
from itertools import product

I_MAX, R_MAX = 255, 510  # u8 current; series of two u8 resistors <= 510

candidates = {
    "i*r (original spec)": lambda i, r: i * r,
    "r (record's mutant)": lambda i, r: r,
    "0": lambda i, r: 0,
    "2*i*r": lambda i, r: 2 * i * r,
    "i": lambda i, r: i,
    "i*r+1": lambda i, r: i * r + 1,
}

def series(r1, r2):
    return r1 + r2

def check(v):
    circuit = lambda i, r1, r2: v(i, series(r1, r2))
    grid_i = range(0, I_MAX + 1, 17)
    grid_r = range(0, 256, 15)
    split = all(circuit(i, a, b) == v(i, a) + v(i, b)
                for i, a, b in product(grid_i, grid_r, grid_r))
    # product_bound does not mention voltage: i*r <= 255*65535 for i<=255, r<=65535
    pbound = all(i * r <= 255 * 65535 for i, r in product((0, 1, 255), (0, 1, 65535)))
    zero = all(v(i, 0) == 0 for i in grid_i)
    one = all(v(i, 1) == i for i in grid_i)
    exact = all(v(i, r) == i * r for i, r in product(grid_i, range(R_MAX + 1)))
    return split, pbound, zero, one, exact

print("candidate | split_voltage | product_bound | v(i,0)=0 | v(i,1)=i | equals i*r")
for name, v in candidates.items():
    print(name, "|", " | ".join(str(x) for x in check(v)))

i, r1, r2 = 2, 12, 18
print("circuit(2 A, 12 ohm, 18 ohm): spec i*r ->", i * series(r1, r2), "V; mutant r ->", series(r1, r2), "V")
print("width: max series", 255 + 255, "<= u16 max", 2**16 - 1, "; max product", 255 * 65535, "<= u32 max", 2**32 - 1)
