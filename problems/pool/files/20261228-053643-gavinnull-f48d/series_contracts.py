"""Exhaustive check of specifications of series(r1: u8, r2: u8) -> u16 (pure Python, no deps).

Specifications, over every input pair 0 <= r1, r2 <= 255 (65536 pairs):
  eq       : result == r1 + r2              (current contract, specs.series)
  le510    : result <= 510                  (weakened contract)
  max_le   : max(r1, r2) <= result <= 510
  le_sym   : result <= 510 and result is symmetric in (r1, r2)
  point    : series(255, 255) == 510        (single-point test)
Set A: variants chosen by the verifier before reading the record.
Set B: the nine variants named in the record under review, retyped from their names/definitions.
"""

A = {
    "correct": lambda a, b: a + b,
    "const_510": lambda a, b: 510,
    "two_max": lambda a, b: 2 * max(a, b),
    "two_min": lambda a, b: 2 * min(a, b),
    "max_only": lambda a, b: max(a, b),
    "r1_twice": lambda a, b: 2 * a,
    "wrap_u8": lambda a, b: (a + b) % 256,
    "sat_255": lambda a, b: min(a + b, 255),
    "abs_diff": lambda a, b: abs(a - b),
    "zero": lambda a, b: 0,
    "off_by_one": lambda a, b: a + b + 1,
    "product": lambda a, b: a * b,
}

B = {
    "correct": lambda a, b: a + b,
    "wrap_u8": lambda a, b: (a + b) % 256,
    "sat_u8": lambda a, b: min(a + b, 255),
    "max": lambda a, b: max(a, b),
    "or": lambda a, b: a | b,
    "xor": lambda a, b: a ^ b,
    "two_max": lambda a, b: 2 * max(a, b),
    "const_510": lambda a, b: 510,
    "drop_r2": lambda a, b: a,
}

PAIRS = [(a, b) for a in range(256) for b in range(256)]
SPECS = {
    "eq": lambda f: all(f(a, b) == a + b for a, b in PAIRS),
    "le510": lambda f: all(f(a, b) <= 510 for a, b in PAIRS),
    "max_le": lambda f: all(max(a, b) <= f(a, b) <= 510 for a, b in PAIRS),
    "le_sym": lambda f: all(f(a, b) <= 510 and f(a, b) == f(b, a) for a, b in PAIRS),
    "point": lambda f: f(255, 255) == 510,
}


def report(title, variants):
    print(f"== {title}: {len(variants)} variants")
    for name, f in variants.items():
        assert all(0 <= f(a, b) <= 65535 for a, b in PAIRS), name  # fits u16
        wrong = [(a, b) for a, b in PAIRS if f(a, b) != a + b]
        first = wrong[0] if wrong else None
        print(f"  {name:11} wrong_pairs={len(wrong):5} first={first} f(255,255)={f(255, 255)}")
    for s, test in SPECS.items():
        ok = [n for n, f in variants.items() if test(f)]
        print(f"  spec {s:7} accepts {len(ok)}: {ok}")


report("A (verifier's own set)", A)
report("B (record's nine variants)", B)

# split_voltage is a theorem about N; a wrong circuit body does not affect it.
R = range(256)
print("split_all", all(i * (x + y) == i * x + i * y for i in R for x in R for y in R))
bad = 0
first = None
for i in R:
    for x in R:
        for y in R:
            if i * (x + x) != i * (x + y):
                bad += 1
                if first is None:
                    first = (i, x, y)
print("mutant voltage(i, series(r1, r1)) wrong", bad, "first", first)
pb = 255 * 65535
print("product_bound rhs", pb, "bits", pb.bit_length(), "u32 max", 2**32 - 1, "u16 margin", 65535 - 510)
