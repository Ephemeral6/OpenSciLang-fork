"""Independent read-only audit and exact-Fraction oracle for pool/legacy-8ec4d7ef48ac
(Descartes La Dioptrique Discours second & Rattle/AnTT snell-model kernel verification).

Single-threaded, zero external network calls, zero local paths.
Pure Python 3 standard library only (fractions, math, json).
"""
from fractions import Fraction as F
import math
import time

t0 = time.monotonic()

print("== 1. Exact u8 x u8 optical moment check (65,536 pairs) ==", flush=True)
max_prod = 0
u8_ovf = 0
for n in range(256):
    for h in range(256):
        p = n * h
        if p > max_prod:
            max_prod = p
        if p >= 256:
            u8_ovf += 1
assert max_prod == 65025 <= 65535
assert u8_ovf == 63568
print(f"  Total pairs: {256*256}, max product: {max_prod} (<= 65535), u8 overflows (>=256): {u8_ovf}")

print("\n== 2. Exhaustive [0..16]^4 rational cube (83,521 quadruples) & 5 mutant checks ==", flush=True)
def valid(n1, n2, h1, R):
    return n1 > 0 and n2 > 0 and R > 0 and h1 <= R

def transmits(n1, n2, h1, R):
    return valid(n1, n2, h1, R) and n1 * h1 <= n2 * R

def is_tir(n1, n2, h1, R):
    return valid(n1, n2, h1, R) and n1 * h1 > n2 * R

def refract_exact(n1, n2, h1, R):
    if transmits(n1, n2, h1, R):
        return F(n1 * h1, n2)
    return None

counts = dict(total=0, valid=0, trans=0, tir=0, crit=0, non_int=0, exact_int=0)
mut = {k: [0, None] for k in ("relax_tir_bound", "allow_zero_n2", "swap_indices", "truncate_int_div", "narrow_u8_mul")}

for n1 in range(17):
    for n2 in range(17):
        for h1 in range(17):
            for R in range(17):
                counts["total"] += 1
                v = valid(n1, n2, h1, R)
                tr = transmits(n1, n2, h1, R)
                if v:
                    counts["valid"] += 1
                if tr:
                    counts["trans"] += 1
                    h2 = F(n1 * h1, n2)
                    if n1 * h1 == n2 * R:
                        counts["crit"] += 1
                    if h2.denominator == 1:
                        counts["exact_int"] += 1
                        # Reversibility check: sending h2 back from n2 to n1 recovers h1
                        assert refract_exact(n2, n1, h2.numerator, R) == F(h1)
                    else:
                        counts["non_int"] += 1
                    # Critical + 1 -> TIR (if h1 + 1 <= R)
                    if n1 * h1 == n2 * R and h1 + 1 <= R:
                        assert is_tir(n1, n2, h1 + 1, R)
                if is_tir(n1, n2, h1, R):
                    counts["tir"] += 1
                    assert n2 < n1  # TIR implies denser -> rarer
                # Dichotomy
                if v:
                    assert tr != is_tir(n1, n2, h1, R)

                # Mutants:
                # 1. relax_tir_bound: n1*h1 <= n2*R + 1 (valid inputs)
                m1 = v and (n1 * h1 <= n2 * R + 1)
                if m1 != tr:
                    mut["relax_tir_bound"][0] += 1
                    if mut["relax_tir_bound"][1] is None:
                        mut["relax_tir_bound"][1] = [n1, n2, h1, R]
                # 2. allow_zero_n2: omit n2 > 0 check while keeping n1 > 0, R > 0, h1 <= R, n1*h1 <= n2*R?
                #    Actually in mutant_allow_zero_n2: (n1>0, R>0, h1<=R, n1*h1 <= n2*R) triggers on n2=0 when h1=0!
                m2 = (n1 > 0 and R > 0 and h1 <= R and n1 * h1 <= n2 * R)
                if m2 != tr:
                    mut["allow_zero_n2"][0] += 1
                    if mut["allow_zero_n2"][1] is None:
                        mut["allow_zero_n2"][1] = [n1, n2, h1, R]
                # 3. swap_indices: valid and n2*h1 <= n1*R
                m3 = v and (n2 * h1 <= n1 * R)
                if m3 != tr:
                    mut["swap_indices"][0] += 1
                    if mut["swap_indices"][1] is None:
                        mut["swap_indices"][1] = [n1, n2, h1, R]
                # 4. truncate_int_div: when transmitting, compare (n1*h1)//n2 != (n1*h1)/n2
                if tr and F((n1 * h1) // n2, 1) != F(n1 * h1, n2):
                    mut["truncate_int_div"][0] += 1
                    if mut["truncate_int_div"][1] is None:
                        mut["truncate_int_div"][1] = [n1, n2, h1, R]
                # 5. narrow_u8_mul: optical_moment wraps mod 256; compare (tx, pair)
                m5_tx = v and (((n1 * h1) % 256) <= ((n2 * R) % 256))
                m5_pair = F((n1 * h1) % 256, n2) if m5_tx else None
                ref_pair = F(n1 * h1, n2) if tr else None
                if (m5_tx, m5_pair) != (tr, ref_pair):
                    mut["narrow_u8_mul"][0] += 1
                    if mut["narrow_u8_mul"][1] is None:
                        mut["narrow_u8_mul"][1] = [n1, n2, h1, R]

print(f"  Counts: {counts}")
for k, (cnt, first) in mut.items():
    print(f"  Mutant {k:18s}: mismatches={cnt:5d}, first={first}")

print("\n== 3. Benchmarks & IEEE-754 critical-angle checks ==", flush=True)
# Air -> water (3:4, R=100)
aw_trans = sum(1 for h1 in range(101) if transmits(3, 4, h1, 100))
h2_87 = refract_exact(3, 4, 87, 100)
assert aw_trans == 101 and h2_87 == F(261, 4) and F(65, 1) != h2_87
print(f"  Air->water (3:4, R=100): {aw_trans}/101 transmit; h1=87 -> {h2_87} (!= 65)")

# Glass -> air (3:2, R=100)
ga_trans = sum(1 for h1 in range(101) if transmits(3, 2, h1, 100))
ga_tir = sum(1 for h1 in range(101) if is_tir(3, 2, h1, 100))
assert ga_trans == 67 and ga_tir == 34 and transmits(3, 2, 66, 100) and is_tir(3, 2, 67, 100) and is_tir(3, 2, 71, 100)
print(f"  Glass->air (3:2, R=100): {ga_trans} transmit (0..66), {ga_tir} TIR (67..100)")

# Exact critical grazing + IEEE-754 tests
assert refract_exact(13, 11, 11, 13) == F(13, 1) and is_tir(13, 11, 12, 13)
assert refract_exact(25, 7, 7, 25) == F(25, 1) and is_tir(25, 7, 8, 25)
v_trig = 0.13 * math.sin(math.asin(0.11 / 0.13)) / 0.11
v_b64 = 25.0 * (7.0 / 25.0) / 7.0
asin_err = None
try:
    math.asin(v_b64)
except ValueError as e:
    asin_err = str(e)
print(f"  Exact critical (13,11,11,13) -> h2=13=R (+1 -> TIR); trig float = {v_trig!r}")
print(f"  Exact critical (25, 7, 7,25) -> h2=25=R (+1 -> TIR); bin64 float = {v_b64!r} (>1: {v_b64 > 1.0}, asin error={asin_err!r})")
print(f"\nALL INDEPENDENT CHECKS PASSED in {time.monotonic() - t0:.2f}s.")
