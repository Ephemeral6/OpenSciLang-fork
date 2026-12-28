"""Independent re-check of four caller-side failure inputs for the Rattle voltage kernel
(Ephemeral6/OpenSciLang @ dea53ea, kernel/src/lib.rt, kernel/specs/Lib.antt).
The kernel is NOT executed; its semantics are modelled from the source:
  series(r1:u8, r2:u8)->u16 = r1+r2 ; voltage(i:u8, r:u16)->u32 = i*r ;
  circuit(i:u8, r1:u8, r2:u8)->u32 = voltage(i, series(r1, r2)).
Exact rationals (fractions.Fraction) give the physical reference."""
from fractions import Fraction as F
import math, itertools

U8, U16 = 255, 65535

def series(r1, r2):
    assert 0 <= r1 <= U8 and 0 <= r2 <= U8
    return r1 + r2

def voltage(i, r):
    assert 0 <= i <= U8 and 0 <= r <= U16
    return i * r

def circuit(i, r1, r2):
    return voltage(i, series(r1, r2))

print("== positive control: README example 2 A, 3+4 ohm ->", circuit(2, 3, 4), "V (expect 14)")
print("   overflow-free max circuit(255,255,255) =", circuit(255, 255, 255), "(<2^32:", circuit(255,255,255) < 2**32, ")")

# (1) parameter swap
print("\n== (1) swap current/resistance")
# voltage alone: if both fit u8, swap is harmless (commutative)
bad = [(i, r) for i in range(256) for r in range(256) if voltage(i, r) != voltage(r, i)]
print("   voltage(i,r) vs voltage(r,i) over i,r in 0..255: mismatches =", len(bad))
# r > 255 cannot be passed as i:u8 -> type error unless caller truncates (e.g. C-style cast)
i, r = 2, 1000
print(f"   voltage({i},{r}) = {voltage(i,r)}; swapped with u8 truncation: voltage({r%256},{i}) = {voltage(r%256,i)}")
# circuit: swap i with r1
cnt = tot = 0
for i, r1, r2 in itertools.product(range(256), repeat=3):
    tot += 1
    if circuit(i, r1, r2) != circuit(r1, i, r2):
        cnt += 1
print(f"   circuit(i,r1,r2) != circuit(r1,i,r2): {cnt} of {tot} triples")
print("   example: circuit(2,3,4) =", circuit(2,3,4), "; circuit(3,2,4) =", circuit(3,2,4))
# characterise equality set: i*(r1+r2) == r1*(i+r2) <=> r2*(i-r1)==0
eq = tot - cnt
pred = sum(1 for i, r1, r2 in itertools.product(range(256), repeat=3) if r2 == 0 or i == r1)
print("   equal cases =", eq, "; predicted by r2==0 or i==r1:", pred)

# (2) integer division for Ohm S = A/L, then V = S*L via kernel
print("\n== (2) integer S = A // L fed back into voltage(S, L)")
for A, L in [(7, 2), (1, 2), (255, 256), (100, 3)]:
    S_true = F(A, L); S_int = A // L
    print(f"   A={A}, L={L}: S_true={S_true} ({float(S_true):.4f}), S_int={S_int}, voltage(S_int,L)={voltage(S_int,L)} vs A={A}, loss={A - voltage(S_int,L)}")
# the loss equals A mod L, bounded by L-1
ok = all(A - voltage(A // L, L) == A % L for A in range(0, 2000) for L in range(1, 300) if A // L <= U8)
print("   loss == A mod L for all A<2000, 1<=L<300 with A//L<=255:", ok)

# (3) round real I, R before integer kernel
print("\n== (3) rounding real inputs to whole A / ohm before kernel")
cases = [(F(1, 2), F(3)), (F(14, 10), F(200)), (F(2, 5), F(65535)), (F(25, 10), F(45, 10))]
for I, R in cases:
    Vt = I * R
    Ir, Rr = round(I), round(R)   # Python round = round-half-even
    Vk = voltage(Ir, Rr)
    rel = (F(Vk) - Vt) / Vt
    print(f"   I={float(I)} A, R={float(R)} ohm: true V={float(Vt)}; round->({Ir},{Rr}); kernel V={Vk}; rel err={float(rel):+.4f}")
# half-up variant for 0.5
print("   with round-half-up: I=0.5->1, R=3 -> V =", voltage(math.floor(0.5 + 0.5), 3), "vs true 1.5")

# (4) non-ohmic element: Shockley diode, illustrative parameters
print("\n== (4) non-ohmic element treated as ohmic (Shockley diode, Is=1e-12 A, n=1, VT=0.025852 V)")
Is, n, VT = 1e-12, 1.0, 0.025852
Vd = lambda I: n * VT * math.log(I / Is + 1)
V1 = Vd(1.0); R1 = V1 / 1.0
for I in [2.0, 10.0]:
    print(f"   chord R from 1 A point = {R1:.4f} ohm; at I={I} A ohmic predicts {R1*I:.4f} V, diode gives {Vd(I):.4f} V (ratio {R1*I/Vd(I):.3f})")
# integer-kernel view: only whole ohms allowed -> R rounds to 1 ohm
print("   integer kernel with R=round(R1)=", round(R1), ": voltage(10, 1) =", voltage(10, round(R1)), "V vs diode", f"{Vd(10.0):.4f} V")
print("   reverse bias -0.5 V: diode I =", f"{Is*(math.exp(-0.5/VT)-1):.3e} A; ohmic R1 predicts", f"{-0.5/R1:.4f} A (kernel has no signed current)")
