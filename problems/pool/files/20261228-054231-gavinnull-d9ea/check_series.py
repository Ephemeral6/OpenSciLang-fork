# Independent numeric check for the series(r1: u8, r2: u8) -> u16 contract.
U8, U16 = 2**8 - 1, 2**16 - 1
s = U8 + U8
print("max sum 255+255 =", s)
print("bit_length(510) =", s.bit_length())
print("u16 max - 510 =", U16 - s)
pairs = mismatch = 0
for a in range(U8 + 1):
    for b in range(U8 + 1):
        pairs += 1
        if (a + b) % 2**16 != a + b:
            mismatch += 1
print("pairs =", pairs, "wrap mismatches =", mismatch)
# Negative control: the same sum in u8 would wrap for many pairs.
wrap8 = sum(1 for a in range(256) for b in range(256) if (a + b) % 256 != a + b)
print("negative control, u8 result: wrap mismatches =", wrap8)
# Positive control from the kernel README example: 3 ohm + 4 ohm = 7 ohm, 2 A -> 14 V.
print("control 2*(3+4) =", 2 * (3 + 4))
