"""Negative controls for dims.py: an incomplete group and an invalid character."""
from dims import dim, C4V, I, MX, MY, C2, SW, C4, C4i, ASW
bad_group = [I, MX, MY, C2, SW, C4]          # C4^-1 and anti-diagonal mirror omitted: not a group
bad_char = [1, 1, 1, -1, -1, -1, -1, -1]     # C2 -> -1 together with B1-like signs: not a C4v character
for L in (4, 6):
    print(f"L={L} incomplete group (quotient, remainder):", dim(L, bad_group))
    print(f"L={L} invalid character (quotient, remainder):", dim(L, C4V, bad_char))
