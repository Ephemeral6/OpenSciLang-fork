"""Exact 60%-45% coverage-ratio drag differences from Table 3 of
Appl. Sci. 2021, 11, 8927 (S1 silty loam, 30% MC dry basis).
Replicate values R1-R3 and printed means typed in from Table 3."""
from fractions import Fraction as F

# disc: (CR %, HDR %, DBD mm, (R1, R2, R3), printed mean)  -- only A1/A2 discs
T3 = {
    1: (45, 12.5, 10, ("7.8", "7.6", "7.4"), "7.6"),
    2: (60, 12.5, 10, ("7.2", "7.4", "7.1"), "7.2"),
    4: (45, 25, 10, ("7", "6.8", "6.9"), "6.9"),
    5: (60, 25, 10, ("7.1", "7.3", "6.8"), "7"),
    7: (45, 37.5, 10, ("9.8", "9.4", "9.2"), "9.5"),
    8: (60, 37.5, 10, ("8.3", "8.2", "8.3"), "8.3"),
    10: (45, 12.5, 20, ("7.5", "7.3", "7.2"), "7.3"),
    11: (60, 12.5, 20, ("7.4", "7.8", "8"), "7.7"),
    13: (45, 25, 20, ("6.9", "6.8", "7.1"), "6.9"),
    14: (60, 25, 20, ("6.6", "7", "6.5"), "6.8"),
    16: (45, 37.5, 20, ("9.5", "9.3", "9.2"), "9.3"),
    17: (60, 37.5, 20, ("7.9", "8.1", "8.5"), "8.2"),
    19: (45, 12.5, 30, ("7.7", "7.5", "7.5"), "7.6"),
    20: (60, 12.5, 30, ("7.7", "7.2", "7.4"), "7.4"),
    22: (45, 25, 30, ("6.9", "7.3", "6.9"), "7"),
    23: (60, 25, 30, ("6.4", "6.6", "6.7"), "6.6"),
    25: (45, 37.5, 30, ("9.8", "10", "9.5"), "9.8"),
    26: (60, 37.5, 30, ("9", "9.1", "9"), "9"),
}


def mean(r):
    return sum(F(x) for x in r) / 3


cell = {(cr, hdr, dbd): (mean(r), F(pm), d) for d, (cr, hdr, dbd, r, pm) in T3.items()}

# control: printed means should equal replicate means rounded to 0.1 N
for d, (cr, hdr, dbd, r, pm) in T3.items():
    if abs(mean(r) - F(pm)) > F(1, 20):
        print(f"disc {d}: printed mean {pm} vs replicate mean {float(mean(r)):.4f}")

print("DBD  HDR   diff(60-45) from replicates   diff from printed means")
for dbd in (10, 20, 30):
    for hdr in (12.5, 25, 37.5):
        a, b = cell[(45, hdr, dbd)], cell[(60, hdr, dbd)]
        print(f"{dbd:3d} {hdr:5}  {str(b[0]-a[0]):>8} = {float(b[0]-a[0]):+.4f} N"
              f"   {float(b[1]-a[1]):+.1f} N   (discs {a[2]}->{b[2]})")

lo = cell[(60, 12.5, 20)][0] - cell[(45, 12.5, 20)][0]
hi = cell[(60, 37.5, 20)][0] - cell[(45, 37.5, 20)][0]
print("DBD 20, HDR 12.5:", lo, " HDR 37.5:", hi, " equal-weight mean:", (lo + hi) / 2)
lo_p = cell[(60, 12.5, 20)][1] - cell[(45, 12.5, 20)][1]
hi_p = cell[(60, 37.5, 20)][1] - cell[(45, 37.5, 20)][1]
print("same from printed means:", lo_p, hi_p, (lo_p + hi_p) / 2)
