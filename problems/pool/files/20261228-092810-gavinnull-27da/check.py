"""Arithmetic checks for Zbizika et al., Atmosphere 2022, 13, 101 (doi 10.3390/atmos13010101).

Inputs are numbers printed in that paper (Sec. 3.1, Sec. 3.2, Eq. (1)) plus the
synthetic cases tau500 = 0.08 and a 78 deg N location. Standard library only.
"""
import math

R = 6371.0088  # mean Earth radius, km


def gc_km(lat1, lon1, lat2, lon2):
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dp, dl = p2 - p1, math.radians(lon2 - lon1)
    a = math.sin(dp / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2) ** 2
    return 2 * R * math.asin(math.sqrt(a))


def eq1(B, lat_man, lon_man, lat_bbe, lon_bbe):
    # Eq. (1): I = B / sqrt((LatMAN-LatBBE)^2 + (LongMAN-LongBBE)^2), degrees
    return B / math.hypot(lat_man - lat_bbe, lon_man - lon_bbe)


print("== 1. Angstrom threshold: tau440 - tau500 > 0.00401 at tau500 = 0.08 ==")
tau500, mae = 0.08, 0.00401
a_star = math.log(1 + mae / tau500) / math.log(500 / 440)
print(f"alpha* = ln(1+{mae}/{tau500})/ln(500/440) = {a_star:.5f}")
for a in (0.0, 0.38, 0.383, 0.5, 1.0, 1.5):
    d = tau500 * ((500 / 440) ** a - 1)
    print(f"  alpha={a:5.3f}  tau440-tau500={d:.6f}  >0.00401: {d > mae}")

print("\n== 2. Eq.(1) in degree space at 78 N ==")
B = 330.0  # any brightness temperature, K
man = (78.0, 15.0)
f_lat = (79.0, 15.0)  # 1 deg north
f_lon = (78.0, 16.0)  # 1 deg east
for name, f in (("dLat=1", f_lat), ("dLon=1", f_lon)):
    print(f"  {name}: I={eq1(B, *man, *f):.3f}  great-circle={gc_km(*man, *f):.3f} km")
ratio = gc_km(*man, *f_lat) / gc_km(*man, *f_lon)
print(f"  distance ratio = {ratio:.4f}; 1/cos(78 deg) = {1 / math.cos(math.radians(78)):.4f}")
# reversal: farther fire gets the larger I
fa, fb = (78.0, 16.0), (78.9, 15.0)  # A: 1.0 deg lon, B: 0.9 deg lat
ia, ib = eq1(B, *man, *fa), eq1(B, *man, *fb)
da, db = gc_km(*man, *fa), gc_km(*man, *fb)
print(f"  A dLon=1.0: I={ia:.3f}, {da:.2f} km;  B dLat=0.9: I={ib:.3f}, {db:.2f} km")
print(f"  B farther ({db / da:.2f}x) but I_B > I_A: {ib > ia}")
# coordinates used in the target record's attachment (recomputed here, R = 6371.0088 km)
for name, f in (("P", (68, 15)), ("Q", (78, 25)), ("R", (70, 15)), ("S", (78, 50)),
                ("n1", (77.9, 15)), ("n2", (78, 15.4))):
    print(f"  {name}={f}: I={eq1(B, *man, *f):.4f}  great-circle={gc_km(*man, *f):.2f} km")

print("\n== 3. Sec. 3.2 arithmetic ==")
tr0, va0, tr1, va1 = 0.00401, 0.00443, 0.002339, 0.002562
print(f"  dMAEtraining = {tr0 - tr1:.6f} (paper: 0.001671)")
print(f"  dMAEval      = {va0 - va1:.6f} (paper: 0.001738)")
print(f"  rel. training drop = {100 * (tr0 - tr1) / tr0:.3f}%")
print(f"  rel. val drop      = {100 * (va0 - va1) / va0:.3f}%  (paper: 42.167%, attributed to MAEtraining)")
print(f"  0.001738/0.00443   = {100 * 0.001738 / va0:.3f}%")
print(f"  val-train gap +BBE = {va1 - tr1:.6f} (paper: 0.000223); -BBE = {va0 - tr0:.6f} (paper: 0.00042)")
print(f"  abstract val MAE 0.0079 / Sec. 3.1 val MAE 0.00443 = {0.0079 / va0:.4f}")
print("\n== 4. Input counts (Table 1 vs Tables 2, 3; Sec. 2.2.4) ==")
man_items = ["Time", "Air Mass", "Latitude", "Longitude", "Water Vapor", "Site", "Day", "Month", "Year"]
ncc_items = ["Average daily Temperature", "Average daily Wind Speed"]
print(f"  Table 1 non-BBE items = {len(man_items) + len(ncc_items)} (Table 2 input layer: 13)")
print(f"  BBE params 2 x 7 days x 3 countries = {2 * 7 * 3}; 13 + 42 = {13 + 42} (Table 3 input layer: 55)")
