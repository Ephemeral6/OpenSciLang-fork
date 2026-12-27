"""Compare numbers quoted in Sect. 4.1 (pp. 1295-1296) with Tables 1-2 (p. 1298).
Values transcribed by hand from the published PDF. Run: python -I text_tables.py"""
T1 = {  # Table 1: NOAA slope, NOAA corr, EN4 slope, EN4 corr
    "UP1 buoy (46014)": (0.99, 0.92, 0.70, 0.60),
    "Offshore UP1 buoy (46028)": (0.84, 0.86, 0.72, 0.63),
    "UP2 buoy (46225)": (0.99, 0.94, 0.78, 0.76),
    "South buoy (46026)": (0.97, 0.92, 0.77, 0.76),
    "CalCOFI OC": (0.81, 0.71, None, None),
    "CalCOFI UP": (0.91, 0.68, None, None),
}
T2 = {
    "Las Palmas east": (0.71, 0.89, 0.80, 0.71),
    "Santa Cruz": (0.89, 0.84, 0.71, 0.66),
    "Gran Canaria": (0.84, 0.87, 0.76, 0.54),
    "Tenerife south": (0.83, 0.88, 0.77, 0.53),
    "RaProCan OC": (0.63, 0.77, None, None),
    "RaProCan UP": (0.73, 0.71, None, None),
}
def chk(label, quoted, table_val):
    ok = quoted == table_val
    print(f"{'OK      ' if ok else 'MISMATCH'} {label}: text {quoted} / table {table_val}")
    return ok
print("-- Sect. 4.1 vs Table 1 --")
chk("UP1 buoy NOAA corr ('0.94 and 0.92, respectively')", 0.94, T1["UP1 buoy (46014)"][1])
chk("UP2 buoy NOAA corr", 0.92, T1["UP2 buoy (46225)"][1])
chk("both UP buoys slope 0.99", 0.99, T1["UP1 buoy (46014)"][0]); chk("", 0.99, T1["UP2 buoy (46225)"][0])
chk("offshore UP1 slope 0.84", 0.84, T1["Offshore UP1 buoy (46028)"][0]); chk("offshore UP1 corr 0.86", 0.86, T1["Offshore UP1 buoy (46028)"][1])
chk("south buoy (0.97 and 0.92)", (0.97, 0.92), T1["South buoy (46026)"][:2])
chk("CalCOFI UP slope 0.91", 0.91, T1["CalCOFI UP"][0]); chk("CalCOFI OC slope 0.81", 0.81, T1["CalCOFI OC"][0])
chk("CalCOFI OC corr 'moderate (0.68)'", 0.68, T1["CalCOFI OC"][1])
chk("CalCOFI UP corr 'high (0.71)'", 0.71, T1["CalCOFI UP"][1])
en4 = [v[3] for v in T1.values() if v[3] is not None]
print("EN4 corr Table 1:", en4, " text: 'northern (0.60 and 0.63), southern (both 0.76)'")
print("-- Sect. 4.1 vs Table 2 --")
q = {"Santa Cruz": (0.89, 0.84), "Gran Canaria": (0.84, 0.87), "Tenerife south": (0.83, 0.88)}
for k, (a, b) in q.items():
    s, c = T2[k][0], T2[k][1]
    print(f"{k}: text 'correlation {a} ({b})'; table slope {s}, corr {c} -> "
          + ("text first number = table SLOPE" if a == s and b == c else "other"))
chk("Las Palmas east slope 0.71", 0.71, T2["Las Palmas east"][0]); chk("Las Palmas east corr 0.89", 0.89, T2["Las Palmas east"][1])
chk("RaProCan UP (0.73, 0.71)", (0.73, 0.71), T2["RaProCan UP"][:2]); chk("RaProCan OC (0.63, 0.77)", (0.63, 0.77), T2["RaProCan OC"][:2])
e = [v[3] for v in T2.values() if v[3] is not None]
print(f"EN4 corr Table 2: {e}; locations with EN4 = {len(e)}; under 0.70 = {sum(x < 0.70 for x in e)}  (text: 'three out of five')")
print("-- negative control: injected swap must be caught --")
T1x = dict(T1); T1x["UP1 buoy (46014)"] = (0.99, 0.94, 0.70, 0.60); T1x["UP2 buoy (46225)"] = (0.99, 0.92, 0.78, 0.76)
print("after swapping Table 1 corr cells, text matches:", 0.94 == T1x["UP1 buoy (46014)"][1] and 0.92 == T1x["UP2 buoy (46225)"][1])
