# Independent recheck of Zhang et al., Batteries 2024, 10(12), 434: Sec. 4 text,
# Fig. 10, Table 2, Table 3, Eq. (16). Standard library only.
# Run: python -I recheck.py
from fractions import Fraction as F

MID = {1: 125, 2: 625, 3: 1500, 4: 2500}          # Sec. 4, midpoints as printed
RANGE = {1: (0, 250), 2: (251, 1000), 3: (1001, 2000), 4: (2001, 3000)}

# Off-diagonal rates (row = true class) as transcribed by me.
# "text": Sec. 4 paragraphs on Methods I-III; "fig10": Fig. 10 (a)-(c) rows.
TEXT = {("I", 2): {3: F("0.10")}, ("I", 4): {3: F("0.075")},
        ("II", 2): {3: F("0.0167")},
        ("III", 2): {3: F("0.125")}, ("III", 4): {1: F("0.125"), 2: F("0.125")}}
FIG10 = dict(TEXT)
FIG10[("I", 4)] = {2: F("0.075")}                 # Fig. 10a row Group 4: 0/7.50/0/92.50
FIG10_DIAG = {("I", 2): 90.00, ("I", 4): 92.50, ("II", 2): 98.33,
              ("III", 2): 87.50, ("III", 4): 75.00}

# Table 2: (Accuracy, Precision, Recall, F1); rows not listed are all 100.0.
T2 = {("I", 2): (95.0, 100.0, 90.0, 94.7), ("I", 4): (96.5, 92.9, 100.0, 96.3),
      ("II", 2): (99.5, 99.0, 100.0, 99.5),
      ("III", 2): (94.0, 87.9, 100.0, 93.5), ("III", 4): (87.5, 75.0, 100.0, 85.7)}
T3_AE = {("I", 2): 87.5, ("I", 4): 75.0, ("II", 2): 14.6,
         ("III", 2): 109.4, ("III", 4): 531.3}

print("1. recall implied by text MR (row-normalised) vs Fig.10 diagonal vs Table 2")
for k, row in TEXT.items():
    rec = (1 - sum(row.values())) * 100
    t2r = T2[k][2]
    shown = round(float(rec), 1)
    print(f"  Method {k[0]:>3} G{k[1]}: 100-MR = {float(rec):6.2f}  Fig10 diag = {FIG10_DIAG[k]:6.2f}"
          f"  Table2 recall = {t2r:5.1f}  -> {'consistent' if shown == t2r else 'INCONSISTENT'}")

print("2. Eq.(16) AE = sum MR x |PM-AM| vs Table 3")
for name, rd in (("text", TEXT), ("fig10", FIG10)):
    for k, row in rd.items():
        ae = sum(r * abs(MID[p] - MID[k[1]]) for p, r in row.items())
        print(f"  {name:5} Method {k[0]:>3} G{k[1]}: AE = {float(ae):8.4f}  Table3 = {T3_AE[k]}")

print("3. Table 2 arithmetic on non-trivial rows")
for k, (a, p, r, f1) in T2.items():
    print(f"  Method {k[0]:>3} G{k[1]}: 2PR/(P+R) = {2*p*r/(p+r):6.2f} (F1 {f1});"
          f"  (P+R)/2 = {(p+r)/2:6.2f} (Accuracy {a})")

print("4. correctly classified samples: Eq.(16) charges 0; |cycle - midpoint| range")
for g, (lo, hi) in RANGE.items():
    lo1 = max(lo, 1)
    print(f"  G{g} cycles {lo1}-{hi}: max |c-{MID[g]}| = {max(abs(c-MID[g]) for c in range(lo1, hi+1))}")

print("5. durations quoted in the record's attachment (Sec. 3 currents)")
print(f"  40 mAh at 0.5 mA = {40/0.5} h; x3000 = {40/0.5*3000/24/365:.2f} years")
print(f"  10 mAh at 0.5 mA = {10/0.5} h; x3000 = {10/0.5*3000/24/365:.2f} years")
print(f"  40 mAh charge + discharge at 35 mA = {80/35:.4f} h; x3000 = {80/35*3000/24:.1f} days")

print("6. Eq.(12) one-vs-rest accuracy, ASSUMING validation counts = 20% of 8 x group length")
VAL = {1: F(8 * 250, 5), 2: F(8 * 750, 5), 3: F(8 * 1000, 5), 4: F(8 * 1000, 5)}
N = sum(VAL.values())
for name, rd in (("text", TEXT), ("fig10", FIG10)):
    for m in ("I", "II", "III"):
        C = {(a, b): F(0) for a in VAL for b in VAL}
        for a in VAL:
            row = rd.get((m, a), {})
            C[(a, a)] = VAL[a] * (1 - sum(row.values(), F(0)))
            for b, r in row.items():
                C[(a, b)] = VAL[a] * r
        out = []
        for g in VAL:
            fn = sum(C[(g, b)] for b in VAL if b != g)
            fp = sum(C[(a, g)] for a in VAL if a != g)
            out.append(f"G{g} {float((N - fn - fp) / N) * 100:.2f}")
        print(f"  {name:5} Method {m:>3}: " + ", ".join(out))
