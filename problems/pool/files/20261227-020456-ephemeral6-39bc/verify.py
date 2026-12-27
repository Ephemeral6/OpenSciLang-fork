"""Re-check of legacy-0234fa1bd666: Liang et al. (2022) JMSE 10(7) 964, Table 1.

Usage: python -I verify.py PATH_TO_MDPI_HTML
Table 1 is parsed directly from the publisher HTML (no hand transcription).
All budget arithmetic uses integer tenths of MW, so differences are exact.
"""
import html, re, sys

sys.stdout.reconfigure(encoding="utf-8")
src = open(sys.argv[1], encoding="utf-8").read()

# ------------------------------------------------------------ parse Table 1
tab = next(m.group(0) for m in re.finditer(r"<table.*?</table>", src, re.S)
           if "Total energy flux" in m.group(0))
rows = []
for r in re.findall(r"<tr.*?</tr>", tab, re.S):
    cells = [html.unescape(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", c))).strip()
             for c in re.findall(r"<t[hd][^>]*>(.*?)</t[hd]>", r, re.S)]
    rows.append(cells)

def tenths(s):
    s = s.replace("\u2212", "-")
    return int(round(float(s) * 10))

T = {}
scen = None
for c in rows:
    if len(c) >= 8 and c[1] == "Total energy flux":
        scen = c[0]
        T[scen] = {"total": [tenths(x) for x in c[2:7]], "D": tenths(c[7]), "B": tenths(c[8])}
    elif scen and c and c[0] in ("Kinetic part", "Potential part"):
        T[scen][c[0].split()[0].lower()] = [tenths(x) for x in c[1:6]]
names = list(T)
print("scenarios parsed:", names)
for k in names:
    print(f"  {k:11s} S1..S5 {[v/10 for v in T[k]['total']]} D {T[k]['D']/10} B {T[k]['B']/10}")
assert names == ["PSL", "RSLR", "0.33 m SLR", "SSP245", "SSP585"]

def budget(tot):
    s1, s2, s3, s4, s5 = tot
    assert min(s1, s2, s3, s4) > 0 and s5 < 0, "sign convention violated"
    I = s1 + s2 + s3 + s4
    O = -s5
    return I, O, I - O

def f(x):
    return f"{x/10:+.1f}"

# ------------------------------------------------------------ 1. inflow / export
print("\n[1] I, O, N and changes relative to PSL")
I0, O0, N0 = budget(T["PSL"]["total"])
print(f"  PSL I={I0/10} O={O0/10} N={N0/10}  (positive control: N == D {N0 == T['PSL']['D']})")
for k in names[1:]:
    I, O, N = budget(T[k]["total"])
    print(f"  {k:11s} I={I/10} O={O/10} N={N/10}  dI={f(I-I0)} dO={f(O-O0)} dN={f(N-N0)}")

# ------------------------------------------------------------ 2. non-uniform minus uniform
print("\n[2] RSLR minus uniform 0.33 m")
a, b = T["RSLR"]["total"], T["0.33 m SLR"]["total"]
d = [x - y for x, y in zip(a, b)]
print("  S1..S5 diff:", [f(x) for x in d], " sum S1..S4:", f(sum(d[:4])), " dN:", f(budget(a)[2] - budget(b)[2]))
print("  dD:", f(T["RSLR"]["D"] - T["0.33 m SLR"]["D"]), " dB:", f(T["RSLR"]["B"] - T["0.33 m SLR"]["B"]),
      " residual (dD-dB):", f((T["RSLR"]["D"] - T["0.33 m SLR"]["D"]) - (T["RSLR"]["B"] - T["0.33 m SLR"]["B"])))
swap = list(a); swap[1] = b[1]
print("  RSLR with S2 of uniform -> dN:", f(budget(swap)[2] - budget(b)[2]))
# negative control: make S4 identical
neg = list(a); neg[3] = b[3]
print("  neg. control (S4 equalised) dS4:", f(neg[3] - b[3]), " dN:", f(budget(neg)[2] - budget(b)[2]))
try:
    bad = list(a); bad[4] = -bad[4]; budget(bad)
    print("  neg. control (S5 sign flipped): NOT rejected")
except AssertionError as e:
    print("  neg. control (S5 sign flipped): rejected ->", e)

# ------------------------------------------------------------ 3. closure & rounding envelope
print("\n[3] closure S1+..+S5 - D per scenario:",
      [f(sum(T[k]["total"]) - T[k]["D"]) for k in names])
print("  rounding envelope: dN over 10 rounded terms <= 0.50 MW; dD over 2 terms <= 0.10 MW")

# ------------------------------------------------------------ 4. D - B and percentages
print("\n[4] D - B:", [T[k]["D"]/10 - T[k]["B"]/10 for k in names])
print("  rounded:", [f"{(T[k]['D'] - T[k]['B'])/10:.1f}" for k in names])
for k in names[1:]:
    pd = 100 * (T["PSL"]["D"] - T[k]["D"]) / T["PSL"]["D"]
    pb = 100 * (T["PSL"]["B"] - T[k]["B"]) / T["PSL"]["B"]
    print(f"  {k:11s} D down {pd:.2f}%  B down {pb:.2f}%")

# ------------------------------------------------------------ 5. Section 3.3.2 sentences (new)
print("\n[5] Sect. 3.3.2: '6-18% more ... through S5' and '12.6-50.1 MW declines through S4'")
for k in names[1:]:
    t = T[k]["total"]; t0 = T["PSL"]["total"]
    print(f"  {k:11s} S5 export +{100*(-t[4]+t0[4])/(-t0[4]):.2f}%   S4 change {f(t[3]-t0[3])} MW")

# ------------------------------------------------------------ 6. kinetic + potential = total (new)
print("\n[6] kinetic + potential - total (tenths of MW); |.|<=1 allowed for rounding")
bad = []
for k in names:
    diffs = [ki + po - to for ki, po, to in zip(T[k]["kinetic"], T[k]["potential"], T[k]["total"])]
    print(f"  {k:11s}", diffs)
    bad += [(k, i + 1, x) for i, x in enumerate(diffs) if abs(x) > 1]
print("  cells outside rounding:", bad or "none")
# negative control: add 1.0 MW to one kinetic cell
k0 = "SSP245"
inj = list(T[k0]["kinetic"]); inj[2] += 10
print("  neg. control (+1.0 MW on SSP245 S3 kinetic) detected:",
      abs(inj[2] + T[k0]["potential"][2] - T[k0]["total"][2]) > 1)

# ------------------------------------------------------------ 7. synthetic examples in the record
print("\n[7] synthetic examples")
rho = 1025.0
for u in ((1, 2), (2, 1)):
    cd = (0.002, 0.004)
    print(f"  cd={cd} |u|={u}: mean rho*cd*|u|^3 = {sum(rho*c*v**3 for c, v in zip(cd, u))/2:.4f} W/m2")
print(f"  79 yr x 3.3 mm/yr = {79*3.3/1000:.4f} m;  100 yr x 3.3 = {100*3.3/1000:.2f} m;"
      f"  100 yr x (3.3-4.0) = {100*(3.3-4.0)/1000:+.2f} m")
print(f"  SSP: 0.56+0.012 = {0.56+0.012:.3f} -> 0.57;  0.77+0.012 = {0.77+0.012:.3f} -> 0.78")
print(f"  1.6-4.7 mm/yr x 100 yr = {1.6*100/1000:.2f}-{4.7*100/1000:.2f} m; mean 3.3 mm/yr -> {3.3*100/1000:.2f} m")
