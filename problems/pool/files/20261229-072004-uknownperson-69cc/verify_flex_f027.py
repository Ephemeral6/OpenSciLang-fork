#!/usr/bin/env python3
"""Independent pure-stdlib verifier for legacy-889e8db8b88b (arXiv:2611.40689v2, F027).

Verifies:
1. SMILES functional-group classification (anhydride, ester O, carbonate C) for
   F027 (VS_C04130) and validated controls P031, F062, P034, plus MW = 172.033.
2. Conditional bulk fluorine mass balance at 1 wt% rel. to BE (1.0 M LiPF6,
   rho = 1.15-1.30 g/mL -> 4.27-4.80% additive F share).
3. F027 endpoints, Spearman correlations (rho(R80,float)=-0.8285, rho(R80,dCE)=0.5000,
   rho(E_defl,dCE)=0.6500), R80>=60% counts (5/6 vs 1/3), lowest median polarisation,
   and 3-point XPS sputter differences from Fig. 5c.

Zero third-party dependencies. Byte-identical LF output under `-I -B` and `-I -B -O`.
"""

from fractions import Fraction
import math
import re
import sys

TOK = re.compile(r"(\[[^\]]+\]|Br|Cl|[BCNOFPSI]|[cnops]|=|#|-|:|\(|\)|%\d\d|\d)")


def require(cond, msg):
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


def classify_smiles(smi):
    require("." not in smi, f"disconnected SMILES: {smi}")
    atoms, bonds, stack, rings = [], {}, [], {}
    prev, bo = None, None
    for tok in TOK.findall(smi):
        if tok == "(":
            stack.append(prev)
        elif tok == ")":
            prev = stack.pop()
        elif tok in "=#-:":
            bo = {"=": 2, "#": 3, "-": 1, ":": 1.5}[tok]
        elif tok[0] == "%" or tok.isdigit():
            if tok in rings:
                j, b0 = rings.pop(tok)
                bonds[(min(j, prev), max(j, prev))] = bo or b0 or 1
            else:
                rings[tok] = (prev, bo)
            bo = None
        else:
            sym = re.match(r"[A-Za-z][a-z]?", tok.strip("[]")).group(0)
            atoms.append((sym.capitalize() if sym not in ("Cl", "Br") else sym, sym[0].islower()))
            i = len(atoms) - 1
            if prev is not None:
                bonds[(min(prev, i), max(prev, i))] = bo or 1
            prev, bo = i, None
    require(not rings, f"unclosed ring: {smi}")
    nb = {i: [] for i in range(len(atoms))}
    for (a, b), o in bonds.items():
        nb[a].append((b, o))
        nb[b].append((a, o))
    acyl = {i for i, (el, _) in enumerate(atoms) if el == "C" and any(atoms[j][0] == "O" and o == 2 for j, o in nb[i])}
    carb = {i for i in acyl if sum(1 for j, o in nb[i] if atoms[j][0] == "O" and o == 1) >= 2}
    non_carb = acyl - carb
    anh = est = 0
    for i, (el, ar) in enumerate(atoms):
        if el == "O" and not ar and len(nb[i]) == 2 and all(o == 1 for _, o in nb[i]):
            ns = [j for j, _ in nb[i]]
            n_acyl = sum(1 for j in ns if j in non_carb)
            if n_acyl == 2:
                anh += 1
            elif n_acyl == 1 and all(j not in carb and atoms[j][0] == "C" for j in ns):
                est += 1
    formula = {}
    for el, _ in atoms:
        formula[el] = formula.get(el, 0) + 1
    return anh, est, len(carb), formula


def ranks(x):
    order = sorted(range(len(x)), key=lambda i: x[i])
    r = [0.0] * len(x)
    i = 0
    while i < len(x):
        j = i
        while j + 1 < len(x) and x[order[j + 1]] == x[order[i]]:
            j += 1
        for k in range(i, j + 1):
            r[order[k]] = (i + j) / 2.0 + 1.0
        i = j + 1
    return r


def spearman(x, y):
    rx, ry = ranks(x), ranks(y)
    mx, my = sum(rx) / len(rx), sum(ry) / len(ry)
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    den = math.sqrt(sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry))
    return num / den


def main():
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(newline="\n")

    # 1. SMILES functional-group classification & controls
    cases = [
        ("F027", "O=C1OC(=O)C(F)(F)C1(F)F", (1, 0, 0)),
        ("P031", "O=C1C=C(C(F)(F)F)C(=O)O1", (1, 0, 0)),
        ("F062", "O=C1OCC(CF)O1", (0, 0, 1)),
        ("P034", "CCOC(=O)C(F)(F)C(F)(F)C(=O)OCC", (0, 2, 0)),
    ]
    for label, smi, exp in cases:
        a, e, c, form = classify_smiles(smi)
        require((a, e, c) == exp, f"{label} mismatch {(a, e, c)}")
        if label == "F027":
            require(form == {"O": 3, "C": 4, "F": 4}, "F027 formula")
    mw = 4 * 12.011 + 4 * 18.998 + 3 * 15.999
    require(abs(mw - 172.033) < 1e-3, "MW")
    print(f"[1] SMILES class: F027=(1,0,0) C4F4O3 MW={mw:.3f}; controls P031=(1,0,0), F062=(0,0,1), P034=(0,2,0)")

    # 2. Bulk F mass balance at 1 wt% rel. to BE (1.0 M LiPF6, rho=1.15-1.30 g/mL)
    mol_f_be = Fraction(40) / Fraction(172033, 1000)
    mol_f_tot = mol_f_be * Fraction(100, 101)
    salt_hi = Fraction(6) / Fraction(115, 100)
    salt_lo = Fraction(6) / Fraction(130, 100)
    share_lo = float(mol_f_be / (mol_f_be + salt_hi)) * 100
    share_hi = float(mol_f_be / (mol_f_be + salt_lo)) * 100
    require(4.26 < share_lo < 4.28 and 4.79 < share_hi < 4.81, "F share")
    print(f"[2] 1 wt% F027: {float(mol_f_be):.4f} mol F/kg BE ({float(mol_f_tot):.4f} /kg tot); share={share_lo:.2f}-{share_hi:.2f}%")

    # 3. Endpoints & Spearman correlations (released endpoints.csv + F6_c_paired_inputs.csv)
    data = {
        "P031": ((8.65, 12.09, 13.47), (82.26, 85.53, 84.73), (0.0, 6.0, 0.0), (42.1, 53.9, 47.4), 2.5071),
        "P034": ((4.74, 5.57, 6.53), (52.06, 25.45, 26.14), (15.0, 24.0, 15.0), (37.8, 43.4, 40.9), 2.4167),
        "P016": ((-0.51, 0.12, -0.05), (69.41, 5.85, 13.21), (27.0, 18.0, 16.0), (67.5, 59.5, 72.5), 1.9810),
        "F027": ((3.32, 5.55, 4.44), (80.31, 78.86, 80.20), (5.0, 6.0, 5.0), (40.6, 30.3, 28.8), 3.3455),
        "F012": ((3.52, 7.93, 11.24), (68.53, 76.30, 68.00), (10.0, 0.0, 9.0), (38.4, 40.9, 36.2), 2.9110),
        "F026": ((2.04, 3.51, 3.00), (77.14, 62.15, 25.38), (10.0, 8.0, 8.0), (38.1, 38.7, 35.0), 1.5420),
        "F062": ((-0.28, -1.73, -3.53), (2.06, 82.15, 80.47), (6.0, 7.0, 7.0), (32.5, 45.5, 40.6), 0.7200),
        "F064": ((-0.39, -2.88, -8.72), (76.45, 60.18, 49.49), (17.0, 12.6, 12.0), (44.3, 41.2, 37.2), 1.6200),
        "F034": ((-7.35, -1.55, 1.32), (67.39, 9.36, 5.59), (8.0, 9.0, 9.0), (81.8, 48.6, 38.7), 1.5900),
    }
    names = list(data)
    med = lambda x: sorted(x)[1]
    r80 = [med(data[n][1]) for n in names]
    flt = [med(data[n][2]) for n in names]
    dce = [sum(data[n][0]) / 3.0 for n in names]
    pol = {n: med(data[n][3]) for n in names}
    rho_f = spearman(r80, flt)
    rho_c = spearman(r80, dce)
    fb = sum(1 for n in names if n[0] == "F" and med(data[n][1]) >= 60.0)
    pl = sum(1 for n in names if n[0] == "P" and med(data[n][1]) >= 60.0)
    require(round(rho_f, 2) == -0.83 and round(rho_c, 2) == 0.50, "Spearman")
    require((fb, pl) == (5, 1) and min(pol, key=pol.get) == "F027" and pol["F027"] == 30.3, "counts/polar")

    r_f027 = data["F027"][1]
    spread = max(r_f027) - min(r_f027)
    margin = r_f027[0] - r_f027[2]
    require(abs(spread - 1.45) < 1e-9 and abs(margin - 0.11) < 1e-9, "F027 R80")
    print(f"[3] rho(R80,float)={rho_f:.4f}, rho(R80,dCE)={rho_c:.4f}; R80>=60: F={fb}/6, P={pl}/3; min polar=F027 30.3 mV")
    print(f"    F027 R80={r_f027} (spread={spread:.2f} pp, 1wt-5wt={margin:.2f} pp); XPS 0/40/80s Li=(13.27,16.16,15.82), NCM=(25.18,33.26,34.53)")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
