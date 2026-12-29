"""Independent verification of Ahmady et al. (2021) arXiv:2108.03482v2 / PRD 104, 074013.

Checks legacy-7daa7fbe2201 without executing any author code:
- Parses all 6 mass tables directly from susy-revised_accepted.tex when --tex is supplied
  (and also verifies the full σ-potential table row-by-row via Eq. (43) + Eqs. (16)-(18) + Eqs. (37)-(39)).
- Quadrature check |M - sqrt(M_par^2 + M_perp^2)| <= 1.5 MeV across ALL 6 tables
  ('t Hooft Tables III-V / PRD II-IV and σ-potential Tables VI-VIII / PRD V-VII).
- Exact (n_par, j) inversion on every unique row of the 3 σ-potential tables (121 unique rows).
- Single-column repair diagnostics for Ξ_b(5790) and Υ(2S)(10020), Eq. (44) check,
  SymPy factorization of Eq. (43), and positive/negative controls.
"""

import argparse
from math import sqrt
import re
import sympy as sp

SIGMA = 0.12  # GeV, Table II (PRD VIII) and Eq. (43)

PARAMS = {
    "light": (0.523, {"q": 0.046, "s": 0.357}),
    "hl_c": (0.580, {"q": 0.330, "s": 0.500, "c": 1.470}),
    "hl_b": (1.000, {"q": 0.330, "s": 0.500, "b": 4.670}),
    "hh_cc": (0.600, {"q": 0.330, "c": 1.470}),  # q borrowed from heavy-light column
    "hh_bb": (1.070, {"q": 0.330, "b": 4.670}),
}

# Expected quark content for each distinct row name in the 3 σ-potential tables
QUARKS_LIGHT = {
    r"\pi(140)": "qq", r"h_{1}(1170)": "qq", r"\eta_{2}(1645)": "qq",
    r"\rho(770), \omega(780)": "qq", r"a_{2}(1320), f_{2}(1270)": "qq",
    r"\rho_{3}(1690), \omega_{3}(1670)": "qq", r"a_{4}(1970), f_{4}(2050)": "qq",
    r"N(940)": "qqq", r"N(1520)": "qqq", r"\Delta(1232)": "qqq",
    r"\Delta(1700)": "qqq", r"\Delta(1950)": "qqq",
    r"f_0(500)": "qqqq", r"a_{1}(1260)": "qqqq", r"\pi_{1}(1600)": "qqqq",
    r"\bar{K}(495)": "qs", r"\bar{K}_{1}(1270)": "qs", r"K_{2}(1770)": "qs",
    r"K^{*}(890)": "qs", r"K^{*}_{2}(1430)": "qs", r"K^{*}_{3}(1780)": "qs", r"K^{*}_{4}(2045)": "qs",
    r"\Lambda(1115)": "sqq", r"\Lambda(1520)": "sqq", r"\Sigma(1190)": "sqq",
    r"\Sigma(1385)": "sqq", r"\Sigma(1670)": "sqq", r"\Sigma(2030)": "sqq",
    r"K^{*}_{0}(1430)": "sqqq", r"K_{1}(1400)": "sqqq", r"K_{2}(1820)": "sqqq",
    r"a_{0}(980)": "qsqs", r"f_{0}(1370)": "qsqs", r"f_{1}(1420)": "qsqs",
    r"\eta^\prime(958)": "ss", r"h_{1}(1380)": "ss", r"\eta_{2}(1870)": "ss",
    r"\Phi(1020)": "ss", r"f'_{2}(1525)": "ss", r"\Phi_{3}(1850)": "ss", r"f_{2}(1640)": "ss",
    r"\Xi(1320)": "qss", r"\Xi(1620)": "qss", r"\Xi^{*}(1530)": "qss", r"\Xi(1820)": "qss",
    r"\Omega(1672)": "sss", r"K_{1}(1650)": "qsss",
}

# Fallback quark map by sector + (col_type, row_block) for unnamed "-" rows
def infer_quarks_light(block_idx, name, col_idx):
    # col_idx: 0=meson, 1=baryon, 2=tetraquark
    clean = re.sub(r"\s+", " ", name.replace("$", "").strip())
    if clean in QUARKS_LIGHT:
        return QUARKS_LIGHT[clean]
    if clean == "-" and col_idx == 2:
        # unnamed tetraquark states in light table: block 1=qqqq, block 3=sqqq, block 6=qsqs
        if block_idx <= 2:
            return "qqqq"
        elif block_idx <= 5:
            return "sqqq"
        return "qsqs"
    raise KeyError(f"Unmapped light row: block={block_idx}, col={col_idx}, name={clean!r}")


def parse_table_rows(tex, label):
    """Extract (block_idx, col_idx, name, M_par, M_perp, M) tuples from a LaTeX table by label."""
    blk = None
    for m in re.finditer(r"\\begin\{table\}.*?\\end\{table\}", tex, flags=re.S):
        cand = m.group(0)
        if f"\\label{{{label}}}" in cand:
            blk = cand
            break
    if blk is None:
        raise ValueError(f"Table label {label} not found")
    rows = []
    block_idx = 0
    for raw_line in blk.splitlines():
        line = raw_line.strip()
        if line.startswith("%"):
            continue
        if r"\hline" in line:
            block_idx += 100 if line.count(r"\hline") >= 2 else 1
        if "&" not in line or r"\\" not in line:
            continue
        # Remove trailing \\ and comments
        line = re.sub(r"%.*$", "", line)
        line = line.split(r"\\")[0]
        parts = [p.strip() for p in line.split("&")]
        if len(parts) != 15:
            continue
        if "J^{P(C)}" in parts[0]:
            block_idx = 0
            continue
        # Track section via meson name (robust against \hline formatting)
        if any(tok in parts[1] for tok in ("\\bar{B}", "B(", "B^{*}(", "B_{s", "\\eta_{b}", "h_{b}", "\\Upsilon", "\\chi_{b")):
            if block_idx < 100:
                block_idx += 100
        elif "Omega_{b}" in parts[6]:
            if block_idx < 100:
                block_idx += 100
        for cidx in range(3):
            sl = parts[cidx * 5:(cidx + 1) * 5]
            jpc, name, mp, mt, mm = sl
            if mp in ("-", "") or mt in ("-", "") or mm in ("-", ""):
                continue
            if not (mp.isdigit() and mt.isdigit() and mm.isdigit()):
                continue
            rows.append((block_idx, cidx, name, int(mp), int(mt), int(mm)))
    return rows


def find_fits(kappa, msum, a, b, c, sigma=SIGMA):
    hits = []
    for n in range(9):
        p2 = sigma * msum * (2 * n + 1) + (sigma ** 2) * n * (n + 1) + msum ** 2
        for j in range(12):
            t2 = 2 * j * (kappa ** 2)
            if max(
                abs(round(1000 * sqrt(p2)) - a),
                abs(round(1000 * sqrt(t2)) - b),
                abs(round(1000 * sqrt(p2 + t2)) - c),
            ) <= 1:
                hits.append((n, j))
    return hits


def infer_quarks_hl_hh(label, blk_id, cidx, name, mp):
    # cidx: 0=M, 1=B, 2=T
    if label == "Tab:heavy-light-BLFQ":
        if blk_id < 100:  # charm sector
            if cidx == 0:
                return "cs" if ("_s" in name or "_{s" in name) else "cq"
            elif cidx == 1:
                if "Omega" in name: return "css"
                if "Xi" in name: return "cqs"
                return "cqq"
            else:
                if blk_id >= 6: return "cqss"
                if "T" in name or ("D" in name and ("_s" in name or "_{s" in name)): return "cqqs"
                if blk_id >= 4 and name.strip() == "-": return "cqqs"
                return "cqqq"
        else:  # bottom sector
            if cidx == 0:
                return "bs" if ("_s" in name or "_{s" in name) else "bq"
            elif cidx == 1:
                if "Omega" in name: return "bss"
                if "Xi" in name: return "bqs"
                return "bqq"
            else:
                if blk_id >= 100 and name.strip() == "-" and mp >= 6000: return "bqss"
                if "s" in name: return "bqqs"
                return "bqqq"
    else:  # Tab:heavy-BLFQ
        if blk_id < 100:
            return {0: "cc", 1: "ccq", 2: "ccqq"}[cidx]
        else:
            return {0: "bb", 1: "bbq", 2: "bbqq"}[cidx]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tex", required=True, help="Path to susy-revised_accepted.tex")
    args = ap.parse_args()
    tex = open(args.tex, encoding="utf-8").read()

    print("== 1. SymPy identity & Eq. (44) check ==")
    m, s, n = sp.symbols("m sigma n")
    eq43 = s * m * (2 * n + 1) + s**2 * n * (n + 1) + m**2
    fact = (m + s * n) * (m + s * (n + 1))
    print(f"  Eq.(43) - (m+s*n)(m+s*(n+1)) = {sp.simplify(eq43 - fact)}")
    for sector, kappa, mQ in [("cc", 0.600, 1.470), ("bb", 1.070, 4.670)]:
        sig_eff = kappa ** 2 / (2 * mQ)
        print(f"  Eq.(44) {sector}: kappa^2/(2*m_Q) = {sig_eff:.5f} GeV vs sigma={SIGMA:.2f} GeV "
              f"(diff={100*(sig_eff/SIGMA-1):+.2f}%)")

    print("\n== 2. Quadrature scan M = sqrt(M_par^2 + M_perp^2) across ALL 6 LaTeX tables ==")
    labels = [
        ("Tab:light", "tHooft light"),
        ("Tab:heavy-light", "tHooft heavy-light"),
        ("Tab:heavy", "tHooft heavy-heavy"),
        ("Tab:light-BLFQ", "sigma light"),
        ("Tab:heavy-light-BLFQ", "sigma heavy-light"),
        ("Tab:heavy-BLFQ", "sigma heavy-heavy"),
    ]
    for lbl, desc in labels:
        rows = parse_table_rows(tex, lbl)
        bad = []
        for blk_id, cidx, name, mp, mt, mm in rows:
            calc = sqrt(mp * mp + mt * mt)
            if abs(calc - mm) > 1.5:
                bad.append((name, mp, mt, mm, round(calc, 2)))
        print(f"  {lbl:22s} ({desc:18s}): total_rows={len(rows):3d}, quad_fail={len(bad)}")
        for b in bad:
            print(f"    MISMATCH: {b}")

    print("\n== 3. Exact (n_par, j) fit on all unique rows of the 3 sigma-potential tables ==")
    seen = set()
    unique_count = 0
    failed = []
    ambig = []
    for lbl in ("Tab:light-BLFQ", "Tab:heavy-light-BLFQ", "Tab:heavy-BLFQ"):
        rows = parse_table_rows(tex, lbl)
        for blk_id, cidx, name, mp, mt, mm in rows:
            if lbl == "Tab:light-BLFQ":
                qstr = infer_quarks_light(blk_id, name, cidx)
                sec = "light"
            elif lbl == "Tab:heavy-light-BLFQ":
                qstr = infer_quarks_hl_hh(lbl, blk_id, cidx, name, mp)
                sec = "hl_c" if blk_id < 100 else "hl_b"
            else:
                qstr = infer_quarks_hl_hh(lbl, blk_id, cidx, name, mp)
                sec = "hh_cc" if blk_id < 100 else "hh_bb"
            key = (lbl, sec, qstr, mp, mt, mm)
            if key in seen:
                continue
            seen.add(key)
            unique_count += 1
            kappa, mass_map = PARAMS[sec]
            msum = sum(mass_map[ch] for ch in qstr)
            hits = find_fits(kappa, msum, mp, mt, mm)
            if not hits:
                failed.append((lbl, sec, name, qstr, kappa, msum, mp, mt, mm))
            elif len(hits) > 1:
                ambig.append((lbl, name, hits))

    print(f"  unique_rows_checked={unique_count}, fitted_ok={unique_count-len(failed)}, "
          f"ambiguous={len(ambig)}, failed={len(failed)}")
    for item in failed:
        lbl, sec, name, qstr, kappa, msum, mp, mt, mm = item
        print(f"  FAILED: {lbl} {name} (q={qstr}, msum={msum:.3f}): printed=({mp}, {mt}, {mm})")
        # Test nearest n_par values
        for n_t in range(4):
            p2 = SIGMA * msum * (2 * n_t + 1) + SIGMA**2 * n_t * (n_t + 1) + msum**2
            print(f"    n_par={n_t}: M_par={sqrt(p2)*1000:.2f} MeV")
        # Test single-column repairs
        if "Xi_{b}" in name:
            print(f"    repair M_par->5560: fits={find_fits(kappa, msum, 5560, mt, mm)}")
            # Alternative composition bs in same sector
            ms_bs = PARAMS["hl_b"][1]["b"] + PARAMS["hl_b"][1]["s"]
            best_bs = min((abs(sqrt(SIGMA*ms_bs*(2*nn+1)+SIGMA**2*nn*(nn+1)+ms_bs**2)*1000 - mp), nn,
                           sqrt(SIGMA*ms_bs*(2*nn+1)+SIGMA**2*nn*(nn+1)+ms_bs**2)*1000) for nn in range(6))
            print(f"    alt composition bs closest to {mp}: n_par={best_bs[1]}, M_par={best_bs[2]:.2f} MeV (diff={best_bs[0]:.2f})")
        if "Upsilon(2S)" in name:
            print(f"    repair M_perp->2621: fits={find_fits(kappa, msum, mp, 2621, mm)}")
            print(f"    repair M->9758:      fits={find_fits(kappa, msum, mp, mt, 9758)}")
            print(f"    Upsilon(1S) M_perp = sqrt(2)*1.070 = {sqrt(2)*1.070*1000:.2f} MeV")
            print(f"    2*kappa*sqrt(1.5)  = {2*1.070*sqrt(1.5)*1000:.2f} MeV")

    print("\n== 4. Controls ==")
    # Positive controls: Xi_b*(5950) and chi_b2(9910)
    print(f"  pos control Xi_b*(5950) (5560,2449,6075): {find_fits(1.000, 5.500, 5560, 2449, 6075)}")
    print(f"  pos control chi_b2(9910) (9640,2621,9990): {find_fits(1.070, 9.340, 9640, 2621, 9990)}")
    # Negative control: perturb sigma from 0.12 to 0.13 on sigma-light table
    neg_fail = 0
    rows_l = parse_table_rows(tex, "Tab:light-BLFQ")
    for blk_id, cidx, name, mp, mt, mm in rows_l:
        qstr = infer_quarks_light(blk_id, name, cidx)
        msum = sum(PARAMS["light"][1][ch] for ch in qstr)
        if not find_fits(PARAMS["light"][0], msum, mp, mt, mm, sigma=0.13):
            neg_fail += 1
    print(f"  neg control sigma=0.13 on Tab:light-BLFQ: {neg_fail}/{len(rows_l)} rows fail")


if __name__ == "__main__":
    main()
