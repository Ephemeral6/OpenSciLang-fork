#!/usr/bin/env python3
"""Independent verification audit of Price et al. (ACP 2026) / legacy-92c38a492736.

Passively reads acp-26-16309-2026.xml and Zenodo 19568552 code/notebook archive
(notebooks, runscripts, namelists, embedded stdout only; zero execution of author
code, no 7.96 GB NetCDF or 106 MB Fortran zip downloads). No local paths hardcoded.
"""
import argparse
import json
import math
import os
import re
import zipfile


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", required=True)
    args = ap.parse_args()
    dd = args.data_dir

    z = zipfile.ZipFile(os.path.join(dd, "code.zip"))
    names = [n for n in z.namelist() if not n.endswith("/")]
    print(f"CODE_ZIP_FILES={len(names)}")

    def find_one(substr):
        hits = [n for n in names if substr in n]
        return hits[0] if hits else None

    def show_nb_hits(nb_sub, keywords, check_stdout=False):
        fn = find_one(nb_sub)
        if not fn:
            print(f"MISSING {nb_sub}")
            return
        nb = json.loads(z.read(fn))
        print(f"\n=== {fn} ({len(nb['cells'])} cells) ===")
        for ci, cell in enumerate(nb["cells"]):
            src = "".join(cell["source"])
            for ln_no, ln in enumerate(src.splitlines(), 1):
                if any(k in ln for k in keywords):
                    print(f"  [C{ci} L{ln_no}] {ln.strip()[:140]}")
            if check_stdout:
                for out in cell.get("outputs", []):
                    txt = "".join(out.get("text", []))
                    if txt.strip():
                        for ln in txt.splitlines():
                            if any(k in ln.lower() for k in ("mean", "med", "cool", "warm", "lwp", "cdnc", "53.1", "80.5", "30.4", "43.8", "168", "time", "shape", "10.7", "8.7", "5.5", "8.9")):
                                print(f"  [C{ci} OUT] {ln.strip()[:140]}")

    # 1a, 1b, 1c: figure-4 & figures-A1-A2
    show_nb_hits("figure-4-mosaic-time-series.ipynb", ("f_ams", "0.65", "ebc_masked", "totoa", "rho_air", "ams_data_1h", "toa + oc", "toa+oc", "sum_wrf_aero_bins"))
    show_nb_hits("figures-A1-A2.ipynb", ("f_ams", "0.65", "ebc_masked", "totoa", "rho_air"))

    # 2: figure-1-domain-map.ipynb & cams2wrfchem.py
    show_nb_hits("figure-1-domain-map.ipynb", ("3600", "ts_dt", "wrffirechem", "wrfchem", "period"), check_stdout=True)
    cams_fn = find_one("cams2wrfchem.py")
    if cams_fn:
        print(f"\n=== {cams_fn} ===")
        for ln_no, ln in enumerate(z.read(cams_fn).decode("utf-8", "replace").splitlines(), 1):
            if any(k in ln for k in ("period", "ug m", "m-2 s-1", "m**-2", "day")):
                if ln_no in range(380, 420) or ln_no in range(720, 750) or "period" in ln:
                    print(f"  [L{ln_no}] {ln.strip()[:140]}")

    # 3: figure-6 & Morrison
    for sub in ("figure-6", "figure-A2", "figures-A1-A2"):
        fn = find_one(sub)
        if fn and fn.endswith(".ipynb"):
            show_nb_hits(sub, ("CLDFRA", "max(", "median", "mean", "bottom_top"), check_stdout=True)

    # 4: clean runscripts & namelists
    print("\n=== RUNSCRIPTS & NAMELISTS ===")
    for sub in ("jobscript_wrfchem_clean.sh", "jobscript_real_clean.sh", "namelist.input.YYYY.clean", "cesmbc_mozartmosaic4bin.inp", "extract-mosaic-cesm.ipynb"):
        fn = find_one(sub)
        if not fn:
            continue
        print(f"--- {fn} ---")
        txt = z.read(fn).decode("utf-8", "replace")
        if fn.endswith(".ipynb"):
            nb = json.loads(txt)
            for ci, cell in enumerate(nb["cells"]):
                for ln_no, ln in enumerate("".join(cell["source"]).splitlines(), 1):
                    if any(k in ln for k in ("pom_a4", "bc_a1", "pom_a1", "so4_a2", "so4_a3")):
                        print(f"  [C{ci} L{ln_no}] {ln.strip()[:140]}")
        else:
            for ln_no, ln in enumerate(txt.splitlines(), 1):
                if any(k in ln for k in ("NAMELIST", "aer_bc_opt", "gas_bc_opt", "have_bcs_chem", "grid_fdda", "e_we", "e_sn", "e_vert", "pom_a4", "bc_a1", "pom_a1", "so4_a2", "so4_a3")):
                    print(f"  [L{ln_no}] {ln.strip()[:140]}")

    # Arithmetic checks
    print("\n=== ARITHMETIC CHECKS ===")
    print(f"  24x emission bug: 96h*3600={96*3600} s vs 4*3600={4*3600} s => ratio={96/4:.1f}x ({100*(4/96-1):+.2f}%)")
    print(f"  eBC peak 16 Apr: 277.16*0.65={277.16*0.65:.2f} ng/m3; 15 Apr: 123.35*0.65={123.35*0.65:.2f} ng/m3")
    print(f"  eBC 16 Apr mean 133.09 vs 50: {133.09/50:.2f}x")
    print(f"  Linear bin-3 fraction 1/5={1/5:.4f} vs log-diam: (ln(1.0)-ln(0.625))/(ln(2.5)-ln(0.625))="
          f"{(math.log(1.0)-math.log(0.625))/(math.log(2.5)-math.log(0.625)):.4f}")
    print(f"  LWP mean (53.1->80.5): {100*(80.5/53.1-1):+.2f}%; median (43.8->30.4): {100*(30.4/43.8-1):+.2f}%")
    print(f"  Morrison forcing drop (-3.4->-1.0): {100*(1-1.0/3.4):.2f}% ({3.4/1.0:.2f}x) vs clean shift 10.29% ({(1-1/3.4)/0.1029:.2f}x)")
    # CESM mass fractions (if printed above, also check sums 4993/10000 and 2377/10000)
    print(f"  CESM drops: 1 - 4993/10000 = {100*(1-4993/10000):.2f}%; 1 - 2377/10000 = {100*(1-2377/10000):.2f}%")

    # XML checks
    print("\n=== PRIMARY XML CHECKS ===")
    xml = open(os.path.join(dd, "acp-26-16309-2026.xml"), encoding="utf-8", errors="replace").read()
    for pat in ("-3.4", "0.65", "CAMS", "liquid water content", "100", "spectral nudging"):
        hits = len(re.findall(re.escape(pat), xml, re.I))
        print(f"  XML '{pat}': {hits} hits")
    # Print context for "-3.4" and "liquid water content"
    for pat in ("-3.4", "liquid water content"):
        m = re.search(re.escape(pat), xml, re.I)
        if m:
            s = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", xml[max(0,m.start()-90):m.end()+120]))
            print(f"  CTX '{pat}': {s[:220]}")


if __name__ == "__main__":
    main()
