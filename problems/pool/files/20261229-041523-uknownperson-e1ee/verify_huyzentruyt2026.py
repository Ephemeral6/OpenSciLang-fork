"""Independent read-only verification of legacy-2091fb45ea1e:
Huyzentruyt et al. (2026), Biogeosciences 23, 851-865
(DOI: 10.5194/bg-23-851-2026) and Zenodo 10.5281/zenodo.15470320.

Pure Python stdlib only. Parses XLSX XML directly via zipfile + xml.etree.ElementTree
and parses Copernicus JATS XML. Never executes author formulas/code.
"""
import hashlib
import math
import os
import re
import sys
import xml.etree.ElementTree as ET
import zipfile


def xlsx_read_sheets(path):
    ns = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    zf = zipfile.ZipFile(path, "r")
    sst = []
    if "xl/sharedStrings.xml" in zf.namelist():
        root = ET.fromstring(zf.read("xl/sharedStrings.xml"))
        for si in root.findall("m:si", ns):
            sst.append("".join(t.text or "" for t in si.iter("{http://schemas.openxmlformats.org/spreadsheetml/2006/main}t")))
    wb = ET.fromstring(zf.read("xl/workbook.xml"))
    rels = ET.fromstring(zf.read("xl/_rels/workbook.xml.rels"))
    rmap = {rel.attrib["Id"]: rel.attrib["Target"] for rel in rels}
    sheets = []
    for sh in wb.findall(".//m:sheet", ns):
        name = sh.attrib["name"]
        rid = sh.attrib["{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"]
        target = rmap[rid].lstrip("/")
        if not target.startswith("xl/"):
            target = "xl/" + target
        sroot = ET.fromstring(zf.read(target))
        rows = []
        for row in sroot.findall(".//m:sheetData/m:row", ns):
            rd = {}
            for c in row.findall("m:c", ns):
                ref = c.attrib["r"]
                col = "".join(ch for ch in ref if ch.isalpha())
                t = c.attrib.get("t", "")
                v_el = c.find("m:v", ns)
                if v_el is None or v_el.text is None:
                    continue
                val = v_el.text
                if t == "s":
                    val = sst[int(val)]
                elif t in ("str", "b"):
                    pass
                else:
                    try:
                        val = float(val)
                    except ValueError:
                        pass
                rd[col] = val
            if rd:
                rows.append((int(row.attrib["r"]), rd))
        sheets.append((name, rows))
    return sheets


def normal_two_sided_p(z):
    return math.erfc(abs(z) / math.sqrt(2.0))


def run(data_dir):
    print("=== 0. FILE SHA-256 ===")
    for fn in sorted(os.listdir(data_dir)):
        p = os.path.join(data_dir, fn)
        if os.path.isfile(p):
            print(f"  {fn}: {os.path.getsize(p)} bytes sha256={hashlib.sha256(open(p,'rb').read()).hexdigest()}")

    sheets = xlsx_read_sheets(os.path.join(data_dir, "data.xlsx"))
    # Sheet 1: Sediment (header row 3, data starts row 4)
    # A=Zone, B=Location, C=Replicate, D=Depth, E=Depth_avg, F=OC(%), G=BD(g/cm3), H=SAR(mm/y), I=OCD(g/cm3), J=OCAR(g/m2*y), K=d13C
    s1 = [rd for rn, rd in sheets[0][1] if rn >= 4 and isinstance(rd.get("F"), (int, float))]
    print(f"\n=== 1. SHEET 'Sediment': n={len(s1)} samples ===")
    by_site = {}
    by_core = {}
    eq2_ratios = []
    eq3_errs = []
    oc_pub = []
    oc_imp = []
    for rd in s1:
        zone = str(rd["A"]).strip()
        loc = str(rd["B"]).strip()
        rep = str(rd["C"]).strip()
        oc = float(rd["F"])
        bd = float(rd["G"])
        sar = float(rd["H"])
        ocd = float(rd["I"])
        ocar = float(rd["J"])
        eq2_ratios.append(((oc * bd) / 100.0) / ocd)
        eq3_errs.append(abs(ocar - ocd * sar * 1000.0))
        oc_pub.append(oc)
        oc_imp.append(100.0 * ocd / bd)
        by_site.setdefault((zone, loc), []).append((oc, bd, sar, ocd, ocar))
        by_core.setdefault((zone, loc, rep), []).append((oc, bd, sar, ocd, ocar))

    core_lens = [len(v) for v in by_core.values()]
    print(f"  Sites={len(by_site)}, Cores={len(by_core)}, slices/core=[{min(core_lens)}, {max(core_lens)}]")
    print(f"  Eq.(2) (OC*BD/100)/OCD: min={min(eq2_ratios):.4f}x, max={max(eq2_ratios):.4f}x, failures={sum(r>1.01 or r<0.99 for r in eq2_ratios)}/{len(s1)}")
    print(f"  Eq.(3) max |OCAR - OCD*SAR*1000| = {max(eq3_errs):.3e}")
    print(f"  Published OC: [{min(oc_pub):.2f}%, {max(oc_pub):.2f}%], >44.44%={sum(x>44.44 for x in oc_pub)}/{len(s1)}, >58%={sum(x>58.0 for x in oc_pub)}/{len(s1)}")
    print(f"  Implied OC=100*OCD/BD: [{min(oc_imp):.2f}%, {max(oc_imp):.2f}%], >44.44%={sum(x>44.44 for x in oc_imp)}/{len(s1)}")

    print("\n  Per-site stats (core means where relevant):")
    site_stats = {}
    for key in sorted(by_site):
        zone, loc = key
        rows = by_site[key]
        m_oc = sum(x[0] for x in rows) / len(rows)
        m_bd = sum(x[1] for x in rows) / len(rows)
        m_sar = sum(x[2] for x in rows) / len(rows)
        m_ocd = sum(x[3] for x in rows) / len(rows)
        m_ocar = sum(x[4] for x in rows) / len(rows)
        m_rat = sum(((x[0] * x[1]) / 100.0) / x[3] for x in rows) / len(rows)
        # 3-core SE of OCD and OCAR
        c_ocds = []
        c_ocars = []
        for ck, cv in by_core.items():
            if ck[:2] == key:
                c_ocds.append(sum(x[3] for x in cv) / len(cv))
                c_ocars.append(sum(x[4] for x in cv) / len(cv))
        n_c = len(c_ocds)
        mc_ocd = sum(c_ocds) / n_c
        sd_ocd = math.sqrt(sum((v - mc_ocd) ** 2 for v in c_ocds) / (n_c - 1)) if n_c > 1 else 0.0
        se_ocd = sd_ocd / math.sqrt(n_c)
        mc_ocar = sum(c_ocars) / n_c
        site_stats[key] = (m_oc, m_bd, m_sar, mc_ocd, se_ocd, mc_ocar, m_rat)
        print(f"    {zone:24s} | {loc:20s} | n={len(rows):2d} | BD={m_bd:.4f} | OC={m_oc:.2f}% | OCD={mc_ocd:.5f} (SE={se_ocd:.5f}) | SAR={m_sar:.4f} | OCAR={mc_ocar:.2f} | Eq2={m_rat:.3f}x")

    # Morris (2016) BD comparison: BD = 1 / (LOI/0.085 + (1-LOI)/1.99) where LOI = OC/58 (or Van Bemmelen 1.724*OC/100)
    def morris_bd(oc_pct):
        loi = min(1.0, (oc_pct * 1.724) / 100.0)
        return 1.0 / (loi / 0.085 + (1.0 - loi) / 1.99)

    levee_rows = [rd for rd in s1 if "levee" in str(rd["B"]).lower()]
    if levee_rows:
        rmse_pub = math.sqrt(sum((float(r["G"]) - morris_bd(float(r["F"]))) ** 2 for r in levee_rows) / len(levee_rows))
        rmse_imp = math.sqrt(sum((float(r["G"]) - morris_bd(100.0 * float(r["I"]) / float(r["G"]))) ** 2 for r in levee_rows) / len(levee_rows))
        print(f"\n  Morris (2016) levee BD RMSE (n={len(levee_rows)}): published OC={rmse_pub:.4f} vs implied OC={rmse_imp:.4f} g cm^-3")

    # Check Sheet 4 SARs and SDs
    print("\n=== 2. SHEET 'Accretion rates' (n=1/site) ===")
    sar_map = {}
    for rn, rd in sheets[3][1]:
        if rn >= 4 and isinstance(rd.get("C"), (int, float)):
            z = str(rd["A"]).strip()
            l = str(rd["B"]).strip()
            s = float(rd["C"])
            sd = float(rd["D"])
            sar_map[(z, l)] = (s, sd)
            print(f"  {z:24s} | {l:20s} | SAR={s:.4f} mm/y | SD={sd:.4f} ({sd/s*100:.1f}%)")

    # Check Levee SAR mean vs printed 10.88
    lev_sars = [v[0] for (z, l), v in sar_map.items() if "levee" in l.lower()]
    print(f"  Levee SARs: {lev_sars}, mean={sum(lev_sars)/len(lev_sars):.3f} vs printed 10.88 ({(10.88/(sum(lev_sars)/len(lev_sars))-1)*100:+.1f}%)")

    # Levee vs basin OCAR ratio
    lev_ocars = [site_stats[k][5] for k in site_stats if "levee" in k[1].lower()]
    bas_ocars = [site_stats[k][5] for k in site_stats if "levee" not in k[1].lower()]
    print(f"  Overall Levee mean OCAR={sum(lev_ocars)/len(lev_ocars):.2f}, Basin mean OCAR={sum(bas_ocars)/len(bas_ocars):.2f}, ratio={(sum(lev_ocars)/len(lev_ocars))/(sum(bas_ocars)/len(bas_ocars)):.2f}x")
    for z in ["Least degraded", "Intermediately degraded", "Most degraded"]:
        lk = (z, "Levee")
        bks = [k for k in site_stats if k[0] == z and k[1] != "Levee"]
        for bk in bks:
            print(f"    Within-zone {z:24s}: Levee/{bk[1]} = {site_stats[lk][5]/site_stats[bk][5]:.2f}x")

    # Propagate single-core SAR uncertainty (SD) + 3-core OCD SE into OCAR = OCD * SAR * 1000
    print("\n=== 3. SINGLE-CORE SAR + 3-CORE OCD ERROR PROPAGATION ===")
    def ocar_with_se(key):
        m_oc, m_bd, m_sar, mc_ocd, se_ocd, mc_ocar, _ = site_stats[key]
        s, sd_s = sar_map[key]
        mean = mc_ocd * s * 1000.0
        se = mean * math.sqrt((se_ocd / mc_ocd) ** 2 + (sd_s / s) ** 2)
        return mean, se

    pairs = [
        (("Intermediately degraded", "Levee"), ("Least degraded", "Levee"), "Interm-Least Levee"),
        (("Most degraded", "Levee"), ("Least degraded", "Levee"), "Most-Least Levee"),
        (("Most degraded", "Basin Schoenoplectus"), ("Least degraded", "Basin Schoenoplectus"), "Most-Least Basin Schoenoplectus"),
    ]
    for k1, k2, lbl in pairs:
        m1, se1 = ocar_with_se(k1)
        m2, se2 = ocar_with_se(k2)
        diff = m1 - m2
        se_d = math.sqrt(se1 ** 2 + se2 ** 2)
        z = diff / se_d
        p = normal_two_sided_p(z)
        print(f"  {lbl:34s}: diff={diff:+.1f}, SE={se_d:.1f}, z={z:.2f}, p={p:.4f}")

    # Check XML lambda & exact SAR = |b| * lambda * 10 with lambda = ln(2)/22.26 vs printed 0.03101
    lam_2226 = math.log(2.0) / 22.26
    lam_print = 0.03101
    print(f"\n=== 4. SUPPLEMENT FIGS. S3A-S3C INVERTED REGRESSION & DECAY CONSTANT CHECK ===")
    print(f"  ln(2)/22.26 = {lam_2226:.6f} yr^-1 vs printed {lam_print:.6f} yr^-1")
    s3_regs = [
        (("Most degraded", "Levee"), -45.443, 0.9166),
        (("Most degraded", "Basin Schoenoplectus"), -16.447, 0.9518),
        (("Intermediately degraded", "Levee"), -44.677, 0.6294),
        (("Intermediately degraded", "Basin Schoenoplectus"), -8.2318, 0.927),
        (("Intermediately degraded", "Basin Spartina"), -9.9925, 0.9319),
        (("Least degraded", "Levee"), -37.391, 0.9049),
        (("Least degraded", "Basin Schoenoplectus"), -12.248, 0.8773),
        (("Least degraded", "Basin Spartina"), -12.857, 0.9491),
    ]
    for key, b, r2 in s3_regs:
        s_zen, _ = sar_map[key]
        s_2226 = abs(b) * lam_2226 * 10.0
        s_prnt = abs(b) * lam_print * 10.0
        s_std = s_zen / r2
        print(f"  {key[0][:6]:6s} {key[1]:20s}: b={b:8.4f}, R2={r2:.4f} | Zen={s_zen:7.4f} | 22.26={s_2226:7.4f} | prnt={s_prnt:7.4f} | S_std={s_std:7.4f} (+{(1/r2-1)*100:.1f}%)")

    # Zone-mean BD check (Sec 3.1)
    print("\n=== 5. LOC-TYPE MEAN BD ===")
    for loc_kw in ["Levee", "Basin Schoenoplectus", "Basin Spartina"]:
        vals = [float(r["G"]) for r in s1 if loc_kw.lower() in str(r["B"]).lower()]
        print(f"  {loc_kw:22s}: n={len(vals):3d}, mean BD={sum(vals)/len(vals):.4f} g cm^-3")

    # Check BG XML text passages
    print("\n=== 6. BG 2026 XML CHECKS ===")
    xml = open(os.path.join(data_dir, "bg-23-851-2026.xml"), encoding="utf-8").read()
    plain = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", xml))
    for kw in ["four times faster", "10.88", "0.03101", "4.06 mm", "up to four", "OCD", "OCAR"]:
        i = plain.find(kw)
        if i >= 0:
            print(f"  XML[{kw}]: ...{plain[max(0,i-35):i+110]}...")


if __name__ == "__main__":
    run(sys.argv[1] if len(sys.argv) > 1 else ".")
