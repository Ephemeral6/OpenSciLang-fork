import datetime, hashlib, io, json, math, re, time, urllib.request, xml.etree.ElementTree as ET, zipfile
from fractions import Fraction as F

t0 = time.perf_counter()
h = {"User-Agent": "Mozilla/5.0 (OpenSciLang research verifier)"}

def fetch(url):
    return urllib.request.urlopen(urllib.request.Request(url, headers=h), timeout=25).read()

print("== 1. Crossref & Copernicus XML (10.5194/essd-18-333-2026) ==")
cr = json.loads(fetch("https://api.crossref.org/works/10.5194/essd-18-333-2026"))["message"]
print(f"  Title: {cr.get('title')}")
print(f"  Journal: {cr.get('container-title')} | Vol {cr.get('volume')} pp. {cr.get('page')}")
print(f"  update-to: {cr.get('update-to')} | updated-by: {cr.get('updated-by')}")

xml_bytes = fetch("https://essd.copernicus.org/articles/18/333/2026/essd-18-333-2026.xml")
print(f"  XML bytes: {len(xml_bytes)} | SHA-256: {hashlib.sha256(xml_bytes).hexdigest()}")
xml = xml_bytes.decode("utf-8", "ignore")
xml_plain = re.sub(r"<[^>]+>", " ", xml)
xml_plain = re.sub(r"\s+", " ", xml_plain)
for label, pat in [
    ("cold min 00:00", r"00:00.{0,80}02:59.{0,40}"),
    ("Table 1 Nov 16", r"2021/11/16.{0,60}"),
    ("Table 1 Dec 05", r"2021/12/05.{0,60}"),
    ("Sect 4.1 1959 and 2025", r"between 1959 and 2025.{0,50}"),
    ("Sect 4.1 1958-2024", r"1958.{1,5}2024.{0,60}"),
    ("Sect 6 0.015-0.022", r"0\.015.{1,5}0\.022.{0,40}"),
    ("mid-vs-end pier bias", r"0\.05.{0,60}0\.11.{0,40}"),
]:
    m = re.search(pat, xml_plain, re.S)
    print(f"  XML[{label}]: {m.group(0)[:140] if m else 'NOT FOUND'}")

print("\n== 2. Exact rational boxcar variance theorem & Eqs. (1)-(2) ==")
w = {}
for k in range(48):
    for j in range(-24, 25):
        m = k + j
        w[m] = w.get(m, F(0)) + F(1, 48 * 49)
assert sum(w.values()) == 1 and len(w) == 96
sum_w2 = sum(v * v for v in w.values())
assert sum_w2 == F(2 * 48 + 1, 3 * 48 * 49) == F(97, 7056)
var_ratio = sum_w2 / F(1, 48 * 49)
sigma_i = F(2, 1000) + 12 * F(2, 10000)
sig_c = float(sigma_i) / math.sqrt(49)
sig_t_eq2 = sig_c / math.sqrt(48)
sig_t_iid = float(sigma_i) * math.sqrt(float(sum_w2))
print(f"  support={len(w)}, sum(w^2)={sum_w2}, N_eff={float(1/sum_w2):.2f}, var_ratio={var_ratio}={float(var_ratio):.3f}x, std_ratio={math.sqrt(float(var_ratio)):.5f}x")
print(f"  sigma_i={float(sigma_i):.4f}, Eq.(1)={sig_c:.7f}, Eq.(2)={sig_t_eq2:.7f} (<0.0001), sigma_t_iid={sig_t_iid:.7f}")
print(f"  sys_ratio={float(sigma_i)/sig_t_eq2:.2f}x, pier_bias_0.05={0.05/sig_t_eq2:.1f}x, pier_rmse_0.11={0.11/sig_t_eq2:.1f}x")
print(f"  Seg1 0.1/sqrt(2)={0.1/math.sqrt(2):.5f}; Seg2 implied_added={math.sqrt(0.1004**2-0.1**2):.5f} vs quant={0.1/math.sqrt(12):.5f} (min={math.hypot(0.1,0.1/math.sqrt(12)):.4f})")

print("\n== 3. Table 1 calendar bounds (all 18 rows) ==")
t1 = [
    ("1960/05/31", "1960/07/15", 45.0, 1.0), ("1994/03/31", "1994/05/01", 30.0, 1.0),
    ("2004/03/31", "2004/05/01", 30.0, 1.0), ("2006/09/30", "2006/11/01", 31.0, 1.0),
    ("2007/06/30", "2008/11/16", 505.0, 1.0), ("2011/08/16", "2011/08/18", 2.0, 1.0),
    ("2021/11/16", "2021/11/16", 1.5, 0.1), ("2021/11/25", "2021/11/27", 2.0, 1.0),
    ("2021/12/05", "2021/12/12", 5.2, 0.1), ("2021/12/24", "2021/12/25", 1.2, 0.1),
    ("2022/01/03", "2022/01/04", 1.3, 0.1), ("2022/01/06", "2022/01/12", 5.3, 0.1),
    ("2022/01/28", "2022/02/02", 4.5, 0.1), ("2022/02/03", "2022/02/10", 6.9, 0.1),
    ("2022/02/15", "2022/02/17", 1.1, 0.1), ("2022/02/19", "2022/03/01", 11.0, 1.0),
    ("2022/03/03", "2022/03/05", 2.1, 0.1), ("2022/03/08", "2022/03/15", 7.5, 0.1),
]
for s1, s2, rep, ulp in t1:
    d1 = datetime.date(*map(int, s1.split("/")))
    d2 = datetime.date(*map(int, s2.split("/")))
    D = (d2 - d1).days
    lo, hi = max(0.0, D - 1.0), D + 1.0
    if rep + 0.5 * ulp <= lo or rep - 0.5 * ulp >= hi:
        print(f"  IMPOSSIBLE: {s1}--{s2} rep={rep} d (D={D}, allowed open ({lo:.1f}, {hi:.1f}))")
    elif not (lo < rep < hi):
        print(f"  BOUNDARY:   {s1}--{s2} rep={rep} d (D={D}, allowed open ({lo:.1f}, {hi:.1f}))")
print(f"  2022 Jan-Mar total = {sum(r[2] for r in t1 if r[0].startswith('2022/')):.1f} d")

print("\n== 4. Supplement TableS1 XLSX check (via stdlib zipfile/ElementTree) ==")
supp_url = "https://essd.copernicus.org/articles/18/333/2026/essd-18-333-2026-supplement.zip"
try:
    sb = fetch(supp_url)
    print(f"  Supp ZIP: {len(sb)} B | SHA-256: {hashlib.sha256(sb).hexdigest()}")
    with zipfile.ZipFile(io.BytesIO(sb)) as zf:
        print("  Inner files:", zf.namelist())
        xlsx_name = [n for n in zf.namelist() if n.endswith(".xlsx")][0]
        with zipfile.ZipFile(io.BytesIO(zf.read(xlsx_name))) as xz:
            ns = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
            sst = []
            if "xl/sharedStrings.xml" in xz.namelist():
                sroot = ET.fromstring(xz.read("xl/sharedStrings.xml"))
                for si in sroot.findall("m:si", ns):
                    sst.append("".join(t.text or "" for t in si.findall(".//m:t", ns)))
            s_xml = xz.read("xl/worksheets/sheet1.xml").decode("utf-8", "ignore")
            root = ET.fromstring(s_xml)
            def col_idx(ref):
                col = "".join(ch for ch in ref if ch.isalpha())
                idx = 0
                for ch in col:
                    idx = idx * 26 + (ord(ch.upper()) - 64)
                return idx - 1
            rows = []
            for row in root.findall(".//m:sheetData/m:row", ns):
                rmap = {}
                for c in row.findall("m:c", ns):
                    ref = c.attrib.get("r", "")
                    t = c.attrib.get("t", "")
                    v = c.find("m:v", ns)
                    if v is None or v.text is None:
                        continue
                    val = sst[int(v.text)] if t == "s" else v.text
                    if ref:
                        rmap[col_idx(ref)] = val
                if rmap:
                    mx = max(rmap)
                    rows.append([rmap.get(i, "") for i in range(mx + 1)])
            print(f"  Parsed {len(rows)} non-empty rows from {xlsx_name}")
            print(f"  Caption: {rows[0][0][:120]}")
            print(f"  Header:  {rows[1]}")
            data_rows = []
            for r in rows[2:]:
                if len(r) >= 14:
                    try:
                        hr = round(float(r[1]) * 24)
                        vals = [float(x) for x in r[2:14]]
                        data_rows.append((f"{hr:02d}:00", vals))
                    except ValueError:
                        pass
            print(f"  Data rows: {len(data_rows)}")
            if len(data_rows) == 24:
                feb = [vals[1] for _, vals in data_rows]
                fmin = min(feb)
                fmin_h = data_rows[feb.index(fmin)][0]
                print(f"  Feb min = {fmin:+.6f} at {fmin_h} (02:00={feb[2]:+.6f})")
                means = [sum(vals[m] for _, vals in data_rows) / 24.0 for m in range(12)]
                print(f"  24h monthly means range: [{min(means):+.6f}, {max(means):+.6f}]")
                print(f"  Jun h00/07/15/23 = ({data_rows[0][1][5]:+.6f}, {data_rows[7][1][5]:+.6f}, {data_rows[15][1][5]:+.6f}, {data_rows[23][1][5]:+.6f})")
                print(f"  Jul 15/16 = ({data_rows[15][1][6]:+.6f}, {data_rows[16][1][6]:+.6f}) | Nov 15/16 = ({data_rows[15][1][10]:+.6f}, {data_rows[16][1][10]:+.6f}) | May 15/16 = ({data_rows[15][1][4]:+.6f}, {data_rows[16][1][4]:+.6f})")
                for m in range(12):
                    col = [vals[m] for _, vals in data_rows]
                    lo, hi = min(col), max(col)
                    loh, hih = data_rows[col.index(lo)][0], data_rows[col.index(hi)][0]
                    print(f"    {rows[1][m+2]}: min={lo:+.6f}@{loh}, max={hi:+.6f}@{hih}")
except Exception as e:
    print(f"  Supp fetch: ERR {e}")

print(f"\nTotal elapsed: {time.perf_counter()-t0:.2f}s")
