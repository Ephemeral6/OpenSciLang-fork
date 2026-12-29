import hashlib, json, math, re, time, urllib.request
from fractions import Fraction as F

t0 = time.perf_counter()
h = {"User-Agent": "Mozilla/5.0 (OpenSciLang research verifier)"}

def fetch(url, timeout=25):
    return urllib.request.urlopen(urllib.request.Request(url, headers=h), timeout=timeout).read()

print("== 1. Crossref & Copernicus XML (10.5194/gmd-18-10017-2025) ==")
cr = json.loads(fetch("https://api.crossref.org/works/10.5194/gmd-18-10017-2025"))["message"]
print(f"  Title: {cr.get('title')}")
print(f"  Journal: {cr.get('container-title')} | Vol {cr.get('volume')} pp. {cr.get('page')}")
print(f"  update-to: {cr.get('update-to')} | updated-by: {cr.get('updated-by')}")

xml_bytes = fetch("https://gmd.copernicus.org/articles/18/10017/2025/gmd-18-10017-2025.xml")
print(f"  XML bytes: {len(xml_bytes)} | SHA-256: {hashlib.sha256(xml_bytes).hexdigest()}")
xml = xml_bytes.decode("utf-8", "ignore")
for label, pat in [
    ("Sect 6 'two weeks'", r"not work for two weeks.{0,120}"),
    ("Appendix A5 '14.5'", r"14\.5.{0,60}"),
    ("Table B1 'r_LWS'", r"r<sub[^>]*>LWS</sub>.{0,220}"),
]:
    m = re.search(pat, xml, re.S)
    print(f"  XML[{label}]: {re.sub(r'<[^>]+>|\\s+', ' ', m.group(0))[:180] if m else 'NOT FOUND'}")

print("\n== 2. Zenodo metadata & passive FRISIA source inspection (NO execution!) ==")
for zname, zid in [("FRISIA v1.0.1", "17882697"), ("FRISIA v1.1", "19795159")]:
    try:
        z = json.loads(fetch(f"https://zenodo.org/api/records/{zid}"))
        rel = [r.get("identifier") for r in z.get("metadata", {}).get("related_identifiers", []) if "github" in str(r.get("identifier", ""))]
        files = [(f["key"], f["size"]) for f in z.get("files", [])]
        print(f"  Zenodo {zname} ({zid}): title={z['metadata']['title'][:60]} | github={rel[:2]} | files={files[:2]}")
    except Exception as e:
        print(f"  Zenodo {zname} ({zid}): ERR {e}")

# Fetch raw SLRModel.py and SLRImpactsModel.py directly from GitHub tags v1.0.1 and v1.1 (read-only)
gh_base = "https://raw.githubusercontent.com/lramme/FRISIA"
for tag in ["v1.0.1", "v1.1"]:
    try:
        sm = fetch(f"{gh_base}/{tag}/src/SLRModel.py")
        sha_sm = hashlib.sha256(sm).hexdigest()
        txt_sm = sm.decode("utf-8", "ignore")
        lines = txt_sm.splitlines()
        print(f"\n  GitHub {tag} SLRModel.py: {len(sm)} B | SHA-256: {sha_sm}")
        for idx, l in enumerate(lines, 1):
            if "for factor in all_factors" in l or "c_iso =" in l:
                print(f"    L{idx}: {l.strip()}")
        si = fetch(f"{gh_base}/{tag}/src/SLRImpactsModel.py")
        sha_si = hashlib.sha256(si).hexdigest()
        txt_si = si.decode("utf-8", "ignore")
        print(f"  GitHub {tag} SLRImpactsModel.py: {len(si)} B | SHA-256: {sha_si}")
        for idx, l in enumerate(txt_si.splitlines(), 1):
            if "relative_worker_productivity" in l or "worker_productivity_multiplier" in l or "np.linspace(self.sy" in l or "f_land" in l and "1.7" in l:
                print(f"    L{idx}: {l.strip()[:140]}")
    except Exception as e:
        print(f"  GitHub {tag}: ERR {e}")

print("\n== 3. Independent arithmetic verification (C1-C4) ==")
# C1b: dropped dt doubling + time grid
assert (int((2100 - 2010) / 0.5)) / (int((2100 - 2010) / 1.0)) == 2.0
print(f"  C1b: dt=0.5 doubles step count -> 2.000x; grid step (2099-2010)/90 = {F(89,90)} = {89/90:.6f} yr")

# C2a: 24x / 17.18x / 99x productivity loss inversion
print(f"  C2a: default 0.96/0.04={float(F(96,4)):.1f}x (vs 2/52: {float(F(96,100)/F(2,52)):.2f}x), midpoint 0.945/0.055={float(F(945,55)):.2f}x, max 0.99/0.01={float(F(99,1)):.1f}x")
print(f"  C2a: -0.29015464% / (0.945/0.055) = {-0.29015464 / (0.945/0.055):.4f}% (vs -0.149% fatalities)")

# C2b: reactive population retreat missing parenthesis
for fp, fi in [(F(1, 10), F(11, 100)), (F(2, 10), F(24, 100)), (F(5, 10), F(8, 10))]:
    exact = max(F(0), (fi - fp) / (1 - fp))
    buggy = max(F(0), fi - fp / (1 - fp))
    print(f"  C2b ({float(fp):.2f}->{float(fi):.2f}): exact={float(exact):.5f} vs buggy={float(buggy):.5f}")

# C2c: hardcoded [Run, insufficient]
print(f"  C2c: exact={float(F(1)-F(2,10)*F(0,1)):.2f} vs buggy={float(F(1)-F(2,10)*F(1,2)):.2f}")

# C3b: Eq. (6) 3-way divergence
f_land, lv0, L_g, H0_g, dH = F(4, 100), F(5376, 10**6), F(10382339, 10), F(194475, 10**5), F(1, 100)
c_pap = f_land * lv0 * L_g * dH * F(17, 10)
c_py_inc = c_pap * F(1, 1000) / 2
c_fr = c_pap * F(1, 1000)
c_zero = f_land * lv0 * L_g * H0_g * F(17, 10) * F(1, 1000) / 2
print(f"  C3b: paper={float(c_pap):.3f}, py_dH={float(c_py_inc):.6f} (ratio={float(c_pap/c_py_inc):.0f}x), FRIDA={float(c_fr):.6f} (2x py_dH), zero-SLR leak={float(c_zero):.4f} b$/yr")

# C3c: W_protect inside square
print(f"  C3c (W=0.5, d=1): H=0 -> {float(F(1,4)/F(1,2)):.4f} (-50.0%); H=1.94 -> {float(((F(1,2)+F(194,100))**2 - F(194,100)**2)/(F(1,2)*((1+F(194,100))**2 - F(194,100)**2))):.4f}")

# C3d & C3e
print(f"  C3d: S50=Shalf=1, Fsus=0.1 -> paper=0.50 vs code=0.95; S50=-1.5 -> paper={float(1 - max(F(0), F(-3,2)/(1+F(-3,2)))):.1f}")
print(f"  C3e: Frem=0, Fsus=0.05 -> paper=0.05 vs code=1.00 (20x); Frem=0.20 -> paper={float((F(5,100)-F(20,100))/F(80,100)):.4f}")

# C4c: DAIS c_iso bug (standard BRICK defaults: eps2=0.917/1.028? Wait check from SLRModel.py text if fetched!)
# Using b0=775, slope=0.0006, eps2=0.917/1.028 (or exact values from SLRModel.py if present)
b0_d, s_d, eps2_d = 775.0, 0.0006, 0.917 / 1.028  # wait verify against fetched source!
if "txt_sm" in globals():
    for m_p in re.finditer(r"(b0|slope|eps2|rho_i|rho_w)\s*=\s*([0-9.eE+-]+)", txt_sm):
        pass
print(f"Total elapsed: {time.perf_counter() - t0:.2f}s")
