import base64, hashlib, json, math, re, time, urllib.request

t0 = time.perf_counter()
hc = {"User-Agent": "Mozilla/5.0 (OpenSciLang verifier)"}
hg = {"User-Agent": "Mozilla/5.0 (OpenSciLang verifier)", "Accept": "application/vnd.github+json"}

print("== 1. Crossref, Copernicus GMD 17, 7083-7103 XML & PyEt v1.3.1 GitHub API ==")
cr = json.loads(urllib.request.urlopen(urllib.request.Request("https://api.crossref.org/works/10.5194/gmd-17-7083-2024", headers=hc), timeout=25).read())["message"]
print(f"  Crossref Vol {cr.get('volume')} pp. {cr.get('page')} | update-to={cr.get('update-to')} | updated-by={cr.get('updated-by')}")
xb = urllib.request.urlopen(urllib.request.Request("https://gmd.copernicus.org/articles/17/7083/2024/gmd-17-7083-2024.xml", headers=hc), timeout=25).read()
print(f"  GMD XML: {len(xb)} B | SHA-256: {hashlib.sha256(xb).hexdigest()}")

def gh_file(path):
    u = f"https://api.github.com/repos/pyet-org/pyet/contents/{path}?ref=v1.3.1"
    j = json.loads(urllib.request.urlopen(urllib.request.Request(u, headers=hg), timeout=25).read())
    raw = base64.b64decode(j["content"])
    print(f"  {path}@v1.3.1: {len(raw)} B | SHA-256: {hashlib.sha256(raw).hexdigest()}")
    return raw.decode("utf-8", "ignore")

comb = gh_file("pyet/combination.py")
clines = comb.splitlines()
assert "exp((j - 243) / 80) ** 2" in clines[911]
assert "num1 = dlt * (rn - g) / den / lambd" in clines[174]
assert "num2 = gamma * (es - ea) * fu / den" in clines[175]
assert "aw=2.6" in comb and "bw=0.536" in comb
print("  Verified exact CE1 (L909-918), CE2 Penman (L174-176) & Thom-Oliver (aw=2.6, bw=0.536) lines.")

# Check jensen_haise in pyet/temperature.py
temp_py = gh_file("pyet/temperature.py")
m_jh = re.search(r"def jensen_haise\(.*?\n(?=def |\Z)", temp_py, re.S)
print(f"  jensen_haise found in temperature.py: {bool(m_jh)}")

print("\n== 2. CE1: Kimberly-Penman (Dec 31 & Calm Wind Witnesses) ==")
def psyc(z=0.0):
    P = 101.3 * ((293.0 - 0.0065 * z) / 293.0) ** 5.26
    return 0.000665 * P

def dlt_sat(T):
    es = 0.6108 * math.exp(17.27 * T / (T + 237.3))
    return 4098.0 * es / (T + 237.3) ** 2

def lam_hv(T):
    return 2.501 - 0.002361 * T

# Dec 31: j=365, T=10 C, Rn=2, G=0, u2=3, VPD=0.5, z=0
j, T, Rn, G, u2, vpd, z = 365, 10.0, 2.0, 0.0, 3.0, 0.5, 0.0
dlt, gam, lam = dlt_sat(T), psyc(z), lam_hv(T)
exp_code = math.exp((j - 243) / 80.0) ** 2
exp_eqb8 = math.exp(-(((j - 243) / 80.0) ** 2))
w_code = u2 * (0.4 + 0.14 * math.exp(-(((j - 173) / 58.0) ** 2)) + (0.605 + 0.345 * exp_code))
w_eqb8 = u2 * (0.4 + 0.14 * math.exp(-(((j - 173) / 58.0) ** 2))) + (0.605 + 0.345 * exp_eqb8)
aw_w = 0.4 + 1.4 * math.exp(-(((j - 173) / 58.0) ** 2))
bw_w = 0.605 + 0.345 * math.exp(-(((j - 243) / 80.0) ** 2))
w_wright = aw_w + bw_w * u2
den = lam * (dlt + gam)
pet_code = (dlt * (Rn - G) + gam * vpd * w_code) / den
pet_eqb8 = (dlt * (Rn - G) + gam * vpd * w_eqb8) / den
pet_wright = (dlt * (Rn - G) + 6.43 * gam * vpd * w_wright) / den
print(f"  Dec 31: exp_code={exp_code:.4f} vs exp_EqB8={exp_eqb8:.6f} ({exp_code/exp_eqb8:.2f}x)")
print(f"          w_code={w_code:.4f} vs w_EqB8={w_eqb8:.4f} ({w_code/w_eqb8:.2f}x)")
print(f"          PET code={pet_code:.4f}, EqB8={pet_eqb8:.4f} ({pet_code/pet_eqb8:.2f}x), Wright={pet_wright:.4f} mm/d")

# Calm wind: j=173, u2=0, T=20, Rn=0, VPD=1.0
j, T, Rn, u2, vpd = 173, 20.0, 0.0, 0.0, 1.0
dlt, gam, lam = dlt_sat(T), psyc(0.0), lam_hv(T)
den = lam * (dlt + gam)
w_c = 0.0
w_b8 = 0.605 + 0.345 * math.exp(-(((j - 243) / 80.0) ** 2))
w_wr = 0.4 + 1.4 * math.exp(-(((j - 173) / 58.0) ** 2))
print(f"  Calm (j=173, u2=0): code=0.0000, EqB8={gam*vpd*w_b8/den:.4f}, Wright={6.43*gam*vpd*w_wr/den:.4f} mm/d")

print("\n== 3. CE2: Penman (Eq. B6 vs combination.py:175-176) ==")
T, Rn, G, u2, vpd = 20.0, 15.0, 0.0, 2.0, 1.0
dlt, gam, lam = dlt_sat(T), psyc(0.0), lam_hv(T)
den = dlt + gam
rad_term = dlt * (Rn - G) / den / lam
for label, aw, bw in [("default (1, 0.537)", 1.0, 0.537), ("Penman48 (2.626, 1.381)", 2.626, 1.381)]:
    fu = aw + bw * u2
    aero_code = gam * vpd * fu / den
    aero_b6 = aero_code / lam
    print(f"  {label}: aero_code={aero_code:.4f} vs EqB6={aero_b6:.4f} ({aero_code/aero_b6:.5f}x==lam={lam:.5f}), PET code={rad_term+aero_code:.4f} vs EqB6={rad_term+aero_b6:.4f}")
print(f"  aw+bw*2 ratio (Penman48/default) = {(2.626+1.381*2)/(1.0+0.537*2):.4f} (exact 5388/2074={5388/2074:.4f})")

print("\n== 4. CE5: NSE vs r^2 & Reversed-Argument KGE Theorem ==")
y = [1.0, 2.0, 3.0, 4.0, 5.0]
yh = [1.5 * v for v in y]
ym = sum(y) / len(y)
nse = 1.0 - sum((a - b)**2 for a, b in zip(y, yh)) / sum((a - ym)**2 for a in y)
# Pearson r^2 == 1.0 for exact positive linear scaling
alpha = 1.5
beta = 1.5
kge_ok = 1.0 - math.sqrt((1.0 - 1.0)**2 + (alpha - 1.0)**2 + (beta - 1.0)**2)
kge_rev = 1.0 - math.sqrt((1.0 - 1.0)**2 + (1.0/alpha - 1.0)**2 + (1.0/beta - 1.0)**2)
print(f"  yhat=1.5*y: r^2=1.0000 vs Eq.B26 NSE={nse:.4f}")
print(f"  KGE(obs,sim)={kge_ok:.6f} vs reversed KGE(sim,obs)={kge_rev:.6f} (inflation={kge_rev-kge_ok:+.6f})")

# Check GMD XML Eq. B26 string & SpotPy mention
xml_txt = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", xb.decode("utf-8", "ignore")))
print(f"  XML mentions 'spotpy': {'spotpy' in xml_txt.lower()} | 'Nash' or 'R 2 = 1': {('1 - ∑' in xml_txt) or ('R 2 = 1 -' in xml_txt)}")

print(f"\nTotal elapsed: {time.perf_counter()-t0:.2f}s")
