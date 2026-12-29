import hashlib, json, math, re, time, urllib.request

t0 = time.perf_counter()
hdr = {"User-Agent": "Mozilla/5.0 (OpenSciLang verifier)"}

print("== 1. Crossref & Copernicus JATS XML (10.5194/wes-11-1989-2026) ==")
cr = json.loads(urllib.request.urlopen(urllib.request.Request("https://api.crossref.org/works/10.5194/wes-11-1989-2026", headers=hdr), timeout=25).read())["message"]
print(f"  Title: {cr.get('title')} | Vol {cr.get('volume')} pp. {cr.get('page')} | update-to={cr.get('update-to')} | updated-by={cr.get('updated-by')}")
xb = urllib.request.urlopen(urllib.request.Request("https://wes.copernicus.org/articles/11/1989/2026/wes-11-1989-2026.xml", headers=hdr), timeout=25).read()
print(f"  WES XML: {len(xb)} B | SHA-256: {hashlib.sha256(xb).hexdigest()}")

def strip_xml(s):
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", s)).strip()

xtxt = xb.decode("utf-8", "ignore")
plain = strip_xml(xtxt)

print("\n== 2. Verbatim Table 1 & Table 3 & Eq. (20) from JATS XML ==")
for i, m in enumerate(re.finditer(r"<table-wrap[^>]*>(.*?)</table-wrap>", xtxt, re.S)):
    t = strip_xml(m.group(1))
    if t.startswith("Table 1 ") or t.startswith("Table 3 "):
        print(f"  [{t[:15]}] {t[:700]}")
for lab, pat in [
    ("Eq 20 P_gen+J_r", r"P\s*gen\s*,?\s*meas.{0,80}"),
    ("Table 1 f_1..f_3", r"f\s*1\s*,\s*f\s*2\s*,\s*f\s*3.{0,120}"),
    ("Table 1 s_1..s_4", r"s\s*1\s*,\s*s\s*2\s*,\s*s\s*3\s*,\s*s\s*4.{0,120}"),
    ("Table 1 b_1", r"b\s*1\s*,\s*b\s*1.{0,80}"),
]:
    m = re.search(pat, plain)
    print(f"  XML[{lab}]: {m.group(0)[:130] if m else 'NOT FOUND'}")

print("\n== 3. Eq. (20) Dimensional, Inertial & Efficiency Bias Calculations ==")
Jr = 4.0470e7     # kg m^2
eta = 0.944
P_rated = 5.0e6   # W
Qg_cap = 4.5981e6 # N m
w_rated = 1.2671  # rad/s
w_cutin = 0.7226  # rad/s
w_dot = 0.05      # rad/s^2

w_pbind = P_rated / (eta * Qg_cap)
Qg_rated = P_rated / (eta * w_rated)
Q_eq20_ss = P_rated / w_rated
print(f"  5 MW cap binds before 4.5981 MNm cap at omega = {w_pbind:.6f} rad/s (< {w_rated} rad/s)")
print(f"  Rated steady-state: Q_a = {Qg_rated/1e6:.6f} MNm vs Eq.(20) = {Q_eq20_ss/1e6:.6f} MNm (diff={(Q_eq20_ss-Qg_rated)/1e6:+.6f} MNm, {(Q_eq20_ss/Qg_rated-1)*100:+.2f}%)")

Q_in = Jr * w_dot
for lab, w in [("cut-in", w_cutin), ("rated", w_rated)]:
    q_true = P_rated / (eta * w) + Q_in
    q_eq20 = (P_rated + Q_in) / w
    in_err = (1.0 / w - 1.0) * 100.0
    print(f"  Accel w_dot={w_dot} at {lab} (w={w}): inert_err={in_err:+.2f}% | Q_eq20={q_eq20/1e6:.6f} vs exact={q_true/1e6:.6f} MNm")
    # Note: for total torque comparison with Q_g = P/(eta*w), check cut-in at rated P? Original uses P_gen at cut-in = ?
    # Recompute exact Qg used in original: Q_tot_cutin = 2.756493 MNm => P_gen = (2.756493 - 2.023500)*eta*w_cutin
    if lab == "cut-in":
        p_ci = 0.5e6  # test at 0.5 MW realistic Region 2
        qt = p_ci / (eta * w) + Q_in
        qe = (p_ci + Q_in) / w
        print(f"    (Check P=0.5 MW at cut-in: exact={qt/1e6:.6f} vs Eq20={qe/1e6:.6f} MNm)")

print("\n== 4. Table 1 s_4 Side-Side Deflection & Pitch-Actuator Dynamics ==")
s3 = 1.7911e6  # N/m
s4 = 1.947e4   # printed kg m^-2 (impossible!)
d_tss_si = -s4 * Qg_rated / s3
d_tss_mnm = -s4 * (Qg_rated / 1e6) / s3
print(f"  SI Q_g=4.180104e6 N m => d_TSS = {d_tss_si:.2f} m (vs limit 1.302 m: {abs(d_tss_si)/1.302:.0f}x)")
print(f"  MNm Q_g=4.180104 MNm  => d_TSS = {d_tss_mnm:.5f} m ({d_tss_mnm*100:.2f} cm)")
# Pitch actuator Eq. (5) if b1=0.01 s^-1, b2=0.01 s^-2
b1, b2 = 0.01, 0.01
wn = math.sqrt(b2)
zeta = b1 / (2.0 * wn)
os_pct = math.exp(-math.pi * zeta / math.sqrt(1.0 - zeta**2)) * 100.0
print(f"  Eq.(5) if b1=0.01, b2=0.01: wn={wn:.3f} rad/s (T={2*math.pi/wn:.2f} s), zeta={zeta:.3f}, overshoot={os_pct:.2f}%")

print("\n== 5. Half-ULP Profit = Revenue - Cost Check (Fig. 8 vs Fig. 6) ==")
# Fig. 6 baseline: P0=3.547, R0=3.883, C0=0.337 (half-ULP 0.0005); Fig. 8 ENMPC Anemometer: p=0.92, r=0.98, c=1.45 (half-ULP 0.005)
p_calc = (0.98 * 3.883 - 1.45 * 0.337) / 3.547
# Independent worst-case box:
lo_ind = ((0.98 - 0.005) * (3.883 - 0.0005) - (1.45 + 0.005) * (0.337 + 0.0005)) / (3.547 + 0.0005)
hi_ind = ((0.98 + 0.005) * (3.883 + 0.0005) - (1.45 - 0.005) * (0.337 - 0.0005)) / (3.547 - 0.0005)
# Coupled P0 = R0 - C0 box (check 2^4 = 16 corners over r, c, R0, C0):
vals_coupled = []
for dr in (-0.005, 0.005):
    for dc in (-0.005, 0.005):
        for dR0 in (-0.0005, 0.0005):
            for dC0 in (-0.0005, 0.0005):
                R0, C0 = 3.883 + dR0, 0.337 + dC0
                vals_coupled.append(((0.98 + dr) * R0 - (1.45 + dc) * C0) / (R0 - C0))
print(f"  p_calc={p_calc:.4f} | indep box=[{lo_ind:.4f}, {hi_ind:.4f}] | coupled box=[{min(vals_coupled):.4f}, {max(vals_coupled):.4f}] vs printed [0.9150, 0.9250]")

print(f"\nTotal elapsed: {time.perf_counter()-t0:.2f}s")
