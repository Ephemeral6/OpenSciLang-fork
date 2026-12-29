import itertools, json, time, urllib.request
from fractions import Fraction as F

t0 = time.perf_counter()
hdr = {"User-Agent": "Mozilla/5.0 (OpenSciLang verifier)"}

print("== 1. Crossref & Europe PMC Check (10.3390/en10070908) ==")
cr = json.loads(urllib.request.urlopen(urllib.request.Request("https://api.crossref.org/works/10.3390/en10070908", headers=hdr), timeout=20).read())["message"]
print(f"  Title: {cr.get('title')} | Vol {cr.get('volume')}({cr.get('issue')}), {cr.get('page')} | update-to={cr.get('update-to')} | updated-by={cr.get('updated-by')}")
epmc = json.loads(urllib.request.urlopen(urllib.request.Request("https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=DOI:10.3390/en10070908&format=json", headers=hdr), timeout=20).read())
print(f"  Europe PMC hits: {epmc.get('hitCount')}")
print("  NOTE: MDPI XML/PDF endpoints use JS-cookie challenge (seen on app11104411); not probed/bypassed. Table 1 transcription & Fig. 9 left unchecked.")

print("\n== 2. Exact Rational Two-Point Line & 2^6 Corner Bounds ==")
# Transcribed from legacy-aa414a0469e8 original.json: (val, half_ulp) for (K [mNm/A], I_N [A], Q_N [mNm], I_n [mA], wN [rpm], wn [rpm])
motors = {
    "I":   [(F("3.52"), F("0.005")), (F("0.648"), F("0.0005")), (F("2.2"),  F("0.05")),  (F("25.2"), F("0.05")), (F(7110),  F(5)),  (F(12000), F(500))],
    "II":  [(F("10.9"), F("0.05")),  (F("0.646"), F("0.0005")), (F("6.86"), F("0.005")), (F("23.2"), F("0.05")), (F(7330),  F(5)),  (F(10300), F(50))],
    "III": [(F("6.52"), F("0.005")), (F("1.88"),  F("0.005")),  (F("11.9"), F("0.05")),  (F("54.8"), F("0.05")), (F(11100), F(50)), (F(13100), F(50))],
}

def two_point_eq15(K, IN, QN, In, wN, wn):
    fN = K * IN - QN
    fn = K * In / F(1000)
    # slope alpha in mNm/krpm = 1000 * (fN - fn) / (wN - wn)
    alpha = F(1000) * (fN - fn) / (wN - wn)
    beta = fN - alpha * wN / F(1000)
    return fN, fn, alpha, beta

for name, spec in motors.items():
    vals = [v for v, _ in spec]
    fN, fn, alpha, beta = two_point_eq15(*vals)
    # Verify exact monotonicity signs analytically via signs of corner differences:
    # d(alpha)/d(K) = 1000*(I_N - I_n/1000)/(wN-wn) < 0 (since wN < wn)
    # d(alpha)/d(IN) < 0, d(alpha)/d(QN) > 0, d(alpha)/d(In) > 0
    # And sign of d(alpha)/d(wN), d(alpha)/d(wn) equals sign of -(fN - fn)
    corner_alphas = []
    corner_betas = []
    for sgn in itertools.product((-1, 1), repeat=6):
        pt = [v + F(s) * h for (v, h), s in zip(spec, sgn)]
        assert pt[4] < pt[5]  # wN < wn everywhere in box
        _, _, a_c, b_c = two_point_eq15(*pt)
        corner_alphas.append(a_c)
        corner_betas.append(b_c)
    a_lo, a_hi = min(corner_alphas), max(corner_alphas)
    b_lo, b_hi = min(corner_betas), max(corner_betas)
    # Also check strict sign-change interior point where fN == fn (if reachable):
    # At fN == fn, alpha == 0, which lies strictly inside [a_lo, a_hi] iff a_lo < 0 < a_hi.
    sign_status = "FIXED +" if a_lo > 0 else ("FIXED -" if a_hi < 0 else "INDETERMINATE")
    print(f"  Motor {name:3s}: fN={float(fN):.4f} mNm, fn={float(fn):.4f} mNm, alpha={float(alpha):+.5f} mNm/krpm, beta={float(beta):.4f} mNm")
    print(f"             alpha range=[{float(a_lo):+.4f}, {float(a_hi):+.4f}] ({sign_status}), beta range=[{float(b_lo):.4f}, {float(b_hi):.4f}]")
    if name == "I":
        fig9a_min = (0.20 - 0.055) / 6.1
        print(f"             Motor I Q_N half-ULP / fN = {0.05/float(fN)*100:.1f}% | alpha_max/fig9a_min = {float(a_hi)/fig9a_min:.3f} (fig9a_min={fig9a_min:.4f} mNm/krpm)")
    if name == "III":
        print(f"             Motor III Q_N half-ULP / fN = {0.05/float(fN)*100:.1f}% | alpha_max={float(a_hi):+.4f} vs eye-read 0.05-0.06")

print(f"\nTotal elapsed: {time.perf_counter()-t0:.2f}s")
