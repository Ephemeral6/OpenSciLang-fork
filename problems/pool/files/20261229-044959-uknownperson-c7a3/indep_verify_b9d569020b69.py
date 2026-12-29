import json, math, time, urllib.request

t0 = time.perf_counter()
hdr = {"User-Agent": "Mozilla/5.0 (OpenSciLang verifier)"}

print("== 1. Crossref & Europe PMC Check (10.3390/geosciences10080282) ==")
cr = json.loads(urllib.request.urlopen(urllib.request.Request("https://api.crossref.org/works/10.3390/geosciences10080282", headers=hdr), timeout=20).read())["message"]
print(f"  Title: {cr.get('title')} | Vol {cr.get('volume')}({cr.get('issue')}), {cr.get('page')} | update-to={cr.get('update-to')} | updated-by={cr.get('updated-by')}")
epmc = json.loads(urllib.request.urlopen(urllib.request.Request("https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=DOI:10.3390/geosciences10080282&format=json", headers=hdr), timeout=20).read())
print(f"  Europe PMC hits: {epmc.get('hitCount')}")
print("  NOTE: MDPI XML/PDF endpoints use JS-cookie challenge (observed earlier); not probed/bypassed. Tables A1/A2 transcription & Figs. 8-9 eye reads left unchecked.")

print("\n== 2. Independent Recomputation of Transcribed Tables A1 (B) & A2 (C), Set 1 ==")
# (a, b, c, h) transcribed from legacy-b9d569020b69 original.json
B = {
    0.2: (0.9743, 0.4724,  5.39e-4,  85.2),
    0.4: (2.3198, 0.5288, -2.20e-3, 198.2),
    0.6: (1.9598, 0.5393, -8.33e-4, 105.8),
    0.8: (1.9577, 0.5734, -4.98e-4, 102.1),
    1.0: (1.8047, 0.5086,  5.82e-4,  59.6),
    1.5: (1.9139, 0.5507,  3.91e-4,  52.8),
    2.0: (2.0080, 0.4867,  3.40e-4,  54.8),
    2.5: (2.1979, 0.3974, -1.02e-4,  64.1),
    3.0: (2.2554, 0.3990, -3.15e-4,  70.2),
    4.0: (2.4494, 0.3673, -6.72e-4, 103.0),
}
C = {
    0.2: (1.0593, 0.5428, -3.93e-4, 102.9),
    0.4: (1.6011, 0.7340, -7.56e-4, 112.7),
    0.6: (2.2368, 0.8472, -2.93e-3, 137.3),
    0.8: (2.1411, 1.0527, -2.79e-3, 126.3),
    1.0: (1.7332, 1.1249, -1.18e-3,  62.5),
    1.5: (2.5936, 1.1916, -3.63e-3, 155.6),
    2.0: (2.2520, 1.2897, -2.83e-3, 103.4),
    2.5: (2.1502, 1.2317, -2.00e-3,  81.7),
    3.0: (2.2834, 1.0479, -1.70e-3,  88.9),
    4.0: (2.3475, 0.8141, -1.30e-3,  90.7),
}

def med_sd(params, mw, depi):
    a, b, c, h = params
    R = math.hypot(depi, h)
    return 10.0 ** (a + b * (mw - 6.0) - math.log10(R) + c * R)

def log_ratio_cb(t, mw, depi=100.0):
    return math.log10(med_sd(C[t], mw, depi)) - math.log10(med_sd(B[t], mw, depi))

diffs = [C[t][1] - B[t][1] for t in B]
print(f"  b_C - b_B > 0 for all 10 periods? {all(d > 0 for d in diffs)} (range [{min(diffs):.3f}, {max(diffs):.3f}])")
print(f"  Fig. 8 checks (100 km): SD_C(2.0s, Mw7.5)={med_sd(C[2.0], 7.5, 100):.2f} cm, C/B(2.5s, Mw7.5)={10**log_ratio_cb(2.5, 7.5):.2f}, C/B(0.4s, Mw6.5)={10**log_ratio_cb(0.4, 6.5):.2f}")
print(f"  Fig. 9 checks (50 km, Mw7.5): SD_B(1.5s)={med_sd(B[1.5], 7.5, 50):.2f} cm, SD_C(2.5s)={med_sd(C[2.5], 7.5, 50):.2f} cm")

print("\n  T(s) | C/B(6.4) | C/B(6.5) | Mw(C/B=1) | Mw(1.15..1.30)")
for t in sorted(B):
    r64 = 10.0 ** log_ratio_cb(t, 6.4)
    r65 = 10.0 ** log_ratio_cb(t, 6.5)
    # Exact analytical crossing: lr(6.0) + (bC - bB)*(mw - 6.0) = log10(target)
    lr6 = log_ratio_cb(t, 6.0)
    db = C[t][1] - B[t][1]
    mw1 = 6.0 + (0.0 - lr6) / db
    mw15 = 6.0 + (math.log10(1.15) - lr6) / db
    mw30 = 6.0 + (math.log10(1.30) - lr6) / db
    print(f"  {t:4.1f} |   {r64:.3f}  |   {r65:.3f}  |   {mw1:.2f}    |  {mw15:.2f}-{mw30:.2f}")

# Check T=3.0s, Mw=6.43
print(f"\n  Example T=3.0s, Mw=6.43, 100 km: SD_B={med_sd(B[3.0],6.43,100):.3f} cm, SD_C={med_sd(C[3.0],6.43,100):.3f} cm, C/B={10**log_ratio_cb(3.0,6.43):.4f}")

print("\n== 3. 50 km Step Attenuation Check (Fig. 9, Mw=7.5, 50->200 km) ==")
for label, grp in [("B", B), ("C", C)]:
    steps = [med_sd(grp[t], 7.5, d + 50.0) / med_sd(grp[t], 7.5, float(d)) for t in grp for d in (50, 100, 150)]
    print(f"  Ground {label}: SD(d+50)/SD(d) in [{min(steps):.3f}, {max(steps):.3f}] (drop [{(1-max(steps))*100:.1f}%, {(1-min(steps))*100:.1f}%])")
    if label == "C":
        peak = [med_sd(grp[t], 7.5, d + 50.0) / med_sd(grp[t], 7.5, float(d)) for t in (2.0, 2.5) for d in (50, 100, 150)]
        print(f"  Ground C (T=2.0-2.5s): [{min(peak):.3f}, {max(peak):.3f}]")

print(f"\nTotal elapsed: {time.perf_counter()-t0:.2f}s")
