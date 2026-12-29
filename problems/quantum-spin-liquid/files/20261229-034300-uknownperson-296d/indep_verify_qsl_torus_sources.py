import io, re, tarfile, gzip, urllib.request, time

t0 = time.perf_counter()
headers = {"User-Agent": "Mozilla/5.0 (OpenSciLang research)"}

def fetch(url):
    req = urllib.request.Request(url, headers=headers)
    return urllib.request.urlopen(req, timeout=20).read()

print("== 1. Schulz, Ziman & Poilblanc (cond-mat/9402061) Table II ==")
data = fetch("https://arxiv.org/e-print/cond-mat/9402061")
try:
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as tf:
        tex = [tf.extractfile(m).read().decode("utf-8", "ignore") for m in tf.getmembers() if m.name.endswith(".tex")][0]
except tarfile.ReadError:
    tex = gzip.decompress(data).decode("utf-8", "ignore")
# Print table rows containing 0.00, 0.40, 0.50, 0.55, 0.60, 0.65, 0.70, 0.80, 0.90, 1.00
for line in tex.splitlines():
    if re.search(r"^\s*(?:0\.(?:00|40|50|55|60|65|70|80|90)|1\.00)\s*&", line):
        print("  S:", line.strip()[:140])

print("\n== 2. VarBench v1.1.0 raw markdown files ==")
vb_files = [
    "Heisenberg/square_16_P.md",
    "J1J2/square_16_P_0.4.md",
    "J1J2/square_16_P_0.5.md",
    "J1J2/square_16_P_0.6.md",
    "Heisenberg/square_36_P.md",
    "J1J2/square_36_P_0.5.md",
    "J1J2/square_36_P_0.6.md",
    "J1J2/square_36_P_0.7.md",
    "J1J2/square_36_P_0.8.md",
    "J1J2/square_36_P_0.9.md",
    "J1J2/square_36_P_1.0.md",
]
for rel in vb_files:
    url = f"https://raw.githubusercontent.com/varbench/varbench/v1.1.0/{rel}"
    try:
        txt = fetch(url).decode("utf-8", "ignore")
        ed_lines = [l.strip() for l in txt.splitlines() if "ED" in l or "Exact" in l or "DMRG" in l]
        print(f"  {rel}: {ed_lines[:2]}")
    except Exception as e:
        print(f"  {rel}: ERR {e}")

print("\n== 3. Concavity check for Morita 0.60 label ==")
# Using S Table II values: 0.55=-0.495178, 0.65=-0.506588 (A1, lower than B1=-0.506582)
e55, e65 = -0.495178, -0.506588
rhs = 0.5 * (e55 + e65)
print(f"  0.5*(e(0.55)+e(0.65)) = {rhs:.6f}; Morita printed 0.60 = -0.50381 -> deficit = {-0.50381 - rhs:.6f}")

print("\n== 4. Wei 2026 Table 3 arithmetic check (g=0.60) ==")
e_ed_36 = -17.7565894
e_dmrg_36 = -17.7403613
rel = (e_dmrg_36 - e_ed_36) / abs(e_ed_36)
print(f"  (DMRG - ED)/|ED| = {rel:.9e} -> x1e4 = {rel*1e4:.5f}")
print(f"  With half-ULP bounds: min={((-17.74036135 - (-17.75658935))/17.75658935)*1e4:.5f}, max={((-17.74036125 - (-17.75658945))/17.75658945)*1e4:.5f}")
print(f"Total elapsed: {time.perf_counter()-t0:.2f}s")
