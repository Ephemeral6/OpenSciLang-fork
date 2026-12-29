import io, json, re, tarfile, urllib.request

h = {"User-Agent": "Mozilla/5.0 (OpenSciLang)"}

def fetch(url):
    return urllib.request.urlopen(urllib.request.Request(url, headers=h), timeout=20).read()

print("== 1. Extra VarBench v1.1.0 files ==")
for rel in ["Heisenberg/square_16_P.md", "J1J2/square_36_P_0.9.md"]:
    try:
        txt = fetch(f"https://raw.githubusercontent.com/varbench/varbench/v1.1.0/{rel}").decode("utf-8", "ignore")
        print(" ", rel, [l.strip() for l in txt.splitlines() if "Exact" in l][:1])
    except Exception as e:
        print(" ", rel, "ERR", e)

print("\n== 2. VarBench commit history (2022-10-17) ==")
for name, sha in [
    ("early", "300eb2e2f090ccab1c5c5806822c9fea41ad8fe1"),
    ("late", "0148e1bc96ed9433a5e5a2c882d62feec242154f"),
]:
    j = json.loads(fetch(f"https://api.github.com/repos/varbench/varbench/commits/{sha}"))
    print(f"  VB {name} ({sha[:8]}): {j['commit']['author']['date']} | {j['commit']['message'].strip()}")
    for f in j.get("files", []):
        if "36_P_0.7" in f["filename"] or "36_P_1.0" in f["filename"]:
            lines = [l for l in f.get("patch", "").splitlines() if "Exact" in l or "ED" in l]
            print("   ", f["filename"], lines[:4])

print("\n== 3. Morita et al. (1410.7557v2) context ==")
data = fetch("https://arxiv.org/e-print/1410.7557v2")
with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as tf:
    tex = [tf.extractfile(m).read().decode("utf-8", "ignore") for m in tf.getmembers() if m.name.endswith(".tex")][0]
idx = tex.find("0.50355")
print(" ", re.sub(r"\s+", " ", tex[max(0, idx - 220):idx + 280]))

print("\n== 4. Golubev et al. (2606.04558v3) vs S Table II diffs (x1e6) ==")
s_ref = {
    "0.40": -0.529745, "0.50": -0.503810, "0.55": -0.495178, "0.60": -0.493239,
    "0.65": -0.506588, "0.70": -0.530001, "0.80": -0.586487, "0.90": -0.649052, "1.00": -0.714360,
}
gol_v3 = {
    "0.40": -0.529744, "0.50": -0.503809, "0.55": -0.495177, "0.60": -0.493238,
    "0.65": -0.506590, "0.70": -0.529989, "0.80": -0.586485, "0.90": -0.649048, "1.00": -0.714356,
}
for g in s_ref:
    d = (gol_v3[g] - s_ref[g]) * 1e6
    print(f"  g={g}: Gol={gol_v3[g]:.6f}, S={s_ref[g]:.6f}, diff={d:+.1f}e-6")
