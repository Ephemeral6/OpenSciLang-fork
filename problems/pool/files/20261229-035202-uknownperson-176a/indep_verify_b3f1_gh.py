import base64, hashlib, json, time, urllib.request

h = {"User-Agent": "Mozilla/5.0 (OpenSciLang research verifier)"}
def fetch_gh(path, ref):
    url = f"https://api.github.com/repos/lnnrtrmm/FRISIA/contents/{path}?ref={ref}"
    j = json.loads(urllib.request.urlopen(urllib.request.Request(url, headers=h), timeout=20).read())
    return base64.b64decode(j["content"])

for tag in ["v1.0.1", "v1.1"]:
    sm = fetch_gh("src/SLRModel.py", tag)
    print(f"=== {tag} SLRModel.py: {len(sm)} B | SHA-256: {hashlib.sha256(sm).hexdigest()} ===")
    for i, l in enumerate(sm.decode("utf-8", "ignore").splitlines(), 1):
        if any(k in l for k in ("for factor in all_factors", "c_iso =", "all_factors =")):
            print(f"  L{i}: {l.strip()}")
    si = fetch_gh("src/SLRImpactsModel.py", tag)
    print(f"=== {tag} SLRImpactsModel.py: {len(si)} B | SHA-256: {hashlib.sha256(si).hexdigest()} ===")
    for i, l in enumerate(si.decode("utf-8", "ignore").splitlines(), 1):
        if any(k in l for k in ("worker_productivity_multiplier", "relative_worker_productivity", "np.linspace(self.sy", "1.7 * H * 0.001", "annual_reactive_asset_retreat")):
            print(f"  L{i}: {l.strip()[:140]}")
