"""Build the EDR3->DR4 source mapping and the per-model input table.
Usage: python -I prep.py pairs.csv datadir sample.csv out.tsv
Reads only files written by fetch.py (Gaia TAP CSV) plus the public pair list.
"""
import csv, hashlib, math, sys
from collections import defaultdict
from pathlib import Path

pairs_path, data, sample_path, out = map(Path, sys.argv[1:5])
rd = lambda p: list(csv.DictReader(open(p, encoding="utf8")))
pairs = rd(pairs_path)
edr3 = {r["source_id"]: r for r in rd(data / "edr3.csv")}
dr4 = {r["source_id"]: r for r in rd(data / "dr4.csv")}
nbr = defaultdict(list)
for r in rd(data / "nbr.csv"):
    nbr[r["dr3_source_id"]].append(r)
assert len(edr3) == 9524, len(edr3)
print("edr3 rows", len(edr3), "dr4 rows", len(dr4), "nbr edges", sum(map(len, nbr.values())))


def unit(ra, dec):
    a, d = math.radians(ra), math.radians(dec)
    return (math.cos(d) * math.cos(a), math.cos(d) * math.sin(a), math.sin(d))


def propagate(r, dt):
    """Linear tangent-plane propagation of an EDR3 position by dt years (no radial term)."""
    a, d = math.radians(float(r["ra"])), math.radians(float(r["dec"]))
    x = unit(float(r["ra"]), float(r["dec"]))
    e = (-math.sin(a), math.cos(a), 0.0)
    n = (-math.sin(d) * math.cos(a), -math.sin(d) * math.sin(a), math.cos(d))
    k = math.radians(1 / 3.6e6) * dt
    pa, pd = float(r["pmra"]), float(r["pmdec"])
    v = [x[i] + k * (pa * e[i] + pd * n[i]) for i in range(3)]
    s = math.sqrt(sum(c * c for c in v))
    return [c / s for c in v]


def sep_mas(u, v):
    c = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]
    return math.degrees(math.atan2(math.sqrt(sum(x * x for x in c)), sum(a * b for a, b in zip(u, v)))) * 3.6e6


mapping, stats, resid = {}, defaultdict(int), []
for old in edr3:
    cands = [c for c in nbr[old] if c["source_id"] in dr4]
    stats["no_candidate"] += not cands
    pos = propagate(edr3[old], 1.5)
    scored = sorted((sep_mas(pos, unit(float(dr4[c["source_id"]]["ra"]), float(dr4[c["source_id"]]["dec"]))),
                     c["source_id"], c["probable_match"]) for c in cands)
    best = scored[0]
    prob = [c["source_id"] for c in cands if c["probable_match"] == "true"]
    stats["probable_unique"] += len(prob) == 1
    stats["probable_agrees_nearest"] += len(prob) == 1 and prob[0] == best[1]
    stats["multi_candidates"] += len(cands) > 1
    if len(scored) > 1:
        resid.append(scored[1][0] - best[0])
    mapping[old] = best[1]
    stats["same_id"] += best[1] == old
    resid.append(-best[0])
print(dict(stats))
print("max nearest residual mas", max(-x for x in resid if x <= 0))
print("min gap to second candidate mas", min(x for x in resid if x > 0))
assert len(set(mapping.values())) == len(mapping), "mapping not injective"
print("changed ids", sum(k != v for k, v in mapping.items()))
# digests in a few candidate orders
smp = rd(sample_path)
for name, order in (("sample", smp), ("pairs", pairs), ("row1", sorted(smp, key=lambda r: int(r["row1"])))):
    h = hashlib.sha256()
    for r in order:
        for k in ("source_id1", "source_id2"):
            h.update(f"{r[k]},{mapping[r[k]]}\n".encode())
    print("digest", name, h.hexdigest())

# compare my EDR3 fetch with the earlier extract (sample.csv)
cols = ["ra", "dec", "parallax", "parallax_error", "pmra", "pmdec", "pmra_error", "pmdec_error",
        "parallax_pmra_corr", "parallax_pmdec_corr", "pmra_pmdec_corr", "phot_g_mean_mag", "phot_g_mean_flux_over_error"]
worst = 0.0
for r in smp:
    for i in "12":
        e = edr3[r["source_id" + i]]
        for c in cols:
            a, b = float(e[c]), float(r[c + i])
            worst = max(worst, abs(a - b) / max(1e-300, abs(a)))
print("sample.csv vs own EDR3 fetch, max relative difference", worst)

# model table
AST = ["ra", "dec", "parallax", "parallax_error", "pmra", "pmdec", "pmra_error", "pmdec_error",
       "parallax_pmra_corr", "parallax_pmdec_corr", "pmra_pmdec_corr"]
CENTER = ["ra", "dec", "parallax", "pmra", "pmdec"]


def star(old, model):
    e, a = edr3[old], dr4[mapping[old]]
    v = {}
    for c in AST:
        src = e
        if model in ("a", "a160") or (model == "x07" and c in CENTER) or (model == "x56" and c not in CENTER):
            src = a
        v[c] = src[c]
    v["scale"] = "1.6" if model.endswith("160") else "1"
    v["G"], v["F"] = e["phot_g_mean_mag"], e["phot_g_mean_flux_over_error"]
    return [v[c] for c in AST] + [v["scale"], v["G"], v["F"]]


with open(out, "w", newline="\n") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["model", "row1", "bin"] + [c + i for i in "12" for c in AST + ["scale", "G", "F"]])
    for model in ("e", "a", "x07", "x56", "e160", "a160"):
        for r in smp:
            w.writerow([model, r["row1"], r["bin_au"]] + star(r["source_id1"], model) + star(r["source_id2"], model))
print("wrote", out)
