import base64, hashlib, json, math, time, urllib.request
from fractions import Fraction as F

t0 = time.perf_counter()
hdr = {"User-Agent": "Mozilla/5.0 (OpenSciLang verifier)", "Accept": "application/vnd.github+json"}
REPO = "amirgroup-codes/AstroAgents"
REF = "aed4c7e8b9abc24759444e7d957d4a7d4a0b89c6"

def gh_get(path):
    u = f"https://api.github.com/repos/{REPO}/contents/{path}?ref={REF}"
    j = json.loads(urllib.request.urlopen(urllib.request.Request(u, headers=hdr), timeout=20).read())
    raw = base64.b64decode(j["content"])
    print(f"  {path}: {len(raw)} B | SHA-256: {hashlib.sha256(raw).hexdigest()[:16]}...")
    return raw.decode("utf-8", "ignore")

print("== 1. Pinned GitHub Source Files (AstroAgents@aed4c7e8) ==")
prompt = gh_get("prompt.txt")
c3 = gh_get("results_claude_sonnet/accumulated_hypothesis_iteration_3.txt").splitlines()
g1 = gh_get("results_gemini_flash2/accumulated_hypothesis_iteration_1.txt").splitlines()
g3 = gh_get("results_gemini_flash2/accumulated_hypothesis_iteration_3.txt").splitlines()
g5 = gh_get("results_gemini_flash2/accumulated_hypothesis_iteration_5.txt").splitlines()
g7 = gh_get("results_gemini_flash2/accumulated_hypothesis_iteration_7.txt").splitlines()

print("\n== 2. Verbatim Line Checks & Exclusivity Contradictions ==")
def show_lines(label, lines, lo, hi):
    print(f"  [{label} L{lo}-{hi}]")
    for idx in range(lo, hi + 1):
        print(f"    {idx}: {lines[idx-1][:140]}")

show_lines("Claude iter3 H_final_three", c3, 15, 17)
show_lines("Gemini iter3 H_final_ten", g3, 50, 52)
show_lines("Gemini iter5 H_final_six", g5, 30, 32)
show_lines("Gemini iter5 H_final_thirteen", g5, 65, 67)
show_lines("Gemini iter7 H_final_seven", g7, 35, 37)

plines = prompt.splitlines()
print("  [prompt.txt L56-64 IDs present?]")
p56 = "\n".join(plines[55:64])
for pid in ["36", "42", "43", "44"]:
    print(f"    ID {pid} in L56-64: {(' ' + pid + '.') in p56 or (pid + ' ') in p56 or (pid + ':') in p56}")
print("    L56-64 preview:", p56[:200].replace("\n", " | "))

print("\n== 3. Cutoff Scores, Exact Rational Mean/SD, & Integer-Sum Feasibility ==")
scores_t2_4 = [4, 8, 8, 7, 8, 8]
other5 = F(sum(scores_t2_4[1:]), 5)
print(f"  Table 2 #4 scores={scores_t2_4}: novelty={scores_t2_4[0]} (<5), other-5 mean={other5}={float(other5):.2f} (<8)")

for name, vals, n_hyp in [
    ("Claude", [F("2.75"), F("7.60"), F("7.60"), F("7.20"), F("6.75"), F("7.60")], 48),
    ("Gemini", [F("4.26"), F("6.19"), F("5.92"), F("5.79"), F("6.01"), F("5.86")], 101),
]:
    mean = sum(vals) / 6
    var_pop = sum((v - mean) ** 2 for v in vals) / 6
    var_sam = sum((v - mean) ** 2 for v in vals) / 5
    print(f"  {name}: sum={sum(vals)}, mean={mean}={float(mean):.4f}, pop_var={var_pop} (sd={math.sqrt(float(var_pop)):.6f}), sam_var={var_sam} (sd={math.sqrt(float(var_sam)):.6f})")
    infeas = []
    for v in vals:
        lo = math.ceil(n_hyp * (v - F(1, 200)))
        hi = math.floor(n_hyp * (v + F(1, 200)))
        if lo > hi:
            infeas.append((float(v), float(n_hyp * (v - F(1, 200))), float(n_hyp * (v + F(1, 200))), f"{hi}/{n_hyp}={hi/n_hyp:.4f}", f"{lo}/{n_hyp}={lo/n_hyp:.4f}"))
    print(f"    Integer-sum infeasible at n={n_hyp}: {infeas}")

print("\n== 4. Nominal Molecular Weight Arithmetic ==")
for lab, C, H, O in [("C14H10 (phenanthrene/anthracene)", 14, 10, 0), ("C14H14 (1,2,3,4-THP)", 14, 14, 0), ("C13H8O (phenalenone/fluorenone)", 13, 8, 1), ("C12H10 (biphenyl)", 12, 10, 0)]:
    print(f"  {lab}: {12*C + H + 16*O}")

print(f"\nTotal elapsed: {time.perf_counter()-t0:.2f}s")
