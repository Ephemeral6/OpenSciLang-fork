import csv
import hashlib
import json
import os
import pathlib
from fractions import Fraction

REPO = pathlib.Path(os.environ.get("OPENSCI_REPO") or os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..", "..")))
WRE = REPO / "problems" / "wide-binaries" / "files" / "wide-rv-epochs"


def load_csv(name):
    with open(WRE / name, "r", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def main():
    print("=== 1. JOINT.CSV SHA-256 & EXACT RATIONAL CLAIM.JSON CHECK ===")
    jraw = (WRE / "joint.csv").read_bytes()
    jsha = hashlib.sha256(jraw).hexdigest()
    exp_sha = "454599b30807b80e34fd53eb99f6f6759ff6bbe254f98e511a86a95ca13205ab"
    print(f"  joint.csv SHA-256 match: {jsha == exp_sha} ({jsha})")
    assert jsha == exp_sha

    claim = json.loads((WRE / "claim.json").read_text(encoding="utf-8"))
    def exact_joint(al, ah, bl, bh, cl, ch):
        al, ah, bl, bh, cl, ch = (Fraction(str(v)) for v in (al, ah, bl, bh, cl, ch))
        return (al <= ah) and (bl <= bh) and (max(bl - ah, cl) <= min(bh - al, ch))

    for case in claim["cases"]:
        inp = case["inputs"]
        got = exact_joint(inp["al"], inp["ah"], inp["bl"], inp["bh"], inp["cl"], inp["ch"])
        assert got == case["expected"], f"case {case['name']}: got {got}, exp {case['expected']}"
    print(f"  claim.json cases: {len(claim['cases'])}/{len(claim['cases'])} exact Fraction match")

    # Cross-check gaia-1..gaia-5 against joint.csv rows verbatim
    jrows = load_csv("joint.csv")
    assert len(jrows) == 5
    for idx, jr in enumerate(jrows):
        gc = claim["cases"][idx]
        for col in ("al", "ah", "bl", "bh", "cl", "ch"):
            assert Fraction(jr[col]) == Fraction(str(gc["inputs"][col])), f"row {idx} {col}"
        assert (jr["joint"] == "1") == gc["expected"]
    # Check gaia-4 gap: al - ah = 0.00131682 ~ 0.00132 km/s
    gap4 = Fraction(jrows[3]["al"]) - Fraction(jrows[3]["ah"])
    print(f"  joint.csv == claim.json gaia-1..5 exact; gaia-4 (alpha=1.02214, k=4.7952) gap al-ah = {float(gap4):.8f} km/s (prose ~0.00132)")
    # Verify all 7 mutations are caught (kill >= 1 case)
    safe_muts = {
        "omit-absolute-a": lambda al, ah, bl, bh, cl, ch: bl <= bh and max(bl - ah, cl) <= min(bh - al, ch),
        "omit-absolute-b": lambda al, ah, bl, bh, cl, ch: al <= ah and max(bl - ah, cl) <= min(bh - al, ch),
        "reverse-difference": lambda al, ah, bl, bh, cl, ch: al <= ah and bl <= bh and max(al - bh, cl) <= min(ah - bl, ch),
        "ignore-difference": lambda al, ah, bl, bh, cl, ch: al <= ah and bl <= bh and cl <= ch,
        "open-at-contact": lambda al, ah, bl, bh, cl, ch: al <= ah and bl <= bh and max(bl - ah, cl) < min(bh - al, ch),
        "difference-of-like-ends": lambda al, ah, bl, bh, cl, ch: al <= ah and bl <= bh and max(bl - al, cl) <= min(bh - ah, ch),
        "difference-only": lambda al, ah, bl, bh, cl, ch: cl <= ch,
    }
    killed = 0
    for mut in claim["mutations"]:
        fn = safe_muts[mut["name"]]
        fails = []
        for case in claim["cases"]:
            vals = [Fraction(str(case["inputs"][k])) for k in ("al", "ah", "bl", "bh", "cl", "ch")]
            if fn(*vals) != case["expected"]:
                fails.append(case["name"])
        assert fails, f"mutation {mut['name']} survived!"
        killed += 1
        print(f"    mutation {mut['name']:24s}: killed by {len(fails)} case(s), e.g. {fails[0]}")
    print(f"  mutations killed: {killed}/{len(claim['mutations'])}")

    print("\n=== 2. 15-PAIR / 30-STAR COUNTS & CONTRASTS AUDIT ===")
    stars = load_csv("stars.csv")
    pairs = load_csv("pairs.csv")
    contrasts = load_csv("contrasts.csv")
    assert len(stars) == 30 and len(pairs) == 15 and len(contrasts) == 15
    tot_rec = sum(int(r["records"]) for r in stars)
    tot_val = sum(int(r["valid"]) for r in stars)
    tot_comm = sum(int(r["common"]) for r in pairs)
    tot_match = sum(int(r["matched"]) for r in pairs)
    print(f"  stars={len(stars)}, records={tot_rec} (prose 974), valid={tot_val} (prose 508)")
    print(f"  pairs={len(pairs)}, common={tot_comm} (prose 429), matched_valid={tot_match} (prose 94)")
    assert (tot_rec, tot_val, tot_comm, tot_match) == (974, 508, 429, 94)

    # 12 cross-release conflicts (all except 888354, 1580247, 1641997)
    excl = {"888354", "1580247", "1641997"}
    c12 = [r for r in contrasts if r["row1"] not in excl]
    assert len(c12) == 12
    # Check flagged vs other star summary in 12 conflicts
    flagged_rows = [r for r in stars if r["row1"] not in excl and r["flagged"] == "1"]
    other_rows = [r for r in stars if r["row1"] not in excl and r["flagged"] == "0"]
    p12_rows = [r for r in pairs if r["row1"] not in excl]
    f_val = sum(int(r["valid"]) for r in flagged_rows)
    f_rec = sum(int(r["records"]) for r in flagged_rows)
    f_nz = sum(1 for r in flagged_rows if int(r["valid"]) > 0)
    f_fail5 = sum(1 for r in flagged_rows if int(r["valid"]) > 0 and int(r["drop5"]) > 0)
    f_kfail5 = sum(1 for r in flagged_rows if int(r["kept"]) > 0 and int(r["kept_drop5"]) > 0)
    o_val = sum(int(r["valid"]) for r in other_rows)
    o_rec = sum(int(r["records"]) for r in other_rows)
    o_nz = sum(1 for r in other_rows if int(r["valid"]) > 0)
    o_fail5 = sum(1 for r in other_rows if int(r["valid"]) > 0 and int(r["drop5"]) > 0)
    p_m = sum(int(r["matched"]) for r in p12_rows)
    p_c = sum(int(r["common"]) for r in p12_rows)
    p_nz = sum(1 for r in p12_rows if int(r["matched"]) > 0)
    p_fail5 = sum(1 for r in p12_rows if int(r["matched"]) > 0 and int(r["gate5"]) > 0)
    p_kfail5 = sum(1 for r in p12_rows if int(r["kept"]) > 0 and int(r["kept_gate5"]) > 0)
    print(f"  12-conflict flagged: {f_val}/{f_rec}, nz={f_nz}, fail5={f_fail5}, kept_fail5={f_kfail5} (prose: 95/370, 6, 6, 5)")
    print(f"  12-conflict other  : {o_val}/{o_rec}, nz={o_nz}, fail5={o_fail5} (prose: 249/350, 11, 0)")
    print(f"  12-conflict paired : {p_m}/{p_c}, nz={p_nz}, fail5={p_fail5}, kept_fail5={p_kfail5} (prose: 55/313, 6, 6, 5)")
    assert (f_val, f_rec, f_nz, f_fail5, f_kfail5) == (95, 370, 6, 6, 5)
    assert (o_val, o_rec, o_nz, o_fail5) == (249, 350, 11, 0)
    assert (p_m, p_c, p_nz, p_fail5, p_kfail5) == (55, 313, 6, 6, 5)

    # Check 1469460 cross-release sign flip & gap
    r1469 = next(r for r in contrasts if r["row1"] == "1469460")
    gap1469 = (float(r1469["c4s"]) - float(r1469["H4s"])) - (float(r1469["c3"]) + float(r1469["H3"]))
    print(f"  1469460 gap (c4-H4)-(c3+H3) = {gap1469:.4f} km/s (prose 26.76; slack3={r1469['slack3']}, D0={r1469['D0']})")
    # Check 1469460 calcium & cores
    ca = load_csv("calcium.csv")
    c1469 = next(r for r in ca if r["row1"] == "1469460" and r["star"] == "2" and r["group"] == "all")
    print(f"  1469460 star2 CaII lines: ({c1469['line1']}, {c1469['line2']}, {c1469['line3']}), range={c1469['range_kms']}")
    ref_ca = [float(r["range_kms"]) for r in ca if r["star"] == "1" and r["aligned"] == "0" and r["group"] == "all"] + \
             [float(r["range_kms"]) for r in ca if r["row1"] == "1641997" and r["star"] == "2"]
    print(f"  9 reference stars max CaII range = {max(ref_ca)} km/s (prose <= 11)")
    assert max(ref_ca) <= 11
    cores = load_csv("cores.csv")
    c2_p = next(r for r in cores if r["row1"] == "1469460" and r["star"] == "2" and r["centre"] == "partner" and r["group"] == "all")
    print(f"  1469460 star2 core@partner: mean={c2_p['mean']}, omit=[{c2_p['omit_min']}, {c2_p['omit_max']}]")
    ref_cores = [float(r["mean"]) for r in cores if r["centre"] == "reference"]
    print(f"  9 reference stars core means all < 0: {all(v < 0 for v in ref_cores)} (max={max(ref_cores)})")
    assert all(v < 0 for v in ref_cores)

    print("\n=== 3. SB1 1641997 / 1580247 & 888354 PHOTOMETRY/TRACKING ===")
    orb = {r["row1"]: r for r in load_csv("orbits.csv")}
    amp = {(r["row1"], r["test"]): r for r in load_csv("amplitudes.csv")}
    scl = {(r["k"], r["alpha"]): r for r in load_csv("scales.csv")}
    print(f"  1641997 alpha=1 k=3 matched drop={scl[('3','1')]['drop']}, alpha=0 drop={scl[('3','0')]['drop']}, alpha=-1 drop={scl[('3','-1')]['drop']}")
    print(f"  1641997 alpha range k=3: [{scl[('3','1')]['alpha_low']}, {scl[('3','1')]['alpha_high']}], no_gate_low={scl[('3','1')]['no_gate_low']}, omit_low={scl[('3','1')]['omit_low']}")
    print(f"  1641997 first k_min={amp[('1641997','first')]['k_min']}, extra3={amp[('1641997','first')]['extra3']}, k_one={amp[('1641997','first')]['k_one']}")
    print(f"  1580247 first k_min={amp[('1580247','first')]['k_min']}, extra5={amp[('1580247','first')]['extra5']}, k_one={amp[('1580247','first')]['k_one']}")
    print(f"  1641997 orbit corr={orb['1641997']['corr']}, med_abs={orb['1641997']['med_abs']}, max_abs={orb['1641997']['max_abs']}")
    print(f"  1580247 orbit corr={orb['1580247']['corr']}, med_abs={orb['1580247']['med_abs']}, pred={orb['1580247']['prediction_minus_gamma']}, meas={orb['1580247']['measured_minus_gamma']}")

    trk = load_csv("tracking.csv")
    sb1_trk = [r for r in trk if r["source"] == "SB1"]
    print(f"  SB1 tracking gains: {[(r['row1'], r['mask'], r['gain'], r['reverse'], r['omit_spectrum_low']) for r in sb1_trk]}")
    assert all(float(r["omit_spectrum_low"]) > 1.41 for r in sb1_trk)

    scans = load_csv("scans.csv")
    for r in scans:
        print(f"  888354 G {r['window']:5s}: n={r['n']}, peak_d={r['peak_d']}, R2={r['R2']}, frozen_Q={r['frozen_Q']}, refit_R2={r['refit_R2']}")
    anc = load_csv("anchor.csv")[0]
    print(f"  888354 anchor: full-archive={anc['full_minus_archive_s']}s, shift_cycles={anc['shift_cycles']}")

    # Verify negative control: shifting gaia-5 C strictly above bh-al (~5.312) fails
    assert not exact_joint("-5.44008807", "-5.44000122", "-26.74337017", "-0.12797007", "5.77641400", "10.22358600")
    print("  negative control (shifting gaia-5 C strictly above B-A): caught (False)")

    print("\nALL INDEPENDENT CHECKS PASSED.")


if __name__ == "__main__":
    main()
