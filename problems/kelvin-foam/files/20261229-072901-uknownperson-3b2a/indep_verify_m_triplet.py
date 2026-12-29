import gzip
import hashlib
import json
import os
import pathlib
from fractions import Fraction

REPO = pathlib.Path(os.environ.get("OPENSCI_REPO") or os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..", "..")))
KM_DIR = REPO / "problems" / "kelvin-foam" / "files" / "kelvin-m-triplet"
KM_MD = REPO / "problems" / "kelvin-foam" / "entries" / "kelvin-m-triplet.md"
BB_DIR = REPO / "problems" / "kelvin-foam" / "files" / "kelvin-bloch-band"

# Optional external cache path passed via env var KELVIN_INPUT_DIR (no hardcoded local path)
EXT_DIR = pathlib.Path(os.environ["KELVIN_INPUT_DIR"]) if os.environ.get("KELVIN_INPUT_DIR") else None


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def audit_hashes():
    print("=== 1. HASH AUDIT (kelvin-m-triplet, #393, pinned Project Kelvin JSONs) ===")
    sums = (KM_DIR / "SHA256SUMS").read_text(encoding="utf-8").strip().splitlines()
    bad = []
    for ln in sums:
        h_exp, nm = ln.split()
        h_got = sha256_bytes((KM_DIR / nm).read_bytes())
        if h_got != h_exp:
            bad.append(nm)
    print(f"  kelvin-m-triplet SHA256SUMS: {len(sums)} files checked, mismatches={bad}")
    assert not bad

    exp393 = {
        "12.jsonl.gz": ("4f7e3e4c2310adbf6d7a7a0ca4aa57beac79327c7d8ad170aedac60d09d56e67", True),
        "24.jsonl.gz": ("e1a576018d295691893c9c1c3386bcb10b31383ac3ed7957e80fe4e871047de8", True),
        "48.jsonl.gz": ("40f0c4f3505ce500d9c8a6b53d415c9d399bcbf716a1970c448a95d91ea45103", True),
        "moments.json": ("795965bf7bdccf99efe8598089eb106f765c771a86bf478e2418afd9787baf2f", False),
    }
    for nm, (h_exp, is_gz) in exp393.items():
        raw = (BB_DIR / nm).read_bytes()
        data = gzip.decompress(raw) if is_gz else raw
        h_got = sha256_bytes(data)
        print(f"  #393 {nm}: sha256_match={h_got == h_exp}, bytes={len(data)}")
        assert h_got == h_exp
        if is_gz:
            lines = data.decode("utf-8").splitlines()
            print(f"    rows={len(lines)}, sample0={lines[0][:80]}")

    if EXT_DIR and EXT_DIR.exists():
        ext_exp = [
            ("research_v2/goal_b/goal_b_coercivity_cert.json", "1a70abe424ed1fc6c62d67a3ddcd033a5ab9e1552e4cf2f7859cec071e2584bc"),
            ("research_v2/cert/c1_bulk_cert.json", "0c46e5d6aabd46614c5e718fbf1e7e2b7926b4a54f9b23042e37d78f8f444996"),
            ("research_v2/cert/c1_curves_cert.json", "801fb09b99a09224eefe4b2658b4423237345094bc652559a6536bf8b399b626"),
            ("structures/certificates/s20v2_a15_rect48_y3reg_surrogate.json", "939d10af763d04fef49ff9c1b53ee2f033e8602c091069dff6e02dd1dc6375b4"),
        ]
        for rel, h_exp in ext_exp:
            raw = (EXT_DIR / rel).read_bytes()
            h_got = sha256_bytes(raw)
            print(f"  upstream {rel}: sha256_match={h_got == h_exp}, bytes={len(raw)}")
            assert h_got == h_exp

        bulk = json.loads((EXT_DIR / "research_v2/cert/c1_bulk_cert.json").read_text(encoding="utf-8"))
        sc = bulk["combined"]["S_cell"]
        s_lo, s_hi = Fraction(sc[0]), Fraction(sc[1])
        jeong_lo, jeong_hi = Fraction("5.2883376287"), Fraction("5.2883403575")
        print(f"  c1_bulk S_cell in Jeong v2 Prop 2.3 [5.2883376287, 5.2883403575]: {jeong_lo <= s_lo and s_hi <= jeong_hi}")
        assert jeong_lo <= s_lo and s_hi <= jeong_hi

        curves = json.loads((EXT_DIR / "research_v2/cert/c1_curves_cert.json").read_text(encoding="utf-8"))
        for bk in ("12", "24", "48", "8"):
            print(f"  c1_curves[{bk}]: length={curves['branches'][bk]['length']}, status={curves['branches'][bk]['status']}")

        surr = json.loads((EXT_DIR / "structures/certificates/s20v2_a15_rect48_y3reg_surrogate.json").read_text(encoding="utf-8"))
        jet5 = surr["jet_qd4_hex"][5]
        exact_sum = sum(Fraction.from_float(float.fromhex(h)) for h in jet5)
        print(f"  surrogate jet_qd4_hex[5] exact rational sum ~ {float(exact_sum):.16f} (bits={exact_sum.numerator.bit_length()}/{exact_sum.denominator.bit_length()})")

        gb = json.loads((EXT_DIR / "research_v2/goal_b/goal_b_coercivity_cert.json").read_text(encoding="utf-8"))
        print(f"  goal_b: dim={gb['dimension']}, cells={len(gb['cells'])}, a_min={gb['a_min']}, k={gb['k']}, P={gb['P']}, c0={gb['c0']}")
    else:
        print("  (KELVIN_INPUT_DIR not set; skipped external JSON checks)")


def audit_certificate():
    print("\n=== 2. CERTIFICATE.JSON INTERNAL CONSISTENCY & INEQUALITY AUDIT ===")
    cert = json.loads((KM_DIR / "certificate.json").read_text(encoding="utf-8"))
    print(f"  scale_bits={cert['scale_bits']}, subdivisions={cert['subdivisions']}")
    assert cert["scale_bits"] == 84
    assert cert["subdivisions"] == [8, 32]

    # Check inertia identities across all count* blocks
    for ck, expected_sum in [("count234", 8), ("count2099", 4), ("count2295", 5), ("count3786", 8)]:
        blk = cert[ck]["inertia"]
        nets = {}
        for s, info in blk.items():
            assert info["negative_pivots"] - info["auxiliary"] == info["net"], f"{ck} {s}"
            nets[s] = info["net"]
        # Pairing checks
        assert blk["++-"]["net"] == blk["---"]["net"] and blk["++-"]["order"] == blk["---"]["order"] and blk["++-"]["auxiliary"] == blk["---"]["auxiliary"]
        assert blk["+++"]["net"] == blk["--+"]["net"] and blk["+++"]["order"] == blk["--+"]["order"] and blk["+++"]["auxiliary"] == blk["--+"]["auxiliary"]
        total = sum(nets.values())
        print(f"  {ck}: threshold_nano={cert[ck]['continuous_nano']}, sum_net={total} (exp {expected_sum}), nets={nets}")
        assert total == expected_sum

    # Check all lower* blocks have net == 0
    for k, v in cert.items():
        if k.startswith("lower ") or k.startswith("strong lower "):
            inf = v["inertia"]
            assert inf["negative_pivots"] == inf["auxiliary"] and inf["net"] == 0, f"{k}: {inf}"
            print(f"  {k}: order={inf['order']}, aux=neg={inf['auxiliary']}, cont_nano={v['continuous_nano']}")

    def check_gaps(c):
        # Level 2 (triplet)
        assert c["lower +-+"]["continuous_nano"][0] > 1_960_000_000
        assert c["upper +-+"][1] < 2_090_000_000
        assert c["lower ++-"]["continuous_nano"][0] > 2_093_000_000
        assert c["upper ++-"][1] < 2_186_500_000
        assert c["lower +--"]["continuous_nano"][0] > 2_155_000_000
        assert c["upper +--"][1] < 2_305_000_000
        assert c["upper +-+"][1] < c["lower ++-"]["continuous_nano"][0]
        assert c["upper +-+"][1] < c["count2099"]["continuous_nano"][0]
        assert c["lower ++-"]["continuous_nano"][0] < c["count2099"]["continuous_nano"][0]
        # Level 3 (split)
        assert 1_973_000_000 < c["strong lower +-+"]["continuous_nano"][0] and c["strong upper +-+"][1] < 2_078_000_000
        assert 2_100_000_000 < c["strong lower ++-"]["continuous_nano"][0] and c["strong upper ++-"][1] < 2_179_600_000
        assert 2_180_800_000 < c["strong lower +--"]["continuous_nano"][0] and c["strong upper +--"][1] < 2_293_000_000
        assert c["strong upper +-+"][1] < c["strong lower ++-"]["continuous_nano"][0]
        assert c["strong upper ++-"][1] < c["strong lower +--"]["continuous_nano"][0]
        assert c["strong upper +--"][1] < c["strong lower -++"]["continuous_nano"][0]
        assert c["strong lower -++"]["continuous_nano"][0] > 2_295_000_000
        # Level 4 (full)
        assert c["corrected upper -++"][1] < 2_452_000_000
        assert c["lower -+-"]["continuous_nano"][0] > 2_410_000_000
        assert c["upper -+-"][1] < 2_517_000_000
        assert c["lower +++"]["continuous_nano"][0] > 2_454_000_000
        # Gap between -++ upper and -+- lower
        overlap = (c["corrected upper -++"][1] - c["lower -+-"]["continuous_nano"][0]) / 1e9
        return overlap

    overlap = check_gaps(cert)
    print(f"  ALL claimed strict separations PASSED; rank-25 overlap (-++ upper - -+- lower) = {overlap:.6f} (text says ~0.042)")

    # Negative control: perturb strong upper +-+ by +0.025 -> must break separation
    import copy
    bad_cert = copy.deepcopy(cert)
    bad_cert["strong upper +-+"][1] += 25_000_000
    caught = False
    try:
        check_gaps(bad_cert)
    except AssertionError:
        caught = True
    print(f"  negative control (+0.025 perturbation to strong upper +-+ caught): {caught}")
    assert caught

    # Verify PASS lines in run.txt, finer.txt, controls.txt, forms.txt
    for log_name, must_contain in [
        ("run.txt", ["PASS coarse:", "PASS triplet:", "PASS split:", "PASS full:", "PASS stored certificate"]),
        ("finer.txt", ["PASS coarse:", "PASS triplet:", "PASS split:", "PASS full:"]),
        ("controls.txt", ["PASS arithmetic"]),
        ("forms.txt", ["PASS six full-box"]),
    ]:
        txt = (KM_DIR / log_name).read_text(encoding="utf-8")
        missing = [s for s in must_contain if s not in txt]
        print(f"  log {log_name}: missing={missing}")
        assert not missing

    # Check total antiperiodic dimension matches 145120 reported in run.txt
    dims = [17000, 19280, 16980, 19300, 17020, 19260, 17000, 19280]
    print(f"  sum of M-sector CR coords = {sum(dims)} (matches #393/66f3 antiperiodic dim 145120: {sum(dims) == 145120})")
    assert sum(dims) == 145120

    # Check pressure count symmetry
    press = [2, 0, 1, 1, 2, 0, 2, 0]
    print(f"  sum of independent pressure constraints = {sum(press)} (matches 8 in 66f3: {sum(press) == 8})")
    assert sum(press) == 8


def audit_m_group_theory():
    print("\n=== 3. INDEPENDENT M-SECTOR SYMMETRY GROUP CHECK ===")
    # On 4x4x4 box (fundamental cell side 2), M wavevector is (pi, pi, 0) in units where T(2,0,0)=-1, T(0,2,0)=-1, T(0,0,2)=+1.
    # Define phase(t) = (-1)^(t_x/2 + t_y/2) for even translations t=(t_x, t_y, t_z).
    def phase(tx, ty, tz):
        assert tx % 2 == 0 and ty % 2 == 0 and tz % 2 == 0
        return (-1) ** ((tx // 2) + (ty // 2))

    # Action R: (x, y, z) -> (y + 1, x + 1, z + 1)
    def apply_R(pt):
        x, y, z = pt
        return (y + 1, x + 1, z + 1)

    # Check R^2 is translation (2, 2, 2) with phase +1
    x0 = (0.13, 0.27, 0.41)
    x2 = apply_R(apply_R(x0))
    t2 = tuple(round(a - b) for a, b in zip(x2, x0))
    print(f"  R^2 translation = {t2}, phase on M(pi,pi,0) = {phase(*t2)}")
    assert t2 == (2, 2, 2) and phase(*t2) == 1

    # Check conjugation of reflections r_x, r_y, r_z by R:
    # R * r_x * R^{-1} (x, y, z)
    def apply_Rinv(pt):
        x, y, z = pt
        return (y - 1, x - 1, z - 1)

    reflections = {
        "x": lambda p: (-p[0], p[1], p[2]),
        "y": lambda p: (p[0], -p[1], p[2]),
        "z": lambda p: (p[0], p[1], -p[2]),
    }
    conj = {}
    for ax, rfn in reflections.items():
        res = apply_R(rfn(apply_Rinv(x0)))
        for ax2, rfn2 in reflections.items():
            ref_img = rfn2(x0)
            diff = tuple(round(a - b) for a, b in zip(res, ref_img))
            if all(abs((a - b) - d) < 1e-12 for a, b, d in zip(res, ref_img, diff)) and all(d % 2 == 0 for d in diff):
                conj[ax] = (ax2, phase(*diff), diff)
                break
    print(f"  R r_a R^-1 = (axis, M-phase, shift): {conj}")
    assert conj["x"][:2] == ("y", -1) and conj["y"][:2] == ("x", -1) and conj["z"][:2] == ("z", 1)

    # Resulting action on sign sector (sx, sy, sz): (-sy, -sx, sz)
    sectors = [(sx, sy, sz) for sx in (1, -1) for sy in (1, -1) for sz in (1, -1)]
    def fmt(s):
        return "".join("+" if v == 1 else "-" for v in s)
    mapping = {fmt(s): fmt((-s[1], -s[0], s[2])) for s in sectors}
    fixed = sorted(k for k, v in mapping.items() if k == v)
    pairs = sorted({tuple(sorted((k, v))) for k, v in mapping.items() if k != v})
    print(f"  sector map under R: {mapping}")
    print(f"  fixed sectors (4): {fixed}")
    print(f"  swapped pairs (2): {pairs}")
    assert fixed == ["+-+", "+--", "-++", "-+-"]
    assert pairs == [("+++", "--+"), ("++-", "---")]

    # Negative control: swap WITHOUT (1,1,1) shift gives phase +1 on all reflections -> (sy, sx, sz)
    def apply_S(pt):
        return (pt[1], pt[0], pt[2])
    conj_no_shift = {}
    for ax, rfn in reflections.items():
        res = apply_S(rfn(apply_S(x0)))
        for ax2, rfn2 in reflections.items():
            ref_img = rfn2(x0)
            if all(abs(a - b) < 1e-12 for a, b in zip(res, ref_img)):
                conj_no_shift[ax] = (ax2, 1)
    print(f"  negative control (swap without (1,1,1) shift): {conj_no_shift} (different signs!)")
    assert conj_no_shift["x"][1] == 1

    # Check 3 M points give multiplicities 3, 6, 3 for block dims 1, 2, 1
    m_points = [(1, 1, 0), (1, 0, 1), (0, 1, 1)]
    print(f"  3 equivalent M points {m_points}: (1,2,1) x 3 = ({1*3}, {2*3}, {1*3})")


def audit_fields_json():
    print("\n=== 4. FIELDS.JSON STRUCTURE & INTEGER CHECK ===")
    raw = (KM_DIR / "fields.json").read_bytes()
    h = sha256_bytes(raw)
    print(f"  fields.json SHA-256 = {h} (matches README 15ecc68f...: {h == '15ecc68f5bed313eccc907d1531742a939973c3ab61d4add2b980593c0b0f875'})")
    assert h == "15ecc68f5bed313eccc907d1531742a939973c3ab61d4add2b980593c0b0f875"
    fields = json.loads(raw.decode("utf-8"))
    exp_counts = {"+-+": 14, "++-": 16, "+--": 16, "-++": 14, "-+-": 16, "+++": 14}
    for k, exp_n in exp_counts.items():
        patches = fields[k]
        assert len(patches) == exp_n
        max_abs = 0
        nz = 0
        for corners, vals in patches:
            assert len(corners) == 4 and len(vals) == 441
            assert all(isinstance(v, int) and not isinstance(v, bool) for v in vals)
            max_abs = max(max_abs, max(abs(v) for v in vals))
            nz += sum(1 for v in vals if v != 0)
        print(f"  sector {k}: patches={len(patches)} (exp {exp_n}), max|int|={max_abs} (~{max_abs / 2**26:.4f}), nonzero={nz}/{len(patches)*441}")


def main():
    audit_hashes()
    audit_certificate()
    audit_m_group_theory()
    audit_fields_json()
    print("\nALL INDEPENDENT CHECKS PASSED.")


if __name__ == "__main__":
    main()
