"""Independent static audit and exact rational verification of
crystals/20261226-125349-gavinnull-633b (LJWitness.lean).

Uses Python standard library only. Does NOT invoke Lean or author check.py.
Usage: python verify_lj_witness.py path/to/LJWitness.lean
"""
from decimal import Decimal, getcontext
from fractions import Fraction as F
import math
import re
import sys

getcontext().prec = 50
sys.set_int_max_str_digits(20000)


def build_fcc_shells(q_max):
    limit = math.isqrt(2 * q_max)
    shell_counts = {}
    pts = []
    for a in range(-limit, limit + 1):
        aa = a * a
        for b in range(-limit, limit + 1):
            rem = 2 * q_max - aa - b * b
            if rem < 0:
                continue
            cm = math.isqrt(rem)
            for c in range(-cm, cm + 1):
                if (a + b + c) % 2 != 0:
                    continue
                n2 = aa + b * b + c * c
                if 2 <= n2 <= 2 * q_max:
                    assert n2 % 2 == 0
                    q = n2 // 2
                    shell_counts[q] = shell_counts.get(q, 0) + 1
                    pts.append((a, b, c, q))
    assert len(pts) == len(set((a, b, c) for a, b, c, _ in pts)), "Duplicate label"
    return sorted(shell_counts.keys()), shell_counts, pts


def compute_mults(shells):
    m = {}
    for q in shells:
        if q == 1:
            m[q] = F(1)
        else:
            best = F(0)
            for p, mp in m.items():
                if (q - p - 1) ** 2 <= 4 * p:
                    cand = mp * F(q - p - 1, q - p + 1)
                    if cand > best:
                        best = cand
            m[q] = best
    return m


def lj_pair_from_r2(r2_frac):
    inv = F(1, 1) / r2_frac
    inv3 = inv * inv * inv
    return inv3 * inv3 - 2 * inv3


def unpack_gp(T_int, q):
    return ((T_int >> (128 * q)) & ((1 << 128) - 1)) - (1 << 127)


def parse_lean_defs(text):
    out = {}
    for idx in (1, 2, 3):
        dm = re.search(rf"def D{idx}\s*:\s*Nat\s*:=\s*(\d+)", text)
        km = re.search(rf"def kL{idx}\s*:\s*List \(Nat × Int\)\s*:=\s*(\[[^\]]+\])", text)
        tm = re.search(rf"def thr{idx}\s*:\s*Int\s*:=\s*(\d+)", text)
        pm = re.search(rf"def T{idx}\s*:\s*Nat\s*:=\s*(\d+)", text)
        assert dm and km and tm and pm, f"Missing defs for witness {idx}"
        pairs = [(int(a), int(b)) for a, b in re.findall(r"\((\d+),\s*(\d+)\)", km.group(1))]
        out[idx] = {
            "D": int(dm.group(1)),
            "kL": pairs,
            "thr": int(tm.group(1)),
            "T": int(pm.group(1)),
        }
    return out


def strip_lean_comments(text):
    text = re.sub(r"/-.*?-/", "", text, flags=re.S)
    text = re.sub(r"--[^\n]*", "", text)
    return text


def static_audit(text):
    code = strip_lean_comments(text)
    checks = {
        "import": bool(re.search(r"^\s*import\b", code, re.M)),
        "sorry": bool(re.search(r"\bsorry\b", code)),
        "native_decide": bool(re.search(r"\bnative_decide\b", code)),
        "axiom_decl": bool(re.search(r"^\s*axiom\b", code, re.M)),
        "unsafe": bool(re.search(r"\bunsafe\b", code)),
        "partial": bool(re.search(r"\bpartial\b", code)),
        "implemented_by": bool(re.search(r"\bimplemented_by\b", code)),
        "extern": bool(re.search(r"\bextern\b", code)),
        "admit": bool(re.search(r"\badmit\b", code)),
    }
    return checks


def main():
    path = sys.argv[1]
    text = open(path, encoding="utf-8").read()

    print("=== 1. Static audit of LJWitness.lean ===")
    flags = static_audit(text)
    for k, v in flags.items():
        print(f"  {k:16s}: {'FOUND' if v else 'none'}")
    assert not any(flags.values()), f"Unexpected keyword found: {flags}"
    n_kernel = len(re.findall(r"decide \+kernel", text))
    n_print_ax = len(re.findall(r"^#print axioms ", text, re.M))
    print(f"  decide +kernel occurrences: {n_kernel}")
    print(f"  #print axioms lines       : {n_print_ax}")

    defs = parse_lean_defs(text)
    specs = [
        (1, 15, F(972, 1000), F(21, 1000)),
        (2, 220, F(981, 1000), F(13, 1000)),
        (3, 220, F(970, 1000), F(23, 1000)),
    ]

    scale_c = 10 ** 30
    b_limit = -17234 * (10 ** 27)
    ub_frac = F(-8617, 1000)

    for idx, q_max, d0, h in specs:
        print(f"\n=== 2.{idx}. Witness W{idx}: Q={q_max}, d0={d0}, h={h} ===")
        shells, counts, pts = build_fcc_shells(q_max)
        mults = compute_mults(shells)
        d_val = defs[idx]["D"]
        kL = defs[idx]["kL"]
        thr = defs[idx]["thr"]
        T_int = defs[idx]["T"]

        assert [q for q, _ in kL] == shells, "Shell list mismatch"
        k_map = dict(kL)
        for q in shells:
            lam_q = d0 + h * mults[q]
            assert F(k_map[q]) == d_val * lam_q, f"k_q mismatch at q={q}"
        exp_thr = 2 * (d_val * d0) ** 2
        assert F(thr) == exp_thr, "thr mismatch"
        print(f"  shells={len(shells)}, neighbours={len(pts)}, D={d_val}")
        print(f"  k_q == D*lam_q exact: True | thr == 2*(D*d0)^2 exact: True")

        # Centre distance check
        min_centre_r2 = min(F(k_map[q] ** 2 * 2 * q, 2 * d_val ** 2) for q in shells)
        assert min_centre_r2 >= d0 * d0
        print(f"  min centre r^2 = {min_centre_r2} ({float(min_centre_r2):.9f}) >= d0^2 ({d0*d0})")

        # Shell-pair Cauchy-Schwarz lower bound
        min_pair_n2 = None
        for i, p in enumerate(shells):
            kp = k_map[p]
            for q in shells[i:]:
                kq = k_map[q]
                r = math.isqrt(4 * p * q)
                assert 4 * p * q < (r + 1) ** 2
                dot_ub = min(p + q - 1, r)
                lb = 2 * (kp * kp * p + kq * kq * q - kp * kq * dot_ub)
                if min_pair_n2 is None or lb < min_pair_n2:
                    min_pair_n2 = lb
        min_pair_r2 = F(min_pair_n2, 2 * d_val * d_val)
        assert min_pair_n2 >= thr
        print(f"  shell-pair LB r^2 = {min_pair_r2} ({float(min_pair_r2):.9f}) >= d0^2 ({float(d0*d0):.9f}): True")

        # Packed certificate table verification & energy bound
        g_sum = 0
        exact_s_half = F(0) if idx == 1 else Decimal(0)
        for q in shells:
            r2 = F(k_map[q] ** 2 * q, d_val ** 2)
            wq = lj_pair_from_r2(r2)
            gq = unpack_gp(T_int, q)
            assert wq * scale_c <= gq, f"Packed G_{q} below 10^30 * W_{q}"
            g_sum += counts[q] * gq
            if idx == 1:
                exact_s_half += counts[q] * wq / 2
            else:
                exact_s_half += Decimal(counts[q]) * (Decimal(wq.numerator) / Decimal(wq.denominator)) / 2
        assert g_sum < b_limit
        assert F(b_limit) <= 2 * ub_frac * scale_c
        print(f"  packed G_q >= 10^30*W_q all shells: True | Bsum < -17234e27: True")
        if idx == 1:
            lo_br = F(-8622577232132, 10 ** 12)
            hi_br = F(-8622577232131, 10 ** 12)
            assert lo_br < exact_s_half < hi_br
            print(f"  exact S/2 = {float(exact_s_half):.14f} (in W1 bracket: True)")
        else:
            print(f"  50-digit S/2 = {exact_s_half:.14f} (< -8.617: {exact_s_half < Decimal('-8.617')})")

        # Brute-force all pairs for W1
        if idx == 1:
            scaled = [(k_map[q] * a, k_map[q] * b, k_map[q] * c) for a, b, c, q in pts]
            # Count centre + neighbour pairs
            direct_min = None
            eq_d0_count = 0
            n_pairs = 0
            for x, y, z in scaled:
                d2 = x * x + y * y + z * z
                n_pairs += 1
                if direct_min is None or d2 < direct_min:
                    direct_min = d2
                if d2 == thr:
                    eq_d0_count += 1
            for i in range(len(scaled)):
                x1, y1, z1 = scaled[i]
                for j in range(i + 1, len(scaled)):
                    x2, y2, z2 = scaled[j]
                    dx, dy, dz = x1 - x2, y1 - y2, z1 - z2
                    d2 = dx * dx + dy * dy + dz * dz
                    n_pairs += 1
                    if d2 < direct_min:
                        direct_min = d2
                    if d2 == thr:
                        eq_d0_count += 1
            assert n_pairs == 369 * 368 // 2
            print(f"  W1 brute force: {n_pairs} pairs, min r^2 = {F(direct_min, 2*d_val*d_val)}, count==d0: {eq_d0_count}")

            print("\n=== 3. Negative controls matching Neg.lean ===")
            thr_bad = 680258476872  # 2 * (600000 * 0.97201)^2
            assert direct_min < thr_bad
            print(f"  neg_pairs (d >= 0.97201): FAIL as expected (min={direct_min} < {thr_bad})")
            assert not (exact_s_half < F(-86226, 10000))
            print(f"  neg_energy (S/2 < -8.6226): FAIL as expected (exact S/2={float(exact_s_half):.12f})")
            assert F(595801) != d_val * (d0 + h * mults[1])
            print(f"  neg_table (k_1 = 595801): FAIL as expected (expected {d_val * (d0 + h * mults[1])})")


if __name__ == "__main__":
    main()
