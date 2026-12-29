"""Independent verification script for OpenSciLang pool/legacy-665a0d156ad9.

Verifies pinned Ephemeral6/OpenSciLang@dea53ea70f3f1f57a81ec39327fe5f5a7d858c6b
files (read-only over HTTPS), archived Rattle evidence logs/receipts, exact
bit-width/signedness/k-chain overflow counts, 2-tier mutation matrix, and
u8-narrowed associativity failure closed forms. No Rattle/AnTT compiler is run,
and no author-supplied script is executed.
"""

from __future__ import annotations

from fractions import Fraction
import hashlib
import json
import re
import urllib.request

COMMIT = "dea53ea70f3f1f57a81ec39327fe5f5a7d858c6b"
RAW_BASE = f"https://raw.githubusercontent.com/Ephemeral6/OpenSciLang/{COMMIT}/"
TREE_API = f"https://api.github.com/repos/Ephemeral6/OpenSciLang/git/trees/{COMMIT}?recursive=1"
RATTLE_PIN = "3237c1496bb7566637d2bacf51c67d8c984d4e56"
COMPILER_SHA = "f33002fbf311d44a0c1d4df229dbcbed5bdb06e401a992fb12f615fdc35747e0"


def fetch(url: str) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": "OpenSciLang-independent-verifier"})
    with urllib.request.urlopen(req, timeout=20) as resp:
        return resp.read()


def sha256(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def check_regime1() -> dict:
    files = {
        "kernel/BUILD.bazel": ("cacc0576dc42609d4d76a9a02c4e761f85eef669614897f3f90fac7b928a7855", 108, 6),
        "kernel/src/lib.rt": ("846fc29b8534a4889ab7d8784dfd9b2135a921cc5dfcf7e20dbb2b03f808d4a8", 721, 26),
        "kernel/specs/Lib.antt": ("805708ce5b9df086a9c15ea424ecbcecf0d92f73de6eb08c56776dfce9683c58", 339, 11),
        "kernel/proofs/Lib.antt": ("74d5b277964d0a149ae8aaff3fe1f137af3eabb88125f25586f8f5fbaccb36e8", 856, 19),
        "kernel/verify.py": ("220965deebb7707afccc963d96c448e83e51738f8ac9ed52b604000d01d6a640", 3030, 73),
        "kernel/negative_control.py": ("f88c7efef55f56ad2e8b476004c94409fdd8c4165e5e7629ba764ea68c38655e", 5489, 134),
        "kernel/audit.py": ("913fae6f2196ed7809a6dbb509acdccac7499f084f6c3335de6a59603e6a4eeb", 4687, 115),
        "tools/check_circuit.py": ("c5ee37d879c38dd354f3807a34afe9c6bbdcf913c823cc052f909e4cf7e4e388", 2520, 73),
    }
    file_results = {}
    cache = {}
    for path, (exp_sha, exp_bytes, exp_lines) in files.items():
        data = fetch(RAW_BASE + path)
        cache[path] = data
        got_sha = sha256(data)
        got_lines = len(data.decode("utf-8").splitlines())
        file_results[path] = {
            "sha256_match": got_sha == exp_sha,
            "sha256_prefix": got_sha[:16],
            "bytes": len(data),
            "bytes_match_claimed": len(data) == exp_bytes,
            "lines": got_lines,
            "lines_match_claimed": got_lines == exp_lines,
        }

    # Check additional evidence files
    ev_files = [
        ("evidence/rattle/20261219T083506Z/receipt.json", "9340ff76"),
        ("evidence/rattle/20261219T083506Z/verify.log.txt", "7f826714"),
        ("evidence/rattle/20261219T083506Z/library.sha256", "69a42022"),
        ("evidence/rattle/20261219T083506Z/bootstrap.sha256", "23b1563c"),
        ("evidence/rattle/20261219T083506Z/bootstrap.public.txt", "dbd4a9d6"),
        ("evidence/rattle/20261219T083506Z/control/report.json", "fe9b1f98"),
        ("evidence/rattle/20261219T083506Z/control/mutant.rt", "a66cf230"),
        ("evidence/rattle/20261219T083506Z/control/negative.stderr.public.txt", "c3514ec8"),
        ("evidence/rattle/circuit14/diagnostics/D0.txt", "0e6d3796"),
        ("evidence/rattle/circuit14/diagnostics/N1.txt", "cb88c790"),
        ("evidence/rattle/circuit14/diagnostics/N2.txt", "f1d7f976"),
        ("evidence/rattle/circuit14/diagnostics/N3.txt", "591d1799"),
        ("evidence/rattle/circuit14/library/receipt.json", "aa878ec4"),
        ("evidence/rattle/circuit14/cold/library/receipt.json", "aa878ec4"),
        ("evidence/rattle/20261219T150019Z-cross-host/library/receipt.json", "aa878ec4"),
        ("evidence/rattle/github-source/library.json", "d6965bd1"),
        ("evidence/rattle/kernel-vacuity/report.json", "5f9b8712"),
        ("evidence/rattle/kernel-vacuity/B0_strengthened_true/proofs/Lib.antt", "4594ad5f"),
        ("evidence/rattle/spring-classics/receipt.json", "fbf834f4"),
        ("kernel/spring/proofs/Lib.antt", "ccc700ce"),
        ("evidence/rattle/kernel-review/recheck.json", None),
    ]
    ev_results = {}
    for path, exp_pref in ev_files:
        data = fetch(RAW_BASE + path)
        cache[path] = data
        got = sha256(data)
        ev_results[path] = {
            "sha256_prefix": got[:16],
            "bytes": len(data),
            "prefix_match": (exp_pref is None) or got.startswith(exp_pref),
        }

    # Verify receipts
    receipt_paths = [
        "evidence/rattle/20261219T083506Z/receipt.json",
        "evidence/rattle/circuit14/library/receipt.json",
        "evidence/rattle/circuit14/cold/library/receipt.json",
        "evidence/rattle/20261219T150019Z-cross-host/library/receipt.json",
        "evidence/rattle/github-source/library.json",
    ]
    exp_inputs = {k.removeprefix("kernel/"): v[0] for k, v in files.items() if k in {
        "kernel/BUILD.bazel", "kernel/src/lib.rt", "kernel/specs/Lib.antt", "kernel/proofs/Lib.antt"
    }}
    receipt_checks = {}
    for rp in receipt_paths:
        rec = json.loads(cache[rp].decode("utf-8"))
        receipt_checks[rp] = {
            "event_ok": rec.get("event") == "local_library_build_passed",
            "rattle_pin_ok": rec.get("rattle") == RATTLE_PIN,
            "compiler_ok": rec.get("compiler_sha256") == COMPILER_SHA,
            "inputs_ok": rec.get("inputs_sha256") == exp_inputs,
            "bazel_version": rec.get("bazel") or rec.get("bazel_version"),
        }

    # Line checks
    d0_lines = cache["evidence/rattle/circuit14/diagnostics/D0.txt"].decode("utf-8").splitlines()
    boot_lines = cache["evidence/rattle/20261219T083506Z/bootstrap.public.txt"].decode("utf-8").splitlines()
    libsha_lines = cache["evidence/rattle/20261219T083506Z/library.sha256"].decode("utf-8").splitlines()
    vlog = cache["evidence/rattle/20261219T083506Z/verify.log.txt"].decode("utf-8")
    spring_lines = cache["kernel/spring/proofs/Lib.antt"].decode("utf-8").splitlines()
    proofs_lines = cache["kernel/proofs/Lib.antt"].decode("utf-8").splitlines()
    b0_lines = cache["evidence/rattle/kernel-vacuity/B0_strengthened_true/proofs/Lib.antt"].decode("utf-8").splitlines()
    nc_text = cache["kernel/negative_control.py"].decode("utf-8")
    recheck = json.loads(cache["evidence/rattle/kernel-review/recheck.json"].decode("utf-8"))

    # Find exact line numbers
    def find_line(lines, substr):
        return [i + 1 for i, ln in enumerate(lines) if substr in ln]

    # Check github tree for all .rt files under evidence/rattle/
    tree = json.loads(fetch(TREE_API).decode("utf-8"))
    rt_files = [
        item["path"] for item in tree["tree"]
        if item["type"] == "blob" and item["path"].startswith("evidence/rattle/") and item["path"].endswith(".rt")
    ]
    orig_rt_lines = cache["kernel/src/lib.rt"].decode("utf-8").splitlines()
    series_mutants = []
    for rtp in rt_files:
        text = fetch(RAW_BASE + rtp).decode("utf-8")
        lines = text.splitlines()
        if any("pub fn series(" in ln for ln in lines) and len(lines) >= 9 and lines[8] != orig_rt_lines[8]:
            spec_cand = rtp.rsplit("/", 2)[0] + "/specs/Lib.antt"
            spec_same = True
            try:
                spec_bytes = fetch(RAW_BASE + spec_cand)
                spec_same = sha256(spec_bytes) == files["kernel/specs/Lib.antt"][0]
            except Exception:
                spec_same = False
            series_mutants.append({"path": rtp, "line9": lines[8].strip(), "spec_unchanged": spec_same})

    return {
        "pinned_files": file_results,
        "evidence_files": ev_results,
        "receipts": receipt_checks,
        "d0_markers": {
            "L18_args": d0_lines[17] if len(d0_lines) >= 18 else None,
            "L19_ranges": d0_lines[18] if len(d0_lines) >= 19 else None,
            "L20_cast1": d0_lines[19] if len(d0_lines) >= 20 else None,
            "L21_cast2": d0_lines[20] if len(d0_lines) >= 21 else None,
            "L22_add": d0_lines[21] if len(d0_lines) >= 22 else None,
            "L23_ret": d0_lines[22] if len(d0_lines) >= 23 else None,
            "L29_need": d0_lines[28] if len(d0_lines) >= 29 else None,
            "L64_range": d0_lines[63] if len(d0_lines) >= 64 else None,
            "total_goals_count": sum(1 for ln in d0_lines if ln.strip().startswith("goal ")),
        },
        "verify_log_axiom_mentions": len(re.findall(r"axiom", vlog, flags=re.I)),
        "verify_log_passed": "Build completed successfully" in vlog,
        "library_sha256_L7": libsha_lines[6] if len(libsha_lines) >= 7 else None,
        "bootstrap_lines": {
            "L47_native_ext": find_line(boot_lines, "3 native extension(s) enabled"),
            "L316_uncompiled": find_line(boot_lines, "11 functions aren't compiled"),
            "L1614_no_theorem": find_line(boot_lines, "The compiler is build/rattle, and no theorem covers it."),
        },
        "proofs_lib_L6": proofs_lines[5] if len(proofs_lines) >= 6 else None,
        "proofs_lib_axioms": len(re.findall(r"\b(axiom|postulate)\b", "\n".join(ln.split("--", 1)[0] for ln in proofs_lines))),
        "spring_L55_56": [spring_lines[54], spring_lines[55]] if len(spring_lines) >= 56 else None,
        "b0_L6": b0_lines[5] if len(b0_lines) >= 6 else None,
        "nc_has_only_circuit_mut": ('voltage(i, series(r1, r2))' in nc_text) and ('voltage(i, series(r1, r1))' in nc_text),
        "n1_n2_n3_headers": {
            "N1": cache["evidence/rattle/circuit14/diagnostics/N1.txt"].decode("utf-8").splitlines()[:5],
            "N2": cache["evidence/rattle/circuit14/diagnostics/N2.txt"].decode("utf-8").splitlines()[:5],
            "N3": cache["evidence/rattle/circuit14/diagnostics/N3.txt"].decode("utf-8").splitlines()[:5],
        },
        "recheck_kernels": len(recheck["kernels"]),
        "recheck_rejected_total": sum(len(k["rejected_by_theorem"]) for k in recheck["kernels"]),
        "evidence_rt_file_count": len(rt_files),
        "series_line9_mutants": series_mutants,
    }


def check_regime2() -> dict:
    # u8+u8 -> u16 and u8+u8 -> u8 exhaustive
    max_s = 0
    ov_u16 = 0
    ov_u8 = 0
    first_u8 = None
    for a in range(256):
        for b in range(256):
            s = a + b
            if s > max_s:
                max_s = s
            if s >= 65536:
                ov_u16 += 1
            if s >= 256:
                ov_u8 += 1
                if first_u8 is None:
                    first_u8 = (a, b, s & 0xFF, s)

    # Same-width closed forms
    same_width = {}
    for w in (8, 16, 32, 64):
        n = 1 << w
        ov = n * (n - 1) // 2
        tot = n * n
        same_width[f"u{w}"] = {
            "overflows": ov,
            "total": tot,
            "pct": f"{100 * ov / tot:.8f}%",
            "closed_form_match": Fraction(ov, tot) == Fraction(1, 2) - Fraction(1, 1 << (w + 1)),
        }

    # i8 exhaustive
    pos_ov = neg_ov = sym_ov = cancel_nz = neg_in = 0
    for a in range(-128, 128):
        for b in range(-128, 128):
            s = a + b
            if s > 127:
                pos_ov += 1
            elif s < -128:
                neg_ov += 1
            if -127 <= a <= 127 and -127 <= b <= 127 and (s > 127 or s < -128):
                sym_ov += 1
            if a != 0 and b != 0 and s == 0:
                cancel_nz += 1
            if a < 0 or b < 0:
                neg_in += 1

    # k-chain theorem
    k_chains = {}
    for w in (8, 16, 32, 64):
        cap = (1 << w) - 1
        k_max, rem = divmod(cap, 255)
        k_min = k_max + 1
        ov_sum = k_min * 255
        k_chains[f"u{w}"] = {
            "k_max": k_max,
            "rem": rem,
            "k_min": k_min,
            "ov_sum": ov_sum,
            "wrapped": ov_sum % (1 << w),
        }

    return {
        "u8_u16_ov": ov_u16,
        "max_sum": max_s,
        "bits": max_s.bit_length(),
        "unused_u16_states": 65536 - (max_s + 1),
        "unused_pct": round(100 * (65536 - 511) / 65536, 4),
        "headroom_vs_max_pct": round(100 * (65535 - 510) / 65535, 4),
        "slack": str(Fraction(65535, 510)),
        "u8_u8_ov": ov_u8,
        "u8_u8_pct": round(100 * ov_u8 / 65536, 6),
        "u8_u8_min": first_u8,
        "same_width": same_width,
        "i8": {
            "pos_ov": pos_ov,
            "neg_ov": neg_ov,
            "total_ov": pos_ov + neg_ov,
            "pct": 100 * (pos_ov + neg_ov) / 65536,
            "asym": neg_ov - pos_ov,
            "sym_127_ov": sym_ov,
            "sym_127_pct_65025": round(100 * sym_ov / 65025, 4),
            "sym_127_pct_65536": round(100 * sym_ov / 65536, 4),
            "neg_inputs": neg_in,
            "cancel_nz": cancel_nz,
        },
        "k_chains": k_chains,
        "u16_k258_voltage": {
            "true_V": 255 * 65790,
            "wrapped_V": 255 * 254,
            "loss_V": 255 * 65790 - 255 * 254,
            "rel_err_pct": round(100 * (254 - 65790) / 65790, 4),
        },
    }


def check_regime3() -> dict:
    mutants = {
        "r1+r1": lambda a, b: a + a,
        "r2+r2": lambda a, b: b + b,
        "r1*r2": lambda a, b: a * b,
        "r1|r2": lambda a, b: a | b,
        "r1^r2": lambda a, b: a ^ b,
        "max(r1,r2)": lambda a, b: a if a >= b else b,
        "wrap_u8": lambda a, b: (a + b) & 0xFF,
        "sat_u8": lambda a, b: min(a + b, 255),
        "r1+r2+1": lambda a, b: a + b + 1,
        "|r1-r2|": lambda a, b: abs(a - b),
    }
    tier_a = {}
    probe = (0, 1, 2, 15, 127, 128, 254, 255)
    for name, fn in mutants.items():
        fails = 0
        min_w = None
        le510 = comm = id0 = strict0 = ge_max = mono = True
        for a in range(256):
            for b in range(256):
                y = fn(a, b)
                if y != a + b:
                    fails += 1
                    if min_w is None:
                        min_w = (a, b, y, a + b)
                if y > 510:
                    le510 = False
                if y != fn(b, a):
                    comm = False
                if (y == 0) != (a == 0 and b == 0):
                    strict0 = False
                if y < (a if a >= b else b):
                    ge_max = False
                if (a < 255 and y > fn(a + 1, b)) or (b < 255 and y > fn(a, b + 1)):
                    mono = False
        id0 = all(fn(r, 0) == r and fn(0, r) == r for r in range(256))
        closed_u8 = all(0 <= fn(a, b) <= 255 for a in range(256) for b in range(256))
        assoc_u8 = closed_u8 and all(
            fn(fn(a, b), c) == fn(a, fn(b, c)) for a in probe for b in probe for c in probe
        )
        tier_a[name] = {
            "fails": fails,
            "pct": round(100 * fails / 65536, 4),
            "min_w": min_w,
            "f_255_255": fn(255, 255),
            "laws": [le510, comm, id0, strict0, ge_max, mono, assoc_u8],
        }

    # Tier B
    b2_true = Fraction(100, 1000) + Fraction(10, 1)
    b2_ratio_ohm = Fraction(110, 1) / b2_true
    b2_ratio_mohm = b2_true / Fraction(110, 1000)
    b3_par = Fraction(12 * 18, 12 + 18)
    b3_ratio = Fraction(30, 1) / b3_par
    am_hm_min = Fraction(4, 1)
    am_hm_max = Fraction(256 * 256, 255)
    for a in range(1, 256):
        for b in range(1, 256):
            r = Fraction((a + b) ** 2, a * b)
            if not (am_hm_min <= r <= am_hm_max):
                raise AssertionError(f"AM-HM failed at {a},{b}")

    return {
        "tier_a": tier_a,
        "b2_ohm_ratio": f"{b2_ratio_ohm} ({float(b2_ratio_ohm):.4f}x)",
        "b2_mohm_ratio": f"{b2_ratio_mohm} ({float(b2_ratio_mohm):.4f}x)",
        "b3_ratio": f"{b3_ratio} ({float(b3_ratio):.4f}x)",
        "b3_worst_u8_pos": f"{am_hm_max} ({float(am_hm_max):.4f}x)",
        "mul_agree_count": sum(1 for a in range(256) for b in range(256) if a * b == a + b),
        "bitor_agree_count": sum(1 for a in range(256) for b in range(256) if (a | b) == a + b),
    }


def check_regime4() -> dict:
    # Verify associativity failure closed forms exhaustively for W=2..5 (6 takes ~2s)
    cf_ok = {}
    for w in (2, 3, 4, 5, 6):
        n = 1 << w
        m = n - 1
        wf = sf = 0
        for a in range(n):
            for b in range(n):
                abw = (a + b) & m
                abs_ = m if a + b > m else a + b
                for c in range(n):
                    if abw + c != a + ((b + c) & m):
                        wf += 1
                    if abs_ + c != a + (m if b + c > m else b + c):
                        sf += 1
        cf_ok[f"W={w}"] = (wf == n * (n - 1) * (n + 1) // 3) and (sf == n * (n - 1) * (2 * n - 1) // 3)

    # Exact O(N) sum at W=8
    n = 256
    wf8 = sum(2 * b * (n - b) for b in range(n))
    sf8 = n**3 - sum((n - b) ** 2 + b for b in range(n))
    return {
        "closed_forms_W2_to_W6": cf_ok,
        "W8_wrap_fails": wf8,
        "W8_wrap_formula": n * (n - 1) * (n + 1) // 3,
        "W8_wrap_pct": round(100 * wf8 / n**3, 6),
        "W8_sat_fails": sf8,
        "W8_sat_formula": n * (n - 1) * (2 * n - 1) // 3,
        "W8_sat_pct": round(100 * sf8 / n**3, 6),
        "witness_wrap": (((0 + 1) & 255) + 255, 0 + ((1 + 255) & 255)),
        "witness_sat": (min(0 + 1, 255) + 255, 0 + min(1 + 255, 255)),
    }


def main() -> None:
    out = {
        "regime1": check_regime1(),
        "regime2": check_regime2(),
        "regime3": check_regime3(),
        "regime4": check_regime4(),
    }
    print(json.dumps(out, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
