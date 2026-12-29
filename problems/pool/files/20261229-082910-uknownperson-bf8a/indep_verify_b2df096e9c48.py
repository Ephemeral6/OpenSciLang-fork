#!/usr/bin/env python3
"""Independent verification for pool/legacy-b2df096e9c48 (circuit-proof/composed-goals).

1. Closed-form exact combinatorics + chunked NumPy cross-check (tiny RAM, <1 s CPU)
   for S1-S4, V1-V4, C1, and negative controls N1, N2, N3.
2. Live read-only GitHub API verification of:
   - Ephemeral6/OpenSciLang@17e8b0ea1f89a8081528e116fa7e8727eb46c19a kernel SHA-256s
   - anthropics/rattle@3237c1496bb7566637d2bacf51c67d8c984d4e56 commit info,
     document/rule file SHA-256 prefixes, and key cited lines.
No Rattle or AnTT execution is performed.
"""

import hashlib
import json
import math
import subprocess
import numpy as np


def gh_raw(path: str) -> bytes:
    r = subprocess.run(
        ["gh", "api", "-H", "Accept: application/vnd.github.raw", path],
        capture_output=True,
        check=True,
    )
    return r.stdout


def gh_json(path: str):
    r = subprocess.run(["gh", "api", path], capture_output=True, text=True, check=True)
    return json.loads(r.stdout)


def sha256_lf(raw: bytes) -> str:
    return hashlib.sha256(raw.replace(b"\r\n", b"\n")).hexdigest()


def verify_arithmetic() -> None:
    print("[A] Exact combinatorial + chunked NumPy arithmetic verification")
    u16 = 1 << 16
    u32 = 1 << 32

    # Series: (r1, r2) in [0..255]^2
    r1_grid, r2_grid = np.meshgrid(np.arange(256, dtype=np.int64), np.arange(256, dtype=np.int64), indexing="ij")
    s_grid = r1_grid + r2_grid
    s_pairs = int(s_grid.size)
    s_cast_fail = int(np.sum((r1_grid >= u16) | (r2_grid >= u16)))
    s_add_max = int(np.max(s_grid))
    s_ovf = int(np.sum(s_grid >= u16))
    assert s_pairs == 65536 and s_cast_fail == 0 and s_add_max == 510 and s_ovf == 0
    print(f"  series: pairs={s_pairs}, cast_u16_fail={s_cast_fail}, add_max={s_add_max}, add_overflow_u16={s_ovf}")

    # Voltage: (i, r) in [0..255] x [0..65535] (exact closed form + loop over 1D array of 65536 int64 = 512 KB)
    r_vec = np.arange(u16, dtype=np.int64)
    v_max = 0
    v_ovf = 0
    v_bound_fail = 0
    n3_count_np = 0
    n3_first = None
    for i in range(256):
        p = i * r_vec
        mx = int(p[-1])
        if mx > v_max:
            v_max = mx
        v_ovf += int(np.sum(p >= u32))
        v_bound_fail += int(np.sum(p > 255 * 65535))
        over16 = p >= u16
        c16 = int(np.sum(over16))
        if c16 > 0 and n3_first is None:
            first_r = int(np.argmax(over16))
            n3_first = [i, first_r, int(p[first_r])]
        n3_count_np += c16

    n3_closed = sum(u16 - math.ceil(u16 / i) for i in range(2, 256))
    assert v_max == 255 * 65535 == 16711425
    assert v_ovf == 0 and v_bound_fail == 0
    assert n3_count_np == n3_closed == 16310434
    assert n3_first == [2, 32768, 65536]
    print(
        f"  voltage: pairs={256*u16}, mul_max={v_max}, u32_max={u32-1}, mul_overflow_u32={v_ovf}, "
        f"product_bound_fail={v_bound_fail}"
    )
    print(f"  N3 (u16 mul overflow): closed_form={n3_closed}, numpy={n3_count_np}, first={n3_first}")

    # Circuit & N1/N2: exact closed form + chunked NumPy over i=0..255 (65 KB per slice)
    n1_closed = 255 * 256 * 255  # i != 0 and r1 != r2
    n2_closed = n1_closed
    c_fail = 0
    n1_np = 0
    n2_np = 0
    n1_first = None
    n2_first = None
    for i in range(256):
        good = i * s_grid
        bad_c = (s_grid >= u16) | (good >= u32) | (good != i * r1_grid + i * r2_grid)
        c_fail += int(np.sum(bad_c))
        v1 = i * (r1_grid + r1_grid)
        m1 = v1 != good
        m2 = (i * r1_grid + i * r1_grid) != good
        c1 = int(np.sum(m1))
        c2 = int(np.sum(m2))
        if c1 > 0 and n1_first is None:
            idx = np.argwhere(m1)[0]
            rr1, rr2 = int(idx[0]), int(idx[1])
            n1_first = [i, rr1, rr2, int(good[rr1, rr2]), int(v1[rr1, rr2])]
        if c2 > 0 and n2_first is None:
            idx = np.argwhere(m2)[0]
            rr1, rr2 = int(idx[0]), int(idx[1])
            n2_first = [i, rr1, rr2, int(good[rr1, rr2]), int(i * rr1 + i * rr1)]
        n1_np += c1
        n2_np += c2

    assert c_fail == 0
    assert n1_np == n1_closed == 16646400 and n1_first == [1, 0, 1, 1, 0]
    assert n2_np == n2_closed == 16646400 and n2_first == [1, 0, 1, 1, 0]
    assert (2 * (3 + 4), 2 * (3 + 3)) == (14, 12)
    print(f"  circuit: triples={256**3}, returns_or_width_fail={c_fail}, example_2_3_4=[14, 12]")
    print(f"  N1 (series r1,r1): closed_form={n1_closed}, numpy={n1_np}, first={n1_first}")
    print(f"  N2 (split r1,r1):  closed_form={n2_closed}, numpy={n2_np}, first={n2_first}")


def verify_github_digests() -> None:
    print("\n[B] Ephemeral6/OpenSciLang kernel SHA-256 verification")
    osl_ref = "17e8b0ea1f89a8081528e116fa7e8727eb46c19a"
    expected_osl = {
        "kernel/BUILD.bazel": "cacc0576dc42609d4d76a9a02c4e761f85eef669614897f3f90fac7b928a7855",
        "kernel/src/lib.rt": "846fc29b8534a4889ab7d8784dfd9b2135a921cc5dfcf7e20dbb2b03f808d4a8",
        "kernel/specs/Lib.antt": "805708ce5b9df086a9c15ea424ecbcecf0d92f73de6eb08c56776dfce9683c58",
        "kernel/proofs/Lib.antt": "74d5b277964d0a149ae8aaff3fe1f137af3eabb88125f25586f8f5fbaccb36e8",
        "kernel/verify.py": "220965deebb7707afccc963d96c448e83e51738f8ac9ed52b604000d01d6a640",
    }
    for rel, exp in expected_osl.items():
        raw = gh_raw(f"repos/Ephemeral6/OpenSciLang/contents/{rel}?ref={osl_ref}")
        got = sha256_lf(raw)
        ok = got == exp
        print(f"  {rel}: match={ok} ({got[:16]}...)")
        assert ok, f"Mismatch on {rel}: {got} vs {exp}"

    print("\n[C] anthropics/rattle commit & file SHA-256 prefixes")
    r_ref = "3237c1496bb7566637d2bacf51c67d8c984d4e56"
    cinfo = gh_json(f"repos/anthropics/rattle/commits/{r_ref}")
    print(f"  commit: {cinfo['sha']} | msg={cinfo['commit']['message']!r} | date={cinfo['commit']['committer']['date']}")
    assert cinfo["sha"] == r_ref

    expected_rattle = {
        "rattle/docs/GUIDE.md": "65aba9960d27423a",
        "rattle/docs/REFERENCE.md": "612e849fb5d5f546",
        "rattle/docs/THREAT_MODEL.md": "d7aae08216743c88",
        "rattle/docs/THREAT_MODEL_DETAILS.md": "14ce90a2b2947c69",
        "rattle/compiler/proving/derivation/README.md": "2cbcc3fe9abae3a9",
        "antt/lib/native/src/Nat.antt": "b3a6c48679a78b58",
        "rattle/library/core/specs/Lemmas/Auto.antt": "de15542b6c19ad3b",
        "rattle/bazel/rules.bzl": "3d00293faee88177",
        "rattle/bazel/proofs.bzl": "50a5cab192cc073f",
        "rattle/bazel/checked.bzl": "f9a2b6d7eb0680ea",
        "rattle/bazel/BUILD.bazel": "0b21d5a835b06a25",
        "rattle/BUILD.bazel": "3ae7117a7ea3767f",
        "rattle/.bazelrc": "d2c30fe712cfef5b",
        "rattle/.bazelversion": "ea5c03ac72d50565",
        "rattle/compiler/proving/proof-terms/tests/examples/scalars/src/lib.rt": "1c6d2dde060faf2c",
        "rattle/compiler/proving/proof-terms/tests/examples/scalars/proofs/Lib.antt": "7a525a7a8947f5fe",
    }
    fetched = {}
    for rel, exp16 in expected_rattle.items():
        raw = gh_raw(f"repos/anthropics/rattle/contents/{rel}?ref={r_ref}")
        got = hashlib.sha256(raw).hexdigest()
        ok = got.startswith(exp16)
        print(f"  {rel}: match={ok} ({got[:16]})")
        assert ok, f"Mismatch on {rel}: {got[:16]} vs {exp16}"
        fetched[rel] = raw.decode("utf-8", errors="replace").splitlines()

    print("\n[D] Spot-check cited source lines")
    checks = [
        ("rattle/.bazelversion", 1, "9.3.1"),
        ("rattle/docs/GUIDE.md", 71, "u8"),
        ("rattle/docs/GUIDE.md", 187, "can't use any by default"),
        ("rattle/docs/REFERENCE.md", 180, "abbrev"),
        ("rattle/docs/REFERENCE.md", 411, "checked at run time"),
        ("rattle/bazel/proofs.bzl", 230, "unproved"),
        ("rattle/bazel/proofs.bzl", 235, "same name"),
        ("rattle/bazel/proofs.bzl", 298, "proved"),
        ("rattle/bazel/rules.bzl", 330, "proves_on_build"),
        ("rattle/bazel/checked.bzl", 26, "off"),
        ("antt/lib/native/src/Nat.antt", 435, "mul-add"),
        ("antt/lib/native/src/Nat.antt", 830, "mul-le-mul"),
        ("rattle/library/core/specs/Lemmas/Auto.antt", 20, "pub ruleset auto"),
    ]
    for rel, lineno, needle in checks:
        line = fetched[rel][lineno - 1]
        hit = needle.lower() in line.lower()
        print(f"  {rel}:{lineno} contains {needle!r}: {hit} | {line.strip()[:90]}")
    # Also check archive directory existence on Ephemeral6/OpenSciLang
    arch = gh_json(
        "repos/Ephemeral6/OpenSciLang/contents/evidence/rattle/20261219T083506Z?ref=f4e56f22cad843b014bd5a9672d88fbcb3f2b52f"
    )
    print(f"  evidence/rattle/20261219T083506Z files: {[x['name'] for x in arch]}")

    print("\nALL ASSERTIONS PASSED.")


if __name__ == "__main__":
    verify_arithmetic()
    verify_github_digests()
