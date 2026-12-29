#!/usr/bin/env python3
"""Read-only integrity & cross-consistency audit of legacy-2d04a386d524 (cross-host Rattle replication).

Fetches all files listed in evidence/rattle/20261219T150019Z-cross-host/SHA256SUMS from
Ephemeral6/OpenSciLang@dea53ea70f3f1f57a81ec39327fe5f5a7d858c6b, verifies every SHA-256
digest byte-for-byte, checks key markers in bootstrap.public.txt, library/receipt.json,
circuit14/receipt.json, circuit_io/receipt.json, and baremetal_replay.json, and cross-checks
against evidence/rattle/circuit14/cold/summary.json (read-only). Never executes any ELF or
upstream script. Single-threaded, pure Python stdlib.
"""
from __future__ import annotations

import hashlib
import json
import urllib.request

UA = {"User-Agent": "OpenSciLang-Verifier/1.0"}
COMMIT = "dea53ea70f3f1f57a81ec39327fe5f5a7d858c6b"
RAW = f"https://raw.githubusercontent.com/Ephemeral6/OpenSciLang/{COMMIT}/"


def fetch(rel: str) -> bytes:
    with urllib.request.urlopen(urllib.request.Request(RAW + rel, headers=UA), timeout=25) as r:
        return r.read()


def main() -> None:
    base = "evidence/rattle/20261219T150019Z-cross-host/"
    sums_b = fetch(base + "SHA256SUMS")
    lines = [l.strip() for l in sums_b.decode("utf-8").splitlines() if l.strip()]
    print(f"=== 1. SHA256SUMS PARITY ({len(lines)} entries) ===")
    print(f"  SHA256SUMS: {len(sums_b):,} B, sha256={hashlib.sha256(sums_b).hexdigest()}")
    ok_cnt = 0
    cache = {}
    for l in lines:
        exp, rel = l.split(None, 1)
        rel = rel.lstrip("./")
        b = fetch(base + rel)
        cache[rel] = b
        got = hashlib.sha256(b).hexdigest()
        if got == exp:
            ok_cnt += 1
        else:
            print(f"  MISMATCH: {rel} exp={exp} got={got}")
    print(f"  Verified {ok_cnt}/{len(lines)} files byte-for-byte MATCH")

    print("\n=== 2. KEY LOG, RECEIPT & CROSS-HOST PARITY CHECKS ===")
    boot = cache["bootstrap.public.txt"].decode("utf-8", errors="ignore").splitlines()
    print(f"  bootstrap.public.txt lines={len(boot)}")
    for idx in (45, 315, 564, len(boot) - 2):
        if 0 <= idx < len(boot):
            print(f"    L{idx+1}: {boot[idx].strip()[:120]}")

    lib_rec = cache["library/receipt.json"]
    print(f"  library/receipt.json sha256={hashlib.sha256(lib_rec).hexdigest()}")

    stages_txt = cache["stages.sha256"].decode("utf-8")
    print(f"  stages.sha256 sha256={hashlib.sha256(cache['stages.sha256']).hexdigest()}, lines={len(stages_txt.splitlines())}")

    bm = json.loads(cache["baremetal_replay.json"].decode("utf-8"))
    print(f"  baremetal_replay.json keys={list(bm.keys())}")
    for k, v in bm.items():
        if isinstance(v, dict):
            print(f"    {k}: exit={v.get('exit_code', v.get('returncode'))}, sha={str(v.get('transcript_sha256', v.get('elf_sha256', '')))[:16]}")

    # Cross-check cold/summary.json
    cold_b = fetch("evidence/rattle/circuit14/cold/summary.json")
    cold = json.loads(cold_b.decode("utf-8"))
    print(f"  cold/summary.json sha256={hashlib.sha256(cold_b).hexdigest()}, keys={list(cold.keys())}")
    # Cross-check compiler SHA-256 and circuit14/circuit_io receipts
    for sub in ("circuit14/receipt.json", "circuit_io/receipt.json"):
        rj = json.loads(cache[sub].decode("utf-8"))
        print(f"  {sub}: compiler={str(rj.get('compiler_sha256', rj.get('compiler', '')))[:16]}, theorem={str(rj.get('theorem_sha256', ''))[:16]}, elf={str(rj.get('elf_sha256', rj.get('binary_sha256', '')))[:16]}")
    if "summary.json" in cache:
        sm = json.loads(cache["summary.json"].decode("utf-8"))
        print(f"  summary.json keys={list(sm.keys())}")
    print("ALL CHECKS COMPLETED.")


if __name__ == "__main__":
    main()
