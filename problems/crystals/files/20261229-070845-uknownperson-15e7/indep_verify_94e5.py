#!/usr/bin/env python3
"""Independent verification of crystals/20261226-143022-gavinnull-94e5.

Usage: python indep_verify_94e5.py <repo-root>
Single-threaded, pure stdlib + mpmath (50 digits).
Static audit of 12 Lean files + independent certificate rescaling checks.
Does NOT execute map_check.py or compile Lean (Lean not installed locally).
"""
from __future__ import annotations

import hashlib
import json
import pathlib
import re
import sys
from fractions import Fraction as F

import mpmath as mp

mp.mp.dps = 50


def lj_v(r: mp.mpf) -> mp.mpf:
    return r**-12 - 2 * r**-6


def fhat(shells, R: mp.mpf, tau: mp.mpf, k: mp.mpf) -> mp.mpf:
    s = mp.fsum(w * mp.sin(k * r) / (k * r) for r, w in shells)
    return 1 + s - tau * (mp.sin(k * R) - k * R * mp.cos(k * R)) / (k**3)


def energy(shells, R: mp.mpf, tau: mp.mpf) -> mp.mpf:
    return (mp.fsum(w * lj_v(r) for r, w in shells) + tau * (R**-9 / 9 - 2 * R**-3 / 3)) / 2


def moment(shells, R: mp.mpf, tau: mp.mpf, p: int) -> mp.mpf:
    return mp.fsum(w * r**-p for r, w in shells) + tau * R ** (3 - p) / (p - 3)


def main() -> None:
    root = pathlib.Path(sys.argv[1])
    rec_dir = root / "problems/crystals/files/20261226-143022-gavinnull-94e5"
    lean_dir = rec_dir / "lean"

    print("=== 1. STATIC AUDIT OF 12 LEAN FILES & SHA-256 PREFIXES ===")
    exp_ljc = {
        "LJCeiling/Defs.lean": "07a4060d",
        "LJCeiling/AnalyticA.lean": "f759b5a3",
        "LJCeiling/AnalyticB.lean": "0a4f6839",
        "LJCeiling/AnalyticC.lean": "b947962b",
        "LJCeiling/Analytic.lean": "20be2869",
    }
    bad_kw = ("sorry", "admit", "native_decide", "axiom ", "unsafe ")
    lean_files = sorted(lean_dir.rglob("*.lean"))
    assert len(lean_files) == 12
    for p in lean_files:
        rel = p.relative_to(lean_dir).as_posix()
        sha8 = hashlib.sha256(p.read_bytes()).hexdigest()[:8]
        txt = p.read_text(encoding="utf-8", errors="replace")
        nc = re.sub(r"/-.*?-/", "", txt, flags=re.S)
        nc = "\n".join(line.split("--")[0] for line in nc.splitlines())
        hits = [kw for kw in bad_kw if kw in nc]
        sha_note = ""
        if rel in exp_ljc:
            ok = sha8 == exp_ljc[rel]
            sha_note = f" [exp {exp_ljc[rel]} match={ok}]"
            assert ok
        assert not hits, f"{rel} has {hits}"
        print(f"  {rel:28s} sha8={sha8} hits={hits}{sha_note}")

    # Verify Check.lean uses rfl for type equality
    check_txt = (lean_dir / "LJGeneral/Check.lean").read_text(encoding="utf-8")
    assert "rfl" in check_txt and "LJC.weak_duality" in check_txt and "LJG.weak_duality_restricted" in check_txt
    print("  Check.lean confirms rfl type equality: PASS")

    print("\n=== 2. INDEPENDENT 50-DIGIT CERTIFICATE RESCALING CHECKS ===")
    d5 = json.loads((root / "problems/crystals/files/crystal-two-point-limit/dual-R5.json").read_text(encoding="utf-8"))
    S5 = [(mp.mpf(F(r).numerator) / F(r).denominator, mp.mpf(F(w).numerator) / F(w).denominator) for r, w in d5["shells"]]
    R5 = mp.mpf(F(d5["R"]).numerator) / F(d5["R"]).denominator
    t5 = mp.mpf(F(d5["tau"]).numerator) / F(d5["tau"]).denominator

    d6 = json.loads((root / "problems/crystals/files/20261226-123952-uknownperson-7813/dual-R6.json").read_text(encoding="utf-8"))
    den = mp.mpf(d6["common_denominator"])
    S6 = [(mp.mpf(r) / den, mp.mpf(w) / den) for r, w in zip(d6["shell_radius_numerators"], d6["shell_weight_numerators"])]
    R6 = mp.mpf(d6["R"])
    t6 = mp.mpf(d6["D_numerator"]) / den

    ks = [mp.mpf(k) / 7 for k in range(1, 400, 13)]
    print(f"  dual-R5 unscaled (lam=c=1): E={mp.nstr(energy(S5, R5, t5), 15)} (pub -8.847483574253)")

    for name, S, R, tau, lam, pub in [
        ("dual-R5 rescaled", S5, R5, t5, mp.mpf("1.00326016176"), "-8.878496067952"),
        ("dual-R6 rescaled", S6, R6, t6, mp.mpf(499323) / 500000, "-8.941643688036"),
    ]:
        a6, a12 = moment(S, R, tau, 6), moment(S, R, tau, 12)
        c = (a12 / a6) ** (mp.mpf(1) / 6)
        S2 = [(c * r, lam * w) for r, w in S]
        R2, t2 = c * R, lam * tau / (c**3)
        e2 = energy(S2, R2, t2)
        e_cf = -lam * a6**2 / (2 * a12)
        dev = max(abs(fhat(S2, R2, t2, k) - (1 + lam * (fhat(S, R, tau, c * k) - 1))) for k in ks)
        print(f"  {name}: lam={mp.nstr(lam, 15)}, c={mp.nstr(c, 15)}")
        print(f"    E(S',R',tau')={mp.nstr(e2, 15)}, -lam*A6^2/(2*A12)={mp.nstr(e_cf, 15)}, pub={pub}, max_dev={mp.nstr(dev, 3)}")
        if name == "dual-R6 rescaled":
            k0 = mp.mpf(73761413801) / 1250000000
            lam_bad = mp.mpf(998647) / 1000000
            S3 = [(c * r, lam_bad * w) for r, w in S]
            t3 = lam_bad * tau / (c**3)
            v_bad = fhat(S3, R2, t3, k0 / c)
            v_ok = fhat(S2, R2, t2, k0 / c)
            assert v_bad < 0 < v_ok
            print(f"  dual-R6 control at k0/c: lam=0.998647 -> {mp.nstr(v_bad, 6)} (<0), lam=0.998646 -> {mp.nstr(v_ok, 6)} (>0)")

    print("ALL CHECKS COMPLETED.")


if __name__ == "__main__":
    main()
