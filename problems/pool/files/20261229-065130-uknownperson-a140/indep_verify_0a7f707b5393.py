#!/usr/bin/env python3
"""Independent verification of pool/legacy-0a7f707b5393 (storage-a04ba10b4fc7).

Sarbu & Sebarchievici, Sustainability 2018, 10(1), 191 (DOI: 10.3390/su10010191).
Pure Python stdlib (fractions.Fraction, json, re, urllib.request). Single-threaded, < 5 s.
Does NOT execute upstream scripts.
"""
from __future__ import annotations

import json
import re
import urllib.request
from fractions import Fraction as F

UA = {"User-Agent": "OpenSciLang-Verifier/1.0"}
KWH = F(3_600_000)


def eq12(m: F, cps: F, cpl: F, f: F, dq: F, ti: F, tm: F, tf: F) -> F:
    return m * (cps * (tm - ti) + f * dq + cpl * (tf - tm))


def main() -> None:
    print("=== 1. CROSSREF METADATA ===")
    try:
        cr = json.loads(
            urllib.request.urlopen(
                urllib.request.Request("https://api.crossref.org/works/10.3390/su10010191", headers=UA),
                timeout=20,
            )
            .read()
            .decode("utf-8")
        )["message"]
        print(
            f"  title={cr.get('title', [''])[0]}, container={cr.get('container-title', [''])[0]}, "
            f"vol={cr.get('volume')}, issue={cr.get('issue')}, page={cr.get('page')}, published={cr.get('published')}, update-to={cr.get('update-to')}"
        )
    except Exception as e:
        print(f"  Crossref error: {type(e).__name__}: {e}")

    print("\n=== 2. LIVE EUROPE PMC / PMC XML SPOT CHECK ===")
    try:
        ep = json.loads(
            urllib.request.urlopen(
                urllib.request.Request(
                    "https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=DOI:10.3390/su10010191&format=json",
                    headers=UA,
                ),
                timeout=20,
            )
            .read()
            .decode("utf-8")
        )
        hits = ep.get("resultList", {}).get("result", [])
        if hits:
            h0 = hits[0]
            print(f"  EPMC: pmid={h0.get('pmid')}, pmcid={h0.get('pmcid')}, isOpenAccess={h0.get('isOpenAccess')}")
        else:
            print("  EPMC: hitCount=0")
    except Exception as e:
        print(f"  EPMC error: {type(e).__name__}: {e}")

    # Try MDPI JATS XML directly (public CC BY 4.0)
    try:
        xml = urllib.request.urlopen(
            urllib.request.Request("https://www.mdpi.com/2071-1050/10/1/191/xml", headers=UA),
            timeout=20,
        ).read().decode("utf-8", errors="replace")
        print(f"  MDPI XML bytes={len(xml)}")
        for needle, label in [
            ("kJ/(kg", "kJ/(kg unit in XML"),
            ("1950", "Glauber c_ps=1950"),
            ("3550", "Glauber c_pl=3550"),
            ("2.43", "Glauber dq=2.43e5"),
            ("100 kWh/m", "100 kWh/m3 text"),
            ("333", "Ice 333 kJ/kg"),
            ("4190", "Water 4190"),
        ]:
            m = re.search(re.escape(needle), xml)
            print(f"    {label:24s}: found={bool(m)}")
    except Exception as e:
        print(f"  MDPI XML fetch note: {type(e).__name__}: {e}")

    print("\n=== 3. EXACT FRACTION CHECKS A-G ===")
    m, cps, cpl, dq, tm, ti, tf = F(1), F(1950), F(3550), F(243000), F(34), F(24), F(44)
    qA = eq12(m, cps, cpl, F(1), dq, ti, tm, tf)
    assert qA == 298000 and qA * 1000 / KWH == F(745, 9)
    print(f"  A (Glauber f=1, 24->44 C): Qs={qA} J = {qA*1000/KWH} kWh/t (solid={m*cps*(tm-ti)}, latent={m*dq}, liquid={m*cpl*(tf-tm)})")

    qB_lit = eq12(m, cps, cpl, F(1, 2), dq, ti, tm, tf)
    qB_ok = eq12(m, cps, cpl, F(1, 2), dq, ti, tm, tm)
    assert qB_lit == 176500 and qB_ok == 141000 and qB_lit - qB_ok == 35500
    print(f"  B (f=1/2): literal(tf=44)={qB_lit} J, consistent(tf=34)={qB_ok} J, diff={qB_lit - qB_ok} J")

    # Boundary & efficiency counterexample
    assert eq12(m, cps, cpl, F(0), dq, ti, tm, tm) == 19500
    assert eq12(m, cps, cpl, F(1, 2), dq, tm, tm, tm) == 121500
    q_in, eta = F(320000), F(4, 5)
    assert eta * q_in == 256000 and eta * qA == 238400
    print(f"  Efficiency denom check: 0.8*320000={eta*q_in} J vs 0.8*298000={eta*qA} J")

    qC = m * (F(195, 100) * (tm - ti) + dq + cpl * (tf - tm))
    assert qC == F(557039, 2) and qA - qC == F(38961, 2)
    print(f"  C (mixed kJ c_ps=1.95): Qs={qC} ({float(qC):.1f}) J, error={qA-qC} ({float(qA-qC):.1f}) J")

    ice_vol = F(333000) * F(920) / KWH
    assert ice_vol == F(851, 10)
    print(f"  D (ice Table 5): {ice_vol} = {float(ice_vol):.1f} kWh/m^3 (vs text 100 kWh/m^3)")

    dT_water = F(25) * KWH / (F(1000) * F(4190))
    assert dT_water == F(9000, 419)
    print(f"  E (water Table 2, 25 kWh/m^3): dT={dT_water} = {float(dT_water):.6f} K")

    for name, rho, L, tab_vol in [("S89", 1550, 151, 234), ("S44", 1584, 100, 158), ("S7", 1700, 150, 255)]:
        vol_mj = F(rho) * F(L) / 1000
        lat_kwht = F(L) * 1_000_000 / KWH
        print(f"  F ({name}): rho*L={float(vol_mj):.2f} MJ/m^3 (table {tab_vol}), latent-only={float(lat_kwht):.4f} kWh/t")

    print(f"  G (latent-only): Glauber={float(dq*1000/KWH):.1f} kWh/t, ice={float(F(333000)*1000/KWH):.1f} kWh/t")
    print("ALL CHECKS COMPLETED.")


if __name__ == "__main__":
    main()
