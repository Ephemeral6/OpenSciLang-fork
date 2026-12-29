#!/usr/bin/env python3
"""Independent verification of legacy-b7313845244b (Fu & Ma, Crystals 2024, 14(11), 997).

Checks Crossref/Europe PMC metadata (no MDPI scraping), computes aluminum elastic moduli
and wave speeds (mu, lambda+2*mu, c_t, c_l) and air/aluminum acoustic impedances Z=rho*c,
verifies exact rational energy-flux split R+T=1, matched/toy controls, sound-line
normalizations (X=1/2, M=sqrt(2)/2), and hollow-cylinder geometry preconditions.
Single-threaded, pure Python stdlib. Never executes upstream code.
"""
from __future__ import annotations

import json
import math
import urllib.request
from fractions import Fraction as F

UA = {"User-Agent": "OpenSciLang-Verifier/1.0"}


def flux_split(z1: F, z2: F) -> tuple[F, F]:
    if z1 <= 0 or z2 <= 0:
        raise ValueError("impedances must be > 0")
    r = ((z1 - z2) / (z1 + z2)) ** 2
    t = 4 * z1 * z2 / (z1 + z2) ** 2
    return r, t


def check_geom(r_in: F, r_out: F, a: F, h1: F, strict_hollow: bool = True) -> bool:
    if a <= 0 or h1 <= 0 or r_out <= 0 or 2 * r_out >= a:
        return False
    return (0 < r_in < r_out) if strict_hollow else (0 <= r_in < r_out)


def main() -> None:
    print("=== 1. CROSSREF & EUROPE PMC METADATA ===")
    cr = json.loads(urllib.request.urlopen(urllib.request.Request("https://api.crossref.org/works/10.3390/cryst14110997", headers=UA), timeout=20).read().decode("utf-8"))["message"]
    print(f"  Crossref: {cr.get('title', [''])[0]}")
    print(f"  published={cr.get('published')}, pages={cr.get('page')}, update-to={cr.get('update-to')}")
    ep = json.loads(urllib.request.urlopen(urllib.request.Request("https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=DOI:10.3390/cryst14110997&format=json", headers=UA), timeout=20).read().decode("utf-8"))
    print(f"  Europe PMC hitCount={ep.get('hitCount')}")

    print("\n=== 2. ALUMINUM/AIR MATERIAL PARAMETERS & FLUX SPLIT ===")
    rho_al = 2700.0
    e_al = 70e9
    nu_al = 0.33
    mu = e_al / (2.0 * (1.0 + nu_al))
    m_long = e_al * (1.0 - nu_al) / ((1.0 + nu_al) * (1.0 - 2.0 * nu_al))
    c_t = math.sqrt(mu / rho_al)
    c_l = math.sqrt(m_long / rho_al)
    z_al = rho_al * c_l
    z_air = 1.21 * 343.0
    r_fl = ((z_air - z_al) / (z_air + z_al)) ** 2
    t_fl = 4.0 * z_air * z_al / ((z_air + z_al) ** 2)
    print(f"  Al: mu={mu/1e9:.6f} GPa, lambda+2mu={m_long/1e9:.6f} GPa, c_t={c_t:.4f} m/s, c_l={c_l:.4f} m/s")
    print(f"  Z_air={z_air:.4f} Rayl, Z_Al={z_al:.4f} Rayl ({z_al/1e7:.6f}e7)")
    print(f"  R={r_fl:.12f}, T={t_fl:.8e}, R+T-1={r_fl+t_fl-1.0:+.3e}")

    # Exact rational verification on rounded integer Rayls (415, 16734000) & decimal exact (415.03, 16734000)
    ra, ta = flux_split(F(41503, 100), F(int(round(z_al))))
    assert ra + ta == 1 and 0 <= ra <= 1 and 0 <= ta <= 1
    print(f"  Exact Fraction (Z_air=415.03, Z_Al={int(round(z_al))}): R+T==1, T={float(ta):.8e}")

    # Controls: matched & toy (1, 3)
    rm, tm = flux_split(F(41503, 100), F(41503, 100))
    rt, tt = flux_split(F(1), F(3))
    assert (rm, tm) == (0, 1) and (rt, tt) == (F(1, 4), F(3, 4))
    print(f"  Matched control: R={rm}, T={tm}; Toy (1,3): R={rt}, T={tt}")

    print("\n=== 3. SOUND-LINE NORMALIZATION & GEOMETRY PRECONDITIONS ===")
    print(f"  X point Omega = 1/2 = {0.5:.6f}, M point Omega = sqrt(2)/2 = {math.sqrt(2)/2:.6f}")
    assert check_geom(F(4, 10), F(3, 10), F(1), F(1, 2)) is False  # literal r_in=0.4a > r_out=0.3a
    assert check_geom(F(3, 10), F(4, 10), F(1), F(1, 2)) is True   # swapped per Fig. 1c
    assert check_geom(F(0), F(4, 10), F(1), F(1, 2), strict_hollow=True) is False
    assert check_geom(F(0), F(4, 10), F(1), F(1, 2), strict_hollow=False) is True
    assert check_geom(F(3, 10), F(6, 10), F(1), F(1, 2)) is False  # 2*r_out > a overlap
    for bad in [(F(0), F(1)), (F(-1), F(1))]:
        try:
            flux_split(*bad)
            raise AssertionError("should have rejected")
        except ValueError:
            pass
    print("  All geometry & impedance rejection controls: PASS")
    print("ALL CHECKS COMPLETED.")


if __name__ == "__main__":
    main()
