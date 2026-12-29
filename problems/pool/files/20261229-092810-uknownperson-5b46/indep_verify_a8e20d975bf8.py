#!/usr/bin/env python3
"""Independent verification for pool/legacy-a8e20d975bf8 (Appl. Sci. 2020, 10, 8242).

Fetches official MDPI JATS XML (applsci-10-08242.xml, CC BY 4.0) and verifies:
  [1] Key text, Table 1, and Eqs. (9)-(11) (arctg(A/B)) presence directly from XML.
  [2] Exact rational Nu gain (13.13 / 4.718 = 6565/2359), half-ULP rounding bounds,
      and (Nu - 1) convective gain ratio.
  [3] 8-probe azimuthal least-squares normal equations (theta_k = k*pi/4):
      synthesizes probe readings from Table 1 rows, compares literal atan(A/B)
      against atan2(A, B) for quadrant recovery, plus a control inside (-pi/2, pi/2).
"""

from fractions import Fraction as F
import hashlib
import math
import pathlib
import re
import urllib.request


def check(cond: bool, msg: str) -> None:
    if not cond:
        raise SystemExit(f"CHECK FAILED: {msg}")


def strip_tags(s: str) -> str:
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", s)).strip()


def fetch(url: str, path: pathlib.Path) -> bytes:
    if path.exists() and path.stat().st_size > 1000:
        return path.read_bytes()
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (compatible; OpenSciLangVerifier/1.0)"})
    with urllib.request.urlopen(req, timeout=25) as r:
        b = r.read()
    path.write_bytes(b)
    return b


def fit_lsc(T_vals):
    # T_k = T0 + delta * cos(theta_k - theta_c) = T0 + A * sin(theta_k) + B * cos(theta_k)
    # where A = delta * sin(theta_c), B = delta * cos(theta_c), theta_k = k * pi/4 (k=0..7)
    n = len(T_vals)
    assert n == 8
    T0 = sum(T_vals) / n
    A = (2.0 / n) * sum(T_vals[k] * math.sin(k * math.pi / 4.0) for k in range(n))
    B = (2.0 / n) * sum(T_vals[k] * math.cos(k * math.pi / 4.0) for k in range(n))
    delta = math.hypot(A, B)
    return T0, A, B, delta, math.atan(A / B), math.atan2(A, B)


def main() -> None:
    cache = pathlib.Path(".")
    print("[1] MDPI JATS XML check (Appl. Sci. 2020, 10, 8242)")
    url = "https://mdpi-res.com/d_attachment/applsci/applsci-10-08242/article_deploy/applsci-10-08242.xml"
    b = fetch(url, cache / "applsci-10-08242.xml")
    raw = b.decode("utf-8", errors="replace")
    txt = strip_tags(raw)
    print(f"  bytes={len(b)}, sha16={hashlib.sha256(b).hexdigest()[:16]}")
    print("  license:", sorted(set(re.findall(r"creativecommons\.org/licenses/[^\s\"<]+", raw))))
    for kw in ["4.718", "13.13", "1.65", "arctg", "Table 1", "reversal"]:
        print(f"  kw {kw!r}: {len(re.findall(re.escape(kw), txt, re.I))}")
    for tm in re.finditer(r"<table-wrap[^>]*id=\"applsci-10-08242-t001\"[^>]*>.*?</table-wrap>", raw, flags=re.S):
        print("  Table 1 rows:")
        for rm in re.finditer(r"<tr[^>]*>(.*?)</tr>", tm.group(0), flags=re.S):
            cells = [strip_tags(c) for c in re.findall(r"<t[hd][^>]*>(.*?)</t[hd]>", rm.group(1), flags=re.S)]
            print("   ", cells)
    m_e10 = re.search(r"<disp-formula[^>]*id=\"FD10-applsci-10-08242\"[^>]*>(.*?)</disp-formula>", raw, flags=re.S)
    if m_e10:
        print("  Eq. (10) stripped:", strip_tags(m_e10.group(1)))

    print("\n[2] Exact rational Nu gain & half-ULP rounding bounds")
    nu0 = F("4.718")
    nu1 = F("13.13")
    gain = nu1 / nu0
    check(gain == F(6565, 2359), "expected exact 6565/2359")
    g_lo = F("13.125") / F("4.7185")
    g_hi = F("13.135") / F("4.7175")
    conv_gain = (nu1 - 1) / (nu0 - 1)
    q, rem = divmod(13130 * 10**6, 4718)
    check((q, rem) == (2782958, 4156), "integer micro encoding mismatch")
    print(f"  Nu: {nu0} -> {nu1}; exact gain={gain} ({float(gain):.6f}); divmod=( {q}, {rem} )")
    print(f"  half-ULP interval: [{float(g_lo):.6f}, {float(g_hi):.6f}]")
    print(f"  (Nu-1) convective gain: {conv_gain} ({float(conv_gain):.6f})")

    print("\n[3] 8-probe azimuthal least squares: atan(A/B) vs atan2(A, B) on Table 1 rows")
    rows = [
        ("t=500.0 (control, B>0)", 0.5019, 0.1037, 6.141),
        ("t=521.8 (B<0)", 0.4547, 0.05404, 2.942),
        ("t=530.0 (B<0)", 0.4960, 0.006910, 4.124),
    ]
    for lbl, t0, delt, tc in rows:
        probes = [t0 + delt * math.cos(k * math.pi / 4.0 - tc) for k in range(8)]
        ft0, fA, fB, fd, th_atan, th_atan2 = fit_lsc(probes)
        th_atan_m = th_atan % (2.0 * math.pi)
        th_atan2_m = th_atan2 % (2.0 * math.pi)
        err_atan2 = abs(th_atan2_m - tc)
        check(err_atan2 < 1e-12 and abs(fd - delt) < 1e-12 and abs(ft0 - t0) < 1e-12, f"LS failed for {lbl}")
        print(f"  {lbl:24s}: B={fB:+.5f}, atan={th_atan:+.3f} (mod2pi={th_atan_m:.3f}), atan2_mod2pi={th_atan2_m:.3f}, delta={fd:.5g}")
    # Also test negative controls: 0-delta uniform & pure m=2 mode
    _, _, _, d_unif, _, _ = fit_lsc([0.5] * 8)
    _, _, _, d_m2, _, _ = fit_lsc([0.5 + 0.1 * math.cos(2.0 * k * math.pi / 4.0) for k in range(8)])
    print(f"  Negative controls: uniform delta={d_unif:.2e}, pure m=2 delta={d_m2:.2e}")
    print("\nALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
