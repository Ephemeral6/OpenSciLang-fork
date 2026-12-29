"""Independent live-source verification script for OpenSciLang record legacy-661a1daccca2
(two linear springs in static series: compliance adds; Hooke 1678 / OpenStax §16.1 / Wikipedia).

Checks Wikipedia raw wikitext (wikilinks stripped), OpenStax College Physics 2e §16.1,
and archive.org Hooke (1678) _djvu.xml page count/n2 markers, and verifies exact Fraction
arithmetic for series/parallel, unit errors, AM-GM equality count, integer closure,
bit-width bounds, and eccentric rigid-bar equilibrium.
Single-threaded standard-library Python only.
"""
from fractions import Fraction as Q
import re
import urllib.request

UA = "OpenSciLang-Verifier/1.0"


def fetch_text(url, timeout=25):
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read().decode("utf-8", errors="replace")


def main():
    print("=== 1. Public Primary Source Checks ===")
    wp = fetch_text("https://en.wikipedia.org/w/index.php?title=Series_and_parallel_springs&action=raw")
    wp_plain = re.sub(r"\[\[(?:[^|\]]*\|)?([^\]]+)\]\]", r"\1", wp)
    print(f"  Wikipedia raw len={len(wp)}")
    for q in [
        "analogous to those that apply to capacitors connected in series or parallel",
        "compliance",
        "reciprocal",
    ]:
        print(f"    plain text contains {q!r}: {q.lower() in wp_plain.lower()}")
    print(f"    plain text mentions 'charge': {'charge' in wp_plain.lower()}")
    print(f"    plain text mentions 'voltage': {'voltage' in wp_plain.lower()}")

    os_html = fetch_text("https://openstax.org/books/college-physics-2e/pages/16-1-hookes-law-stress-and-strain-revisited")
    print(f"  OpenStax §16.1 len={len(os_html)}")
    for q in ["newtons per meter", "difficulty in deforming the system", "in series", "in parallel"]:
        print(f"    contains {q!r}: {q.lower() in os_html.lower()}")

    djvu = fetch_text(
        "https://archive.org/download/"
        "bim_early-english-books-1641-1700_lectures-de-potentia-res_hooke-robert_1678/"
        "bim_early-english-books-1641-1700_lectures-de-potentia-res_hooke-robert_1678_djvu.xml",
        timeout=30,
    )
    objs = re.findall(r"<OBJECT[\s\S]*?</OBJECT>", djvu)
    print(f"  Hooke 1678 _djvu.xml OBJECT count={len(objs)}")
    if len(objs) > 4:
        n2_txt = re.sub(r"<[^>]+>", " ", objs[2])
        n2_txt = re.sub(r"\s+", " ", n2_txt)
        print(f"    n2 contains 'Helix': {'Helix' in n2_txt}, 'three': {'three' in n2_txt.lower()}, 'Power': {'Power' in n2_txt}, 'Spring': {'Spring' in n2_txt}")

    print("\n=== 2. Exact Rational Derivation & Numerical Verification ===")
    k1, k2, F = Q(200), Q(500), Q(10)
    c1, c2 = Q(1000) / k1, Q(1000) / k2
    c_eq = c1 + c2
    k_eq = k1 * k2 / (k1 + k2)
    x = F * c_eq
    x1, x2 = F * c1, F * c2
    E_eq = F * F / (2 * k_eq)
    E_sum = Q(1, 2) * (F * F * c1 / 1000 + F * F * c2 / 1000)
    kp = k1 + k2
    xp = F * Q(1000) / kp
    F1p, F2p = k1 * xp / 1000, k2 * xp / 1000
    print(f"  Example 1 (k1=200, k2=500 N/m, F=10 N): c1={c1}, c2={c2}, c_eq={c_eq} mm/N, k_eq={k_eq} N/m")
    print(f"    series: x={x} mm (x1={x1}, x2={x2}), E_eq={E_eq} J, E_sum={E_sum} J")
    print(f"    parallel: k_p={kp} N/m, x_p={xp} mm ({float(xp):.6f}), F1={F1p} N, F2={F2p} N, sum={F1p+F2p} N")
    print(f"    ratios: x/xp={x/xp}, xp/x={xp/x}")

    a, b = Q(100), Q(250)
    ca, cb = Q(1000) / a, Q(1000) / b
    x_ok = F * (ca + cb)
    x_bad = F * Q(1000) / (a + b)
    print(f"  Example 2 (k1=100, k2=250 N/m, F=10 N): c={ca}+{cb}={ca+cb} mm/N, k_eq={Q(1000)/(ca+cb)} N/m")
    print(f"    correct x={x_ok} mm, wrong (sum k)={x_bad} mm, wrong/correct={x_bad/x_ok}, F*(a+b)={F*(a+b)}, F*(200+500)={F*(200+500)}")

    ratios = [Q((i + j) ** 2, i * j) for i in range(1, 256) for j in range(1, 256)]
    print(f"  AM-GM over 1..255: total={len(ratios)}, min={min(ratios)}, count_eq_4={sum(r == 4 for r in ratios)}")

    nonint = sum((i * j) % (i + j) != 0 for i in range(1, 256) for j in range(1, 256))
    div1000 = [k for k in range(1, 256) if 1000 % k == 0]
    adm = [k for k in div1000 if 1 <= 1000 // k <= 255]
    print(f"  non-integer series k pairs in [1..255]^2: {nonint}/{255*255}")
    print(f"  divisors of 1000 in 1..255: {len(div1000)} -> {div1000}")
    print(f"  admissible (1 <= 1000/k <= 255): {len(adm)} -> excluded={sorted(set(div1000)-set(adm))}")
    cmax = 255 + 255
    xmax = 255 * cmax
    print(f"  u8 compliance sum max={cmax} (bits={cmax.bit_length()}), stretch max={xmax} (<=u16:{xmax<=65535}, <=u32:{xmax<=2**32-1})")

    for frac in (Q(1, 2), Q(5, 7)):
        f2 = F * frac
        f1 = F - f2
        y1 = f1 * Q(1000) / k1
        y2 = f2 * Q(1000) / k2
        y_load = y1 + (y2 - y1) * frac
        print(f"  Rigid bar a={frac}: F1={f1} N, F2={f2} N, x1={y1} mm, x2={y2} mm, x_load={y_load} mm ({float(y_load):.6f})")


if __name__ == "__main__":
    main()
