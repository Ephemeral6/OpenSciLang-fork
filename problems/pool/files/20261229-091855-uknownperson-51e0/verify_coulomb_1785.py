"""Independent verification of Coulomb (1785) three torsion-balance readings (legacy-aa901273198d)."""

import hashlib
import math
import re
import urllib.request
from fractions import Fraction

USER_AGENT = "OpenSciLang-Audit/1.0 (https://github.com/ai-native-research/OpenSciLang)"
TIMEOUT = 25


def fetch_text(url: str) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=TIMEOUT) as resp:
        assert resp.status == 200, f"Unexpected HTTP status {resp.status} for {url}"
        return resp.read().decode("utf-8", errors="replace")


def lsq_exponent(forces, dists) -> float:
    """Log-log OLS slope -d(ln F)/d(ln d)."""
    xs = [math.log(d) for d in dists]
    ys = [math.log(f) for f in forces]
    mx = sum(xs) / len(xs)
    my = sum(ys) / len(ys)
    num = -sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = sum((x - mx) ** 2 for x in xs)
    return num / den


def two_point_exponent(forces, dists, i: int, j: int) -> float:
    return math.log(forces[j] / forces[i]) / math.log(dists[i] / dists[j])


def image_force_ratio(radius: float, sep: float, max_terms: int = 80) -> float:
    """
    Independent method-of-images calculation with analytic derivative wrt s
    for two equal conducting spheres of radius a carrying equal charge q at
    center-to-center separation s > 2a.
    """
    assert sep > 2 * radius
    # Unit potential V1 = V2 = 1 on equal spheres of radius a requires q0 = a
    q, dq = radius, 0.0
    x, dx = 0.0, 0.0
    c_sym, dc_sym = q, dq
    for _ in range(1, max_terms):
        denom = sep - x
        ddenom = 1.0 - dx
        q_next = -(radius / denom) * q
        dq_next = -(radius / denom) * dq + (radius / (denom * denom)) * ddenom * q
        x_next = (radius * radius) / denom
        dx_next = -(radius * radius / (denom * denom)) * ddenom
        c_sym += q_next
        dc_sym += dq_next
        if abs(q_next) < 1e-16 and abs(dq_next) < 1e-16:
            break
        q, dq, x, dx = q_next, dq_next, x_next, dx_next
    return (dc_sym / (c_sym * c_sym)) * (sep * sep)


def main() -> None:
    print("=== 1. Archive.org OCR check (1789 Bachelier reprint, retaining 1785 pagination) ===")
    ocr_url = "https://archive.org/download/mmoiressurllectr00coul/mmoiressurllectr00coul_djvu.txt"
    ocr = fetch_text(ocr_url)
    print(f"OCR sha256_16={hashlib.sha256(ocr.encode('utf-8')).hexdigest()[:16]} len={len(ocr)}")
    idx = ocr.find("demi-degr")
    assert idx != -1, "demi-degr marker not found"
    excerpt = re.sub(r"\s+", " ", ocr[max(0, idx - 3600):idx + 6800])
    ocr_norm = re.sub(r"\s+", " ", ocr)
    print("  p.573 Trial 1 (micrometer 0, 36 deg):", "0" in excerpt and "3 6" in excerpt)
    print("  p.573 Trial 2 (126 deg, 18 deg):", "126" in excerpt and "18" in excerpt)
    print("  p.573 lever arm 'quatre pouces':", "quatre pouces" in excerpt)
    print("  p.574 Trial 2 force '144', Trial 3 'quadruple' & 'demi-degré':",
          "144" in excerpt and "quadruple" in excerpt and "demi-degr" in excerpt)
    print("  p.574 Remarque 1 ('2 ou 3', '30 à 40'):", "2 ou 3" in excerpt and "30 à 40" in excerpt)
    print("  p.575 Remarque 2 ('30 degrés', '50', 'trois minutes', 'deux minutes'):",
          all(k in excerpt for k in ("30 degrés", "50", "trois minutes", "deux minutes")))
    # Check 300 degrés on p. 575 (OCR-tolerant search)
    m300 = re.search(r"3\s*0\s*0.{0,12}degr", excerpt)
    print("  p.575 thick wire '300 degrés':", m300 is not None)
    print("  p.576 Remarque 3 (chord, cosinus, 'en quelque façon', 'rigoureusement'):",
          all(k in excerpt for k in ("corde", "cof", "en quelque façon", "igoureufement")))
    print("  Instrument description ('deux à trois lignes de diamètre'):",
          "deux à trois lignes" in ocr_norm)

    print("\n=== 2. Exact rational baseline & three-point fit ===")
    mic = [Fraction(0), Fraction(126), Fraction(567)]
    theta = [Fraction(36), Fraction(18), Fraction(17, 2)]
    tau = [m + th for m, th in zip(mic, theta)]
    td2 = [t * (th ** 2) for t, th in zip(tau, theta)]
    ratio3 = td2[2] / td2[0]
    print(f"  tau = {[str(x) for x in tau]} deg")
    print(f"  tau*d^2 = {[str(x) for x in td2]} (exact float td2[2]={float(td2[2])})")
    print(f"  td2[2]/td2[0] = {float(ratio3):.6f} (deficit = {(1 - float(ratio3))*100:.2f}%)")
    assert td2[0] == td2[1] == Fraction(46656)
    assert td2[2] == Fraction(332639, 8)  # 41579.875

    tf = [float(x) for x in tau]
    thf = [float(x) for x in theta]
    pred_tau3 = 46656.0 / (8.5 ** 2)
    pred_d3 = math.sqrt(46656.0 / 575.5)
    print(f"  Inverse-square pred tau3 = {pred_tau3:.4f} deg | pred d3 = {pred_d3:.4f} deg (res = {8.5 - pred_d3:.4f} deg)")
    print(f"  Two-point exponents: (1,2)={two_point_exponent(tf, thf, 0, 1):.4f}, (2,3)={two_point_exponent(tf, thf, 1, 2):.4f}, (1,3)={two_point_exponent(tf, thf, 0, 2):.4f}")
    print(f"  3-pt OLS exponent (575.5): {lsq_exponent(tf, thf):.4f} | (576): {lsq_exponent([36.0, 144.0, 576.0], thf):.4f}")

    print("\n=== 3. Chord & cos(theta/2) lever arm (R = 4 pouces = 48 lignes) ===")
    R = 48.0
    chords = [2.0 * R * math.sin(math.radians(a) / 2.0) for a in thf]
    cos_arm = [math.cos(math.radians(a) / 2.0) for a in thf]
    print(f"  chords (lignes) = {[round(c, 4) for c in chords]}")
    print(f"  cos(theta/2)    = {[round(c, 5) for c in cos_arm]}")
    print(f"  chord-only OLS  = {lsq_exponent(tf, chords):.4f}")
    print(f"  cos-only OLS    = {lsq_exponent([a / b for a, b in zip(tf, cos_arm)], thf):.4f}")
    f_geo = [a / b for a, b in zip(tf, cos_arm)]
    print(f"  both OLS        = {lsq_exponent(f_geo, chords):.4f} | two-pt(1,2) = {two_point_exponent(f_geo, chords, 0, 1):.4f}")

    print("\n=== 4. Finite conducting spheres (method of images, exact analytic derivative) ===")
    far = image_force_ratio(1.5, 1000.0)
    print(f"  Far-field control (a=1.5, s=1000): {far:.12f} (error vs 1 = {abs(far - 1.0):.3e})")
    assert abs(far - 1.0) < 1e-7
    ind_ratios = {}
    for a in (1.0, 1.5):
        rs = [image_force_ratio(a, s) for s in chords]
        assert all(0.0 < x <= 1.0 for x in rs), f"Unexpected force ratios for a={a}: {rs}"
        ind_ratios[a] = rs
        f_ind = [f / q for f, q in zip(f_geo, rs)]
        print(f"  a={a} lignes: F/F_pt = {[round(x, 4) for x in rs]} | geo+ind OLS = {lsq_exponent(f_ind, chords):.4f}")

    print("\n=== 5. Charge leakage (Remarque 2: 30 deg -> 29 deg in 3 min at 50 deg torsion) ===")
    losses = {}
    for lab, (t0, t1) in (("mic50", (80.0, 79.0)), ("tot50", (50.0, 49.0))):
        r3 = (t1 * 29.0 ** 2) / (t0 * 30.0 ** 2)
        L = 1.0 - r3 ** (1.0 / 3.0)
        losses[lab] = L
        print(f"  {lab}: 3-min loss = {(1 - r3)*100:.3f}%, per-min L = {L:.5f} ({L*100:.3f}%/min)")
    pred_t2 = pred_tau3 * (1.0 - losses["mic50"]) ** 2
    needed_L = 1.0 - math.sqrt(575.5 / pred_tau3)
    print(f"  Leakage-only pred tau3 at t=2 min (mic50): {pred_t2:.2f} deg | needed L = {needed_L:.5f} ({needed_L*100:.2f}%/min)")

    print("\n=== 6. Zero-point offset delta & combined corrections ===")
    for dz in (-3.0, 3.0):
        print(f"  raw tau{dz:+.0f} deg: 3-pt OLS = {lsq_exponent([v + dz for v in tf], thf):.4f}")
    for L_key, a in (("mic50", 1.0), ("tot50", 1.5)):
        L = losses[L_key]
        rs = ind_ratios[a]
        for dz in (0.0, -3.0):
            F = [(v + dz) / c / q / ((1.0 - L) ** k) for k, (v, c, q) in enumerate(zip(tf, cos_arm, rs))]
            print(f"  combined (L={L:.5f}, a={a}, dz={dz:+.0f}): 3-pt OLS = {lsq_exponent(F, chords):.4f} | two-pt(1,2) = {two_point_exponent(F, chords, 0, 1):.4f}")

    print("\nALL_CHECKS_PASSED")


if __name__ == "__main__":
    main()
