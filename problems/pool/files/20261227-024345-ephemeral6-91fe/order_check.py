"""Independent recheck of legacy-801a2edfa8f1 against Horvath et al.,
Mathematics 2022, 10, 3214 (doi:10.3390/math10173214), Tables 2-4.

Usage: python -B order_check.py [paper.html]
If an HTML copy of the open-access article is given, the transcribed numbers
below are compared cell by cell with the tables parsed from it.
Exact rational arithmetic; each printed number x with d decimals is taken as
the closed interval [x - 0.5e-d, x + 0.5e-d].
"""
import html
import re
import sys
from fractions import Fraction as F

V = ("200", "280", "400")
# Table 2: amplitude R (mm)
R = {"0.18": ("1.4262", "1.4132", "1.3966"),
     "0.22": ("1.5546", "1.5386", "1.5242"),
     "0.30": ("1.7703", "1.7638", "1.7352")}
# Table 3: Ra and Rz (um)
RA = {"0.18": ("1.67", "1.37", "1.45"),
      "0.22": ("2.27", "2.02", "1.91"),
      "0.30": ("3.81", "3.55", "3.47")}
RZ = {"0.18": ("7.19", "6.31", "6.79"),
      "0.22": ("8.85", "8.67", "8.89"),
      "0.30": ("16.06", "15.34", "15.31")}
# Table 4: per-cell (Ra/R)1e-3, (Rz/R)1e-3 and averaged coefficient
KA = {"0.18": ("1.1761", "0.97163", "1.0357", "1.0611"),
      "0.22": ("1.4645", "1.3203", "1.2566", "1.3471"),
      "0.30": ("2.1525", "2.017", "2.0058", "2.0584")}
KZ = {"0.18": ("5.0634", "4.47520", "4.8500", "4.7962"),
      "0.22": ("5.7097", "5.6667", "5.8487", "5.7417"),
      "0.30": ("9.0734", "8.7159", "8.8497", "8.8797")}


def band(s, half=True):
    x = F(s)
    d = len(s.partition(".")[2])
    h = F(1, 2 * 10 ** d) if half else F(0)
    return x - h, x + h


def sign_of_diff(a, b, half=True):
    """sign of b - a with both as rounding intervals; 0 = undecided."""
    alo, ahi = band(a, half)
    blo, bhi = band(b, half)
    if blo - ahi > 0:
        return 1
    if bhi - alo < 0:
        return -1
    return 0


def verdict(k, r1, r2, m1, m2, half=True):
    klo, _ = band(k, half)
    assert klo > 0, "coefficient must be positive"
    pred = sign_of_diff(r1, r2, half)   # sign of k*R2 - k*R1 equals sign of R2-R1
    meas = sign_of_diff(m1, m2, half)
    if pred == 0 or meas == 0:
        return pred, meas, "undecided"
    return pred, meas, ("same" if pred == meas else "REVERSED")


def name(s):
    return {1: "+", -1: "-", 0: "0"}[s]


def main():
    # ---- controls -------------------------------------------------------
    # positive control: measured proportional to amplitude -> same
    assert verdict("1.0", "1.4132", "1.3966", "1.4132", "1.3966")[2] == "same"
    # negative control 1: injected Ra(400)=1.30 instead of 1.45 -> same
    assert verdict("1.0611", "1.4132", "1.3966", "1.37", "1.30")[2] == "same"
    # negative control 2: negative coefficient must be rejected
    try:
        verdict("-1.0611", "1.4132", "1.3966", "1.37", "1.45")
        raise SystemExit("control failed: negative k accepted")
    except AssertionError:
        pass
    # negative control 3: touching rounding intervals -> undecided
    assert verdict("1.0611", "1.4132", "1.3966", "1.45", "1.46")[2] == "undecided"
    # negative control 4: zero half-width, equal values -> undecided
    assert verdict("1.0611", "1.4132", "1.3966", "1.45", "1.45", half=False)[2] == "undecided"
    print("controls: all 5 behaved as expected")

    # ---- criterion 2: the two claimed cases ------------------------------
    print("\n[criterion 2] 280 -> 400 m/min, Ra")
    for f in ("0.18", "0.22"):
        p, m, v = verdict(KA[f][3], R[f][1], R[f][2], RA[f][1], RA[f][2])
        r1lo, r1hi = band(R[f][1]); r2lo, r2hi = band(R[f][2])
        m1lo, m1hi = band(RA[f][1]); m2lo, m2hi = band(RA[f][2])
        print(f" f={f}: dR in [{float(r2lo - r1hi):+.5f},{float(r2hi - r1lo):+.5f}] mm,"
              f" dRa in [{float(m2lo - m1hi):+.3f},{float(m2hi - m1lo):+.3f}] um,"
              f" pred {name(p)} meas {name(m)} -> {v};"
              f" predicted Ra = {float(F(KA[f][3]) * F(R[f][1])):.4f} -> {float(F(KA[f][3]) * F(R[f][2])):.4f} um")
    c18 = verdict(KA["0.18"][3], R["0.18"][1], R["0.18"][2], RA["0.18"][1], RA["0.18"][2])
    c22 = verdict(KA["0.22"][3], R["0.22"][1], R["0.22"][2], RA["0.22"][1], RA["0.22"][2])
    print(" original claim holds:", c18 == (-1, 1, "REVERSED") and c22 == (-1, -1, "same"))

    # ---- criterion 3: all pairs, Ra and Rz -------------------------------
    print("\n[criterion 3] all feed groups and speed pairs")
    tally = {}
    for lab, M, K in (("Ra", RA, KA), ("Rz", RZ, KZ)):
        for f in ("0.18", "0.22", "0.30"):
            for i, j in ((0, 1), (0, 2), (1, 2)):
                p, m, v = verdict(K[f][3], R[f][i], R[f][j], M[f][i], M[f][j])
                tally[(lab, v)] = tally.get((lab, v), 0) + 1
                print(f" {lab} f={f} {V[i]}->{V[j]}: pred {name(p)} meas {name(m)} -> {v}")
    print(" tally:", dict(sorted(tally.items())))

    # ---- criterion 4: Table 4 internal consistency -----------------------
    print("\n[criterion 4] Table 4 cells vs Table3/Table2 ratio")
    bad = 0
    for lab, M, K in (("Ra", RA, KA), ("Rz", RZ, KZ)):
        for f in ("0.18", "0.22", "0.30"):
            for i in range(3):
                mlo, mhi = band(M[f][i]); rlo, rhi = band(R[f][i])
                qlo, qhi = mlo / rhi, mhi / rlo
                klo, khi = band(K[f][i])
                ok = not (khi < qlo or klo > qhi)
                if not ok:
                    bad += 1
                # amplitude implied by the printed coefficient
                implied = F(M[f][i]) / F(K[f][i])
                print(f" {lab} f={f} v={V[i]}: printed {K[f][i]}, ratio {float(F(M[f][i]) / F(R[f][i])):.5f}"
                      f" [{float(qlo):.5f},{float(qhi):.5f}] {'ok' if ok else 'OUTSIDE'};"
                      f" implied R = {float(implied):.4f} mm (Table 2: {R[f][i]})")
            avg = sum(F(x) for x in K[f][:3]) / 3
            alo, ahi = band(K[f][3])
            print(f"   {lab} f={f}: mean of cells {float(avg):.5f}, printed {K[f][3]}"
                  f" {'ok' if alo <= avg <= ahi else 'MISMATCH'}")
    print(" cells outside tolerance:", bad, "of 18")

    # ---- post-hoc (added after first run): which amplitude did Table 4 use?
    print("\n[post-hoc] amplitude interval implied jointly by Ra and Rz cells")
    for f in ("0.18", "0.22", "0.30"):
        for i in range(3):
            lo, hi = F(0), F(10)
            for M, K in ((RA, KA), (RZ, KZ)):
                mlo, mhi = band(M[f][i]); klo, khi = band(K[f][i])
                lo, hi = max(lo, mlo / khi), min(hi, mhi / klo)
            two = [F(n, 100) for n in range(100, 200) if lo <= F(n, 100) <= hi]
            x = F(R[f][i])
            rnd = F(round(x * 100), 100)
            trunc = F(int(x * 100), 100)
            print(f" f={f} v={V[i]}: R in [{float(lo):.5f},{float(hi):.5f}];"
                  f" Table 2 {R[f][i]} {'inside' if lo <= x <= hi else 'outside'};"
                  f" 2-dp candidates {[float(t) for t in two]};"
                  f" round={float(rnd)} trunc={float(trunc)}")
    # does the ordering verdict change if those 2-dp amplitudes are used?
    alt = {"0.18": ("1.41", "1.40"), "0.22": ("1.53", "1.52")}
    for f, (a, b) in alt.items():
        print(f" with 2-dp amplitudes f={f} 280->400:",
              "as rounded:", verdict(KA[f][3], a, b, RA[f][1], RA[f][2]),
              "| amplitude exact, Ra rounded:",
              (sign_of_diff(a, b, half=False), sign_of_diff(RA[f][1], RA[f][2])))

    if len(sys.argv) > 1:
        compare_html(sys.argv[1])


def compare_html(path):
    t = open(path, encoding="utf-8").read()
    tabs = re.findall(r"<table.*?</table>", t, re.S)
    nums = []
    for s in tabs:
        s = re.sub(r"<[^>]+>", " ", s)
        nums.append(re.findall(r"(?<![\d.])\d+\.\d+(?![\d.])", html.unescape(s)))
    feeds = ("0.18", "0.22", "0.30")
    want2 = [x for f in R for x in R[f]]
    want3 = [x for f in RA for x in RA[f] + RZ[f]]
    want4 = [x for f in KA for x in KA[f] + KZ[f]]
    g2 = [x for x in nums[1] if x not in feeds]          # R1 R2 R3 w1 w2 w3 per feed
    got2 = [x for g in range(3) for x in g2[6 * g:6 * g + 3]]
    print("\n[criterion 1] HTML cross-check (tables 2, 3, 4 = 2nd-4th <table>)")
    print(" Table 2 R values identical:", got2 == want2, got2)
    print(" Table 3 values identical:", [x for x in nums[2] if x not in feeds] == want3)
    print(" Table 4 values identical:", [x for x in nums[3] if x not in feeds] == want4)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    main()
