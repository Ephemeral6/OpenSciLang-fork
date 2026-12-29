#!/usr/bin/env python3
"""Independent verification script for He et al. (2023),
Hydrol. Earth Syst. Sci., 27, 169-190 (doi:10.5194/hess-27-169-2023),
and OpenSciLang legacy-84e917684c7a.

Pure Python 3.12 stdlib only. Zero bare asserts.
"""

from fractions import Fraction
import math


def check(cond: bool, msg: str) -> None:
    if not cond:
        raise SystemExit(f"CHECK FAILED: {msg}")


def csi_of(pod: Fraction, far: Fraction) -> Fraction:
    return Fraction(1, 1) / (Fraction(1, 1) / pod + Fraction(1, 1) / (1 - far) - 1)


def pearson(xs, ys) -> float:
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    return float(num) / math.sqrt(float(sum((x - mx) ** 2 for x in xs) * sum((y - my) ** 2 for y in ys)))


def eq12_cc(xs, ys):
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den2 = sum(((x - mx) ** 2) * ((y - my) ** 2) for x, y in zip(xs, ys))
    return None if den2 == 0 else float(num) / math.sqrt(float(den2))


def main() -> None:
    print("=== [1] Eq. (12) single-summation denominator ===")
    for n in (4, 100):
        v = [Fraction(2 if i % 2 == 0 else 0) for i in range(n)]
        e = eq12_cc(v, v)
        check(abs(pearson(v, v) - 1.0) < 1e-12 and abs(e - math.sqrt(n)) < 1e-12, f"n={n}")
        print(f"  alternating n={n:3d}: true=1.0000, Eq.(12)={e:.4f}")
    lin = [Fraction(i) for i in range(10)]
    print(f"  linear n=10: true={pearson(lin,lin):.4f}, Eq.(12)={eq12_cc(lin,lin):.4f}")
    s_o = [Fraction(2), Fraction(0), Fraction(1), Fraction(1)]
    p_o = [Fraction(1), Fraction(1), Fraction(2), Fraction(0)]
    check(abs(pearson(s_o, p_o)) < 1e-12 and eq12_cc(s_o, p_o) is None, "orthogonal 0/0")
    print("  orthogonal n=4: true=0.0000, Eq.(12)=0/0")

    print("\n=== [2] Eqs. (9)-(11) 1/n mean-rate loss & Jensen gap ===")
    n = 100
    po = Fraction(20)
    pm = [Fraction(8) + Fraction(8 * i, n - 1) for i in range(n)]
    r10 = po - sum(pm) / n
    tot = sum(pm)
    lams = [x / tot for x in pm]
    m_pub = sum(x + lam * r10 for x, lam in zip(pm, lams)) / n
    m_cor = sum(x + n * lam * r10 for x, lam in zip(pm, lams)) / n
    check(m_pub == Fraction(1208, 100) and m_cor == po, "Eq10-11")
    print(f"  target=20.00, mean(p^m)=12.00: Eq.(10)-(11)={float(m_pub):.2f} (restores 1%), corrected={float(m_cor):.2f}")
    f_m = lambda sn, so, nv: 100.0 * (sn - so) + 20.0 * (sn ** 3) + 5.0 * (1.0 - math.exp(-2.0 * nv))
    pc = f_m(0.30, 0.20, 0.40)
    pf = 0.5 * (f_m(0.20, 0.20, 0.10) + f_m(0.40, 0.20, 0.70))
    print(f"  Jensen gap: p_10(mean)={pc:.4f} vs mean(p_1)={pf:.4f} (diff={pf-pc:+.4f} mm/d)")

    print("\n=== [3] Fig. 7b & Fig. 8 CSI identity & Jensen bounds ===")
    h = Fraction(5, 1000)
    o_mid = csi_of(Fraction(84, 100), Fraction(52, 100))
    d_mid = csi_of(Fraction(88, 100), Fraction(47, 100))
    d_lo = csi_of(Fraction(88, 100) - h, Fraction(47, 100) + h)
    d_hi = csi_of(Fraction(88, 100) + h, Fraction(47, 100) - h)
    check(d_lo == Fraction(21, 43) and d_mid == Fraction(1166, 2359) and d_lo > Fraction(485, 1000), "Fig 7b")
    print(f"  Fig.7a Orig (0.84,0.52,0.44): exact={float(o_mid):.5f}")
    print(f"  Fig.7b Down (0.88,0.47,0.48): exact={d_mid}={float(d_mid):.5f}, box=[{float(d_lo):.5f}, {float(d_hi):.5f}] > 0.485")
    j_rep = csi_of(Fraction(84, 100), Fraction(50, 100))
    j_wst = csi_of(Fraction(84, 100) + h, Fraction(50, 100) - h)
    pt_wst = csi_of(Fraction(84, 100) + h, Fraction(54, 100) - h)
    check(j_rep == Fraction(21, 46) and j_wst < Fraction(465, 1000) and pt_wst < Fraction(435, 1000), "Fig 8")
    print(f"  Fig.8 Orig Jensen: rep={j_rep}={float(j_rep):.5f}, worst={float(j_wst):.5f} < 0.465; pt@FAR=0.535: {float(pt_wst):.5f} < 0.435")

    print("\n=== [4] Table 1 monthly vs Fig. 7 overall ===")
    t1 = [
        ("Jan", 93, 84, 49, 47, 636, 14, 76, 43, 48, 614, 10),
        ("Feb", 85, 86, 49, 47, 683,  7, 78, 42, 50, 651,  2),
        ("Mar", 93, 89, 45, 52, 627, -3, 83, 40, 54, 610, -6),
        ("Apr", 90, 89, 45, 51, 567,  9, 85, 41, 53, 544,  5),
        ("May", 93, 90, 46, 50, 478,  5, 86, 42, 53, 459,  1),
        ("Jun", 90, 90, 48, 49, 331, 15, 86, 43, 52, 318, 11),
        ("Jul", 93, 90, 49, 48, 272, 24, 86, 44, 52, 264, 19),
        ("Aug", 93, 90, 50, 48, 205, 14, 86, 44, 51, 204,  9),
        ("Sep", 90, 90, 51, 47, 274, 34, 86, 45, 50, 269, 27),
        ("Oct", 93, 89, 51, 46, 434, 12, 86, 45, 50, 422,  8),
        ("Nov", 90, 89, 50, 47, 618, 10, 85, 45, 50, 599,  6),
        ("Dec", 93, 88, 51, 46, 566, 14, 84, 45, 50, 557, 11),
    ]
    td = sum(r[1] for r in t1)
    check(td == 1096 and all(r[7] < r[2] for r in t1), "Table 1 days & 12/12 POD drop")
    for r in t1:
        for p, f, c in ((r[2], r[3], r[4]), (r[7], r[8], r[9])):
            fp, ff, fc = Fraction(p, 100), Fraction(f, 100), Fraction(c, 100)
            check(csi_of(fp - h, ff + h) <= fc + h and csi_of(fp + h, ff - h) >= fc - h, f"CSI {r[0]}")
    o_rms = math.sqrt(sum(r[1] * (r[5] / 100) ** 2 for r in t1) / td)
    d_rms = math.sqrt(sum(r[1] * (r[10] / 100) ** 2 for r in t1) / td)
    print(f"  Table 1 RMS RMSE: Orig={o_rms:.4f} (Fig.7a=4.99), Down={d_rms:.4f} (Fig.7b=4.83)")
    print(f"  Table 1 mean POD: {sum(r[2] for r in t1)/1200:.4f} -> {sum(r[7] for r in t1)/1200:.4f} (12/12 dropped)")
    print(f"  Convex-hull breaches: Down POD 0.88>0.865, Down FAR 0.47>0.455, Orig CSI 0.44<0.455")

    print("\n=== [5] Station count & Yan et al. (2021) RMSE ===")
    print(f"  Sect 4.3.2 RMSE counts: 886 - 728 = {886-728} ({(886-728)/1027*100:.2f}%)")
    print(f"  Yan et al. 6.06 vs SMPD 4.83: +{(6.06-4.83)/4.83*100:.1f}% higher")
    print("ALL W6-T2 CHECKS PASSED.")


if __name__ == "__main__":
    main()
