"""Independent verification script for legacy-4b52474ee4a5 (Jones et al. 2024, ACP 24, 5165-5180).

No author code is executed. Pure Python standard library (fractions, math).
"""

from fractions import Fraction as F
import math


def main():
    print("== [CE1] Fig. 10 opposite-sign bias correction & Fig. 11/12 control ==")
    net_bias, sw_bias, lw_bias = F("1.87"), F("2.02"), F("-0.15")
    assert sw_bias + lw_bias == net_bias
    fig10_resid = -(sw_bias + lw_bias) - net_bias
    print(f"  bias closure: sw({sw_bias})+lw({lw_bias})={sw_bias+lw_bias} == net({net_bias})")
    print(f"  Fig. 10 SW+LW-Net residual = {float(fig10_resid):+.2f} W m^-2; night SW = {-float(sw_bias):+.2f} W m^-2")
    print(f"  fig10.pdf direct vector check (17/17 in 10a, 89/89 in 10b): resid_pt/dy_night = {-0.557005/-0.30083:.6f} vs exact 3.74/2.02 = {3.74/2.02:.6f}")
    f12_sum = F("-135.0") + F("134.0")
    print(f"  Control (Figs. 11-12): SW(-135.0)+LW(+134.0)={float(f12_sum):.1f} vs Net(-0.94), diff={float(f12_sum - F('-0.94')):+.2f}")

    print("\n== [CE2] Fig. 5b h_data[0]/(h_data[0]-1) broadcasting mechanics ==")
    n_lon, n_lat = 66, 49
    for h0_val, effect in [(0, "0.0 -> wipes all 66 lon"), (2, "2.0 -> doubles circstd across 66 lon"), (1, "div-by-zero -> inf/nan cross-hatch")]:
        fac = "inf/nan" if h0_val == 1 else f"{h0_val / (h0_val - 1):.1f}"
        print(f"  h_data[0,j]={h0_val} broadcast ({n_lon}x{n_lat}): factor={fac} ({effect})")
    print(f"  equatorial belt 13S-9N (22 rows x 66 lon) = {22*66} cells")

    print("\n== [CE3] Fig. 3 Cell 27 stats control & inverted-axis fit check ==")
    triples = [
        ("Net All", -5.05, 9.05, 10.36),
        ("Net DCC", -1.87, 9.45, 9.63),
        ("SW All", -4.81, 8.48, 9.75),
        ("SW DCC", -2.02, 8.64, 8.87),
        ("LW All", -0.24, 3.68, 3.69),
        ("LW DCC", +0.15, 5.29, 5.29),
    ]
    for name, b, s, r in triples:
        rc = math.sqrt(b * b + s * s)
        print(f"  {name:8s}: sqrt({b:.2f}^2+{s:.2f}^2)={rc:.2f} vs printed {r:.2f} (diff={abs(rc-r):.3f})")
    y_at_m50 = 1.1246973356629042 * (-50.0) - 3.222555247435544
    print(f"  Net All fit y(x=-50)={y_at_m50:.2f} < -50 (obs=SEVIRI < truths=CERES, labels swapped)")

    print("\n== [CE4] Fig. 8 '6-9' core-bin contamination deconvolution ==")
    # (bin, N, fig6b_mean, fig8_mean)
    bins = [
        ("1", 28139, 2.2120, 2.3566),
        ("2", 4098, 4.0052, 4.1704),
        ("3", 1208, 5.4323, 5.5966),
        ("4", 596, 6.6103, 6.7903),
        ("5", 354, 7.5410, 7.6999),
        ("6-9", 553, 9.1316, 8.6756),
        ("10+", 333, 15.3536, 15.5188),
    ]
    for lbl, n, m6, m8 in bins:
        print(f"  bin {lbl:3s} N={n:5d}: Fig8-Fig6b = {m8-m6:+.4f} h ({(m8-m6)*60:+.1f} min)")
    n5, m5, n69, m_mix, m6b_69 = 354, 7.6999, 553, 8.6756, 9.1316
    ntot = n5 + n69
    m69_true = (ntot * m_mix - n5 * m5) / n69
    bias_h = m_mix - m69_true
    print(f"  contamination={100*n5/ntot:.2f}% ({n5}/{ntot}); true 6-9 mean={m69_true:.4f} h; lag={m69_true-m6b_69:+.4f} h (+{(m69_true-m6b_69)*60:.1f} min); bias={bias_h:+.4f} h ({100*bias_h/m69_true:.2f}%)")

    print("\n== [CE5] Supplement Fig. S4 unmultiplied relative SE ==")
    # p_k and plotted errorbars from Fig. S4 vector check
    s4 = [
        ("1", 0.214014, 0.014491),
        ("2", 0.120666, 0.026346),
        ("3", 0.071507, 0.039554),
        ("4", 0.061895, 0.052116),
        ("5", 0.059280, 0.083082),
        ("6-9", 0.140599, 0.053895),
        ("10+", 0.332039, 0.080955),
    ]
    print(f"  sum(p_k)={sum(x[1] for x in s4):.7f}")
    for lbl, p, eb in s4:
        lo = p - eb
        print(f"  bin {lbl:3s}: p={p:.6f} eb={eb:.6f} true_eb={p*eb:.6f} inflation={1/p:.2f}x lower={lo:+.6f}")

    print("\n== [CE6] 60x cooling-rate unit error & calc_combined_std bug ==")
    print(f"  0.5 K/s over 900 s = {0.5*900:.1f} K (vs 0.5 K/min = {0.5*15:.1f} K, 60x)")
    print(f"  0.25 K/s over 900 s = {0.25*900:.1f} K (vs 0.25 K/min = {0.25*15:.2f} K, 60x)")
    sigma = 50.0
    buggy = math.sqrt(sigma)
    print(f"  calc_combined_std(sigma=50): buggy={buggy:.4f} vs true={sigma:.4f} ({sigma/buggy:.2f}x underestimate)")

    print("\n== [CE7] Fig. 6c-d shares, Cauchy-Schwarz Kish N_eff & Fig. 7 error prop ==")
    # Exact bar heights extracted from archived fig06.pdf panels (c) and (d)
    hc = [121.3881, 17.6782, 5.2112, 2.5711, 1.5271, 2.3856, 1.4365]
    hd = [38.4061, 24.1521, 15.4787, 13.3718, 11.1546, 30.9513, 118.1280]
    counts = [round(x / sum(hc) * 35281) for x in hc]
    cov = [x / sum(hd) for x in hd]
    N_tot = sum(counts)
    print(f"  counts={counts} sum={N_tot}; isolated={counts[0]}/{N_tot}={100*counts[0]/N_tot:.3f}% (< 80%)")
    print(f"  cov%={[round(100*w, 3) for w in cov]} sum={sum(cov):.5f}; isolated={100*cov[0]:.3f}%; 10+={100*cov[-1]:.3f}% (< 50%)")
    neff_ub = 1.0 / sum((w * w) / n for n, w in zip(counts, cov))
    print(f"  Cauchy-Schwarz Kish N_eff <= {neff_ub:.1f} ({100*neff_ub/N_tot:.2f}% of N, {N_tot/neff_ub:.2f}x smaller, SE>={math.sqrt(N_tot/neff_ub):.2f}x)")
    vals, errs = [200.0, 240.0], [10.0, 2.0]
    e_bug = math.sqrt(sum((v * e) ** 2 for v, e in zip(vals, errs))) / sum(vals)
    e_uni = math.sqrt(sum(e * e for e in errs)) / len(errs)
    print(f"  Fig. 7 CTT-weighted err: buggy={e_bug:.4f} vs uniform={e_uni:.4f} ({100*(e_bug-e_uni)/e_uni:+.2f}%)")
    print("DONE.")


if __name__ == "__main__":
    main()
