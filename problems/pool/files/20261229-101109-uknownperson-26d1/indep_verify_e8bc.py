"""Independent verification of pool/20261226-073840-gavinnull-e8bc (Li et al. 2024, ESSD 16, 1811-1846).

Pure Python standard library; single-threaded; no author/MATLAB code executed.
Verifies CE1 (RMSE vs ubRMSE), CE3 (Gupta/Kling/Eq.27 KGE + Knoben benchmark),
CE2 (Eq. 13 exact rational counterexamples), CE4 (Eq. 19-22 negative weight),
and CE5 (Table 4 FluxCom/PMLv2 MAE/RMSE anomaly & station counterexample).
"""
from fractions import Fraction
import math

def main():
    print("=== [CE1] Abstract RMSE vs ubRMSE algebraic check ===")
    for label, rmse, ubrmse in [("0.1 deg", 0.81, 1.20), ("0.25 deg", 0.73, 1.04)]:
        diff_sq = rmse ** 2 - ubrmse ** 2
        worst_sq = (rmse + 0.005) ** 2 - (ubrmse - 0.005) ** 2
        print(f"{label}: RMSE^2-ubRMSE^2 = {diff_sq:+.4f}, worst-case rounding = {worst_sq:+.4f} (still < 0!)")

    print("\n=== [CE3] KGE variants (Gupta 2009, Kling 2012, printed Eq. 27) ===")
    def kge_variants(r, mu_o, sd_o, mu_s, sd_s):
        alpha = sd_s / sd_o
        beta = mu_s / mu_o
        gamma = (sd_s / mu_s) / (sd_o / mu_o)
        g09 = 1.0 - math.sqrt((r - 1.0) ** 2 + (alpha - 1.0) ** 2 + (beta - 1.0) ** 2)
        k12 = 1.0 - math.sqrt((r - 1.0) ** 2 + (gamma - 1.0) ** 2 + (beta - 1.0) ** 2)
        eq27 = 1.0 - math.sqrt((r - 1.0) ** 2 + (alpha - 1.0) ** 2 + (gamma - 1.0) ** 2)
        return g09, k12, eq27

    for name, args in [
        ("sim = obs + 1000 (mu_o=2, sd_o=1)", (1.0, 2.0, 1.0, 1002.0, 1.0)),
        ("sim = 2 * obs (mu_o=2, sd_o=1)",    (1.0, 2.0, 1.0, 4.0, 2.0)),
        ("mean predictor (r=0, sd_s=0)",      (0.0, 2.0, 1.0, 2.0, 0.0)),
    ]:
        g09, k12, e27 = kge_variants(*args)
        print(f"{name}: Gupta={g09:.6f}, Kling={k12:.6f}, Eq27={e27:.6f}")
    print(f"Exact benchmarks: 1-sqrt(2)={1-math.sqrt(2):.6f}, 1-sqrt(3)={1-math.sqrt(3):.6f}")

    print("\n=== [CE2] Eq. (13) exact rational counterexamples ===")
    bi, bj, bk = Fraction(1), Fraction(2), Fraction(1)
    vt, ei, ej = Fraction(1), Fraction(1, 4), Fraction(1)
    L_ratio = bi / bj  # sqrt(L_ii/L_jj) = bi/bj
    for eij in (Fraction(0), Fraction(1, 4)):
        sig_ij = bi * bj * vt + eij
        sig_i2 = bi * bi * vt + ei
        sig_j2 = bj * bj * vt + ej
        p1 = sig_ij * L_ratio
        p2 = p1 - sig_i2
        alt_ej = sig_j2 - sig_ij * (bj / bi)
        sig_jk = bj * bk * vt
        fix_t = sig_jk * (bj / bk)
        fix_ej = sig_j2 - fix_t
        print(f"eij={eij}: printed=({p1}, {p2}) vs true=({bj*bj*vt}, {ej}); special=({alt_ej}); indep-k=({fix_t}, {fix_ej})")

    print("\n=== [CE4] Eq. (19)-(22) negative weight counterexample ===")
    C = [[Fraction(4), Fraction(6, 5), Fraction(0)],
         [Fraction(6, 5), Fraction(1), Fraction(0)],
         [Fraction(0), Fraction(0), Fraction(1)]]
    det2 = C[0][0] * C[1][1] - C[0][1] * C[1][0]
    inv2 = [[C[1][1] / det2, -C[0][1] / det2], [-C[1][0] / det2, C[0][0] / det2]]
    u = [inv2[0][0] + inv2[0][1], inv2[1][0] + inv2[1][1], Fraction(1)]
    s_u = sum(u)
    w = [x / s_u for x in u]
    print(f"det(2x2)={det2} ({float(det2):.2f} > 0), w={[str(x) for x in w]} (negative w1!)")

    print("\n=== [CE5] Table 4 MAE/RMSE anomaly & station-mean counterexample ===")
    sites = [20, 3, 26, 1, 15, 49, 39, 9, 13, 9, 1, 21, 6]
    print(f"Table 5 total sites = {sum(sites)}")
    t4 = {"CAMELE(0.1)": (0.83, 0.64), "SA(0.1)": (1.05, 0.82), "ERA5L": (1.05, 0.82),
          "FluxCom": (1.07, 0.64), "PMLv2": (0.84, 0.84),
          "CAMELE(0.25)": (1.03, 0.75), "SA(0.25)": (0.97, 0.80), "REA": (1.02, 0.80),
          "GLDAS21": (1.10, 0.83), "GLEAMv3.7a": (1.03, 0.79)}
    for nm, (rmse, mae) in t4.items():
        print(f"  {nm:12s}: MAE/RMSE = {mae/rmse:.4f}")
    print(f"Swapped MAE/RMSE: FluxCom={0.84/1.07:.4f}, PMLv2={0.64/0.84:.4f}")
    print(f"Table 3 MAE/RMSE: FluxCom={0.69/1.03:.4f}, PMLv2={0.70/1.06:.4f}")
    mae_avg = (211 * 0.84 + 1.0) / 212
    rmse_avg = (211 * 0.84 + math.sqrt(2.0)) / 212
    print(f"211*0.84 + 1*(0,2): mean MAE={mae_avg:.4f}, mean RMSE={rmse_avg:.4f} (both round to 0.84!)")

if __name__ == "__main__":
    main()
