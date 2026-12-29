"""Independent Decimal verification for legacy-b0867ae5aee7 (Kyvala et al., 2020)."""

from __future__ import annotations

from decimal import Decimal as D, getcontext

getcontext().prec = 50

MEV = D("1.602176634e-22")     # J per meV (exact SI)
MU_B = D("9.2740100783e-24")   # J/T (CODATA 2018)
MU0 = D("1.25663706212e-6")    # N/A^2 (CODATA 2018)
A3 = D("1e-30")                # m^3 per A^3


def vol_window(x: D, unit: D, y: D, h: D = D("0.005")) -> tuple[D, D]:
    if x * y <= 0:
        raise ValueError("per-cell and per-volume values must share a nonzero sign")
    ax, ay = abs(x), abs(y)
    lo = (ax - h) * unit / ((ay + h) * D("1e6") * A3)
    hi = (ax + h) * unit / ((ay - h) * D("1e6") * A3)
    return lo, hi


def main() -> None:
    a, c = D("4.968"), D("8.098")
    v_exp = (D(3).sqrt() / D(2)) * a * a * c
    v_rel = D("179")
    print(f"V_exp = {v_exp:.6f} A^3, c/a = {c/a:.4f}, V_rel = {v_rel} A^3")

    rows = [
        ("Fe2Hf",           D("-0.57"), D("13.48"), D("-0.54"), D("0.72"), v_exp),
        ("alloy_unrelaxed", D("0.88"),  D("10.48"), D("0.82"),  D("0.55"), v_exp),
        ("alloy_relaxed",   D("1.37"),  D("10.93"), D("1.27"),  D("0.57"), v_rel),
    ]
    print("== 1. Inverse Volume Windows (Decimal, half-ULP both sides) ==")
    for name, mae, mom, k1, ms, v_st in rows:
        for lbl, x, u, y in [("K1", mae, MEV, k1), ("Ms", mom, MU_B, ms)]:
            lo, hi = vol_window(x, u, y)
            at_173 = x * u / (D("173") * A3 * D("1e6"))
            at_exp = x * u / (v_exp * A3 * D("1e6"))
            at_179 = x * u / (v_rel * A3 * D("1e6"))
            ok = lo <= v_st <= hi
            print(
                f"  {name:16s} {lbl}: printed={y:+.2f} at_173={at_173:+.4f} at_Vexp={at_exp:+.4f} "
                f"at_179={at_179:+.4f} V_win=[{lo:.2f}, {hi:.2f}] stated={v_st:.2f} {'OK' if ok else 'FAIL'}"
            )

    print("== 2. Anisotropy Field Checks (Relaxed Alloy) ==")
    mae, mom = D("1.37"), D("10.93")
    b_same = D(2) * mae * MEV / (mom * MU_B)
    b_mixed = b_same * v_rel / v_exp
    b_mixed_173 = b_same * v_rel / D("173")
    b_mixed_13745 = D(2) * D("1.3745") * MEV / (mom * MU_B) * (v_rel / v_exp)
    print(f"  same volume:        mu0*H_A={b_same:.4f} T, H_A={b_same/MU0/D('1e6'):.4f} MA/m")
    print(f"  mixed (V_exp,179):  mu0*H_A={b_mixed:.4f} T, H_A={b_mixed/MU0/D('1e6'):.4f} MA/m")
    print(f"  mixed (173,179):    mu0*H_A={b_mixed_173:.4f} T, H_A={b_mixed_173/MU0/D('1e6'):.4f} MA/m")
    print(f"  mixed 1.3745 meV:   mu0*H_A={b_mixed_13745:.4f} T, H_A={b_mixed_13745/MU0/D('1e6'):.4f} MA/m")
    print(f"  4.5 T / mu0:        {D('4.5')/MU0/D('1e6'):.4f} MA/m")

    print("== 3. Negative Control (Sign Mismatch Rejected) & Comparison Ratio ==")
    rejected = False
    try:
        vol_window(D("0.88"), MEV, D("-0.82"))
    except ValueError:
        rejected = True
    print(f"  sign_mismatch_rejected={rejected}")
    ku_y = D("0.93e5") * D("0.1") / D("1e6")
    k1_179 = mae * MEV / (v_rel * A3 * D("1e6"))
    print(f"  Yamazaki Ku={ku_y} MJ/m^3, K1(179)/Ku={k1_179/ku_y:.2f}x, 1.27/Ku={D('1.27')/ku_y:.2f}x")


if __name__ == "__main__":
    main()
