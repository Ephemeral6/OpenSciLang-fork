"""Independent verification of Yang et al. (2019) Eq. (1) (conditional on
transcribed Table 1 inputs) and Hou et al. (2022) Table 2 EOL80 endpoints.
Pure Python 3.12 stdlib, zero external dependencies, zero bare asserts.
"""
from fractions import Fraction as F


def check(cond, msg):
    if not cond:
        raise SystemExit(f"CHECK FAILED: {msg}")


def e_use_eq1(cn, ec, ed, dod, t):
    return ((1 - ec) / ec + (1 - ed)) * cn * dod * t / 100


def loss_del(ec, ed):
    return ((1 - ec) / ec + (1 - ed)) / ed


def cross_lin(rows, ref, th=0.8):
    target = th * ref
    for (n0, c0), (n1, c1) in zip(rows, rows[1:]):
        if c0 >= target and c1 < target:
            return n0 + (c0 - target) / (c0 - c1) * (n1 - n0)
        if c0 >= target and c1 == target:
            return float(n1)
    return None


def main():
    lib = dict(cn=F("37.44"), ec=F("0.8292"), ed=F("0.7665"), t=300)
    lipb = dict(cn=F(37), ec=F("0.7844"), ed=F("0.8721"), t=500)
    e_lib = e_use_eq1(**lib, dod=80) / 1000
    e_lipb = e_use_eq1(**lipb, dod=80) / 1000
    check(abs(float(e_lib) - 3.949006) < 1e-5, "LIB Eq.1")
    check(abs(float(e_lipb) - 5.960845) < 1e-5, "LIPB Eq.1")
    r_dev = float(e_lipb / e_lib)
    r_thr = float(((1 - lipb["ec"]) / lipb["ec"] + 1 - lipb["ed"]) / ((1 - lib["ec"]) / lib["ec"] + 1 - lib["ed"]))
    r_del = float(loss_del(lipb["ec"], lipb["ed"]) / loss_del(lib["ec"], lib["ed"]))
    print(f"LIB={float(e_lib):.6f} kWh (+{(float(e_lib)/3.94-1)*100:.2f}%), LIPB={float(e_lipb):.6f} kWh (+{(float(e_lipb)/5.76-1)*100:.2f}%)")
    print(f"LIPB/LIB use-phase: device={r_dev:.3f}, throughput={r_thr:.3f}, delivered={r_del:.3f}")

    # Fig. 9a independent pixel readings (3570x2296 g009.png, grid-regressed -0.222180*y + 174.5983)
    readings = {
        "LIB": (98.1, 43.6, -1.5, [(2.0, 152.9, -3.5), (1.0, 98.1, -1.5), (0.5, 70.5, -1.0)]),
        "LIPB": (98.1, 62.5, -2.1, [(2.0, 133.6, -3.5), (1.0, 98.1, -2.1), (0.5, 45.2, -0.6)]),
    }
    for nm, (g0, u0, r0, cases) in readings.items():
        p0 = g0 - u0
        for k, gm, rm in cases:
            meas = gm + rm
            pred = u0 + (p0 + r0) * k
            print(f"Fig9a {nm:4s} k={k}: meas={meas:5.1f}, pred={pred:5.1f}, diff={meas-pred:+5.1f}")
    check(abs((45.2 - 0.6) - (62.5 + (98.1 - 62.5 - 2.1) * 0.5) - (-34.6)) < 0.2, "LIPB double gap")

    hou = {
        "30Q": (3.0, [(1, 2.6272), (50, 2.5428), (100, 2.455), (150, 2.400), (200, 2.3665), (250, 2.3126), (300, 2.2711), (350, 2.2085), (400, 2.0446), (450, 1.7985), (500, 1.6012), (550, 1.3195), (600, 0.8187)]),
        "50G": (4.8, [(1, 4.2679), (50, 4.2286), (100, 4.1744), (150, 4.0891), (200, 4.0113), (250, 3.9346), (300, 3.7252), (350, 3.618), (400, 3.4032), (450, 2.6421), (500, 1.636)]),
    }
    for cell, (nom, rows) in hou.items():
        c1, cn = cross_lin(rows, rows[0][1]), cross_lin(rows, nom)
        print(f"Hou {cell}: first={c1:.2f}, nominal={cn:.2f}")
    check(abs(cross_lin(hou["30Q"][1], 2.6272) - 382.56) < 0.05, "30Q first")
    check(abs(cross_lin(hou["30Q"][1], 3.0) - 150.00) < 0.05, "30Q nom")
    check(abs(cross_lin(hou["50G"][1], 4.2679) - 397.41) < 0.05, "50G first")
    check(abs(cross_lin(hou["50G"][1], 4.8) - 272.59) < 0.05, "50G nom")
    print("ALL INDEPENDENT CHECKS PASSED")


if __name__ == "__main__":
    main()
