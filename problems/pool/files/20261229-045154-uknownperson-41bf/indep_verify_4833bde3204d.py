"""Independent verification script for pool/legacy-4833bde3204d
(Kadantsev et al., NPG 31, 395-408, 2024: EFB turbulence closure audit).

Single-threaded, stdlib-only, low memory (<50 MB), fast (<10 s).
"""

from fractions import Fraction as F
import math
import pathlib
import re

SCRATCH = pathlib.Path(".")


def dump_xml_checks():
    npg = (SCRATCH / "npg_efb.xml").read_text("utf-8")
    print("=== 0. NPG XML EQUATIONS & TEXT CHECKS ===")
    want = {
        "Ch1.E8", "Ch1.E9", "Ch1.E10", "Ch1.E13", "Ch1.E16", "Ch1.E17",
        "Ch1.E18", "Ch1.E19", "Ch1.E21", "Ch1.E25", "Ch1.E26",
        "Ch1.E31", "Ch1.E35", "Ch1.E36", "Ch1.E37", "Ch1.E38", "Ch1.E39",
    }
    for m in re.finditer(r'<disp-formula[^>]*id="([^"]+)"[^>]*>(.*?)</disp-formula>', npg, re.S):
        fid = m.group(1)
        if fid in want:
            txt = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", m.group(2))).strip()
            print(f"  [{fid}] {txt[:240]}")
    for kw in ("thermal conductivity", "dissipation time", "monotonically decreases", "relative error of this approximation", "Ri = 0.17"):
        hits = list(re.finditer(re.escape(kw), npg, re.I))
        snip = ""
        if hits:
            h = hits[0]
            snip = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", npg[max(0, h.start()-40):h.end()+90])).strip()
        print(f"  [TXT '{kw}'] ({len(hits)}): {snip[:160]}")


def main():
    dump_xml_checks()
    k = F(2, 5)
    rinf = F(1, 5)
    c1tk, c2tk, c3tk = F(2, 25), F(2, 5), F(2, 1)
    cth, cnab = F(41, 50), F(-4, 5)
    cpr = F(13, 20)
    c1tf, c2tf = F(17, 100), F(31, 50)
    c1thk, c2thk, c3thk = F(40, 1), F(480, 1), F(900, 1)

    def ri_f(z):
        return (float(k) * z) / (1.0 + float(k / rinf) * z)

    def ttk(z):
        return (float(c1tk) * z + float(c2tk)) / (z + float(c3tk))

    def tthk(z):
        return (float(c1thk) * z + float(c2thk)) / (z + float(c3thk))

    def az(z):
        rf = ri_f(z)
        return float((1 - cth) / (1 + cnab)) * (rf / (1.0 - rf)) * tthk(z) / (1.0 - math.exp(-float(cpr) * z))

    def tek2(z):
        return (2.0 * az(z) / (1.0 - ri_f(z))) * ttk(z)

    def ri_der(z):
        return ri_f(z) * float(c1tf / (1 + cnab)) * math.exp(float(cpr - c2tf) * z)

    def ri_prt(z):
        return ri_f(z) * float(c1tf / (1 + cnab)) * math.exp(-float(cpr - c2tf) * z)

    print("\n=== 1. Baseline: Table 1, Fig. 3, Neutral Limits ===")
    t1 = [
        ("Re40Ri006", 40000, 639.96, 38.40), ("Re40Ri008", 40000, 525.51, 31.53),
        ("Re40Ri009", 40000, 439.96, 26.40), ("Y8Re40Ri006", 40000, 639.30, 38.36),
        ("Y8Re40Ri008", 40000, 524.21, 31.45), ("Re80Ri008", 80000, 1001.11, 30.03),
        ("Re80Ri009", 80000, 912.07, 27.36), ("Re80Ri010", 80000, 816.91, 24.51),
        ("Re80Ri011", 80000, 684.19, 20.53), ("Re120Ri008", 120000, 1328.72, 26.57),
    ]
    ok_t1 = sum(1 for _, re_v, ret, avt in t1 if round(2400.0 * ret / re_v, 2) == avt)
    print(f"  Table 1 matches: {ok_t1}/10")
    print(f"  Fig. 3 inversion: {F(1025,1000)/F(125,100)}, {-F(1,1)/F(125,100)}")
    az0 = ((1 - cth) / (1 + cnab)) * k * (c2thk / c3thk) / cpr
    print(f"  Neutral: Az={az0} ({float(az0):.6f}), PrT={c1tf/(1+cnab)} ({float(c1tf/(1+cnab)):.4f}), (tau/EK)^2={2*az0*(c2tk/c3tk)} ({float(2*az0*(c2tk/c3tk)):.6f})")

    print("\n=== 2. Finding 1: Eq. (39) flipped sign ===")
    de = cpr - c2tf
    zp = (-1.0 + math.sqrt(1.0 + 8.0 / float(de))) / 4.0
    print(f"  exponent: derived=+{de}, printed=-{de}")
    print(f"  printed peak: z/L={zp:.6f}, Ri_max={ri_prt(zp):.6f}")
    for z in (5.0, 40.0):
        print(f"  z/L={z:.0f}: der={ri_der(z):.6f} prt={ri_prt(z):.6f} ratio={ri_der(z)/ri_prt(z):.3f}x")

    print("\n=== 3. Finding 2: Realizability & Identifiability ===")
    az_inf = ((1 - cth) / (1 + cnab)) * (rinf / (1 - rinf)) * c1thk
    tek2_inf = (2 * az_inf / (1 - rinf)) * c1tk
    c1_az1 = ((1 + cnab) / (1 - cth)) * ((1 - rinf) / rinf)
    az_cs = 1 - c1tk / (2 * (1 - rinf))
    c1_cs = az_cs * c1_az1
    print(f"  exact inf: Az->{az_inf}, (tau/EK)^2->{tek2_inf} ({float(tek2_inf):.2f})")
    print(f"  ceilings: Az<=1: {c1_az1} ({float(c1_az1):.4f}), CS: {c1_cs} ({float(c1_cs):.4f}), Az<=1/3: {c1_az1/3} ({float(c1_az1/3):.4f})")

    def min1d(fn, lo, hi):
        for _ in range(120):
            m1, m2 = lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0
            if fn(m1) < fn(m2):
                hi = m2
            else:
                lo = m1
        xm = 0.5 * (lo + hi)
        return xm, fn(xm)

    def bis(fn, lo, hi):
        fl = fn(lo)
        for _ in range(120):
            mid = 0.5 * (lo + hi)
            if (fn(mid) > 0) == (fl > 0):
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    zm_az, m_az = min1d(az, 0.1, 10.0)
    zm_tk, m_tk = min1d(tek2, 0.1, 15.0)
    z_cs = bis(lambda z: tek2(z) - 4.0 * az(z) * (1.0 - az(z)), 10.0, 99.0)
    z_az1 = bis(lambda z: az(z) - 1.0, 10.0, 200.0)
    z_t1 = bis(lambda z: tek2(z) - 1.0, 100.0, 2000.0)
    print(f"  min Az={m_az:.6f} @ {zm_az:.6f} (Ri={ri_der(zm_az):.6f}); Az(5)={az(5.0):.6f}")
    print(f"  min tek2={m_tk:.6f} @ {zm_tk:.6f} (Ri={ri_der(zm_tk):.6f})")
    print(f"  CS broken: z/L>{z_cs:.6f} (Ri>{ri_der(z_cs):.6f}, Az={az(z_cs):.6f}, tek2={tek2(z_cs):.6f})")
    print(f"  Az>1: z/L>{z_az1:.6f} (Ri>{ri_der(z_az1):.6f}); tek2>1: z/L>{z_t1:.6f}")

    # Fit-interval probe
    g5 = [0.05 * i for i in range(101)]
    f0 = float(c2thk / c3thk)
    fp0 = float((c1thk - c2thk / c3thk) / c3thk)
    lin_dev = max(abs(tthk(z) - (f0 + fp0 * z)) for z in g5)
    c1cs = float(c1_cs)
    print(f"  max linear dev on [0,5]: {lin_dev:.5f} ({lin_dev/0.021*100:.1f}% of RMSE 0.021)")
    for zm in (2.0, 3.0, 5.0):
        zs = [zm * i / 100.0 for i in range(101)]
        ys = [tthk(z) for z in zs]
        def best(c3):
            num = sum((y - c1cs * z / (z + c3)) / (z + c3) for z, y in zip(zs, ys))
            den = sum(1.0 / ((z + c3)**2) for z in zs)
            c2 = num / den
            mse = sum((y - (c1cs * z + c2) / (z + c3))**2 for z, y in zip(zs, ys)) / len(zs)
            return math.sqrt(mse), c2
        c3o, rmso = min1d(lambda c3: best(c3)[0], 20.0, 300.0)
        rmso, c2o = best(c3o)
        m5 = max(abs(tthk(z) - (c1cs * z + c2o) / (z + c3o)) for z in g5)
        print(f"  [0,{zm:.0f}] C2={c2o:.2f} C3={c3o:.2f} rms={rmso:.5f} max_[0,5]={m5:.5f}")

    print("\n=== 4. Finding 3: Sign contradiction ===")
    dU, dT, KM, KH, beta = F(2), F(1), F(1, 2), F(1, 2), F(1, 5)
    tK, tth, Azx = F(10), F(5), F(1, 4)
    tau, Fz = -KM * dU, -KH * dT
    EK = (-tau * dU + beta * Fz) * tK
    EP = (-beta * Fz) * tth
    Rif_t = (beta * Fz) / (tau * dU)
    Rif_17 = -(beta * Fz) / (tau * dU)
    t_tau = KM / (2 * Azx * EK)
    print(f"  tau={tau} Fz={Fz} EK={EK} EP={EP} Rif_true={Rif_t} Rif_17={Rif_17}")
    print(f"  Eq18(Rif_t)={tau*dU*(1-Rif_t)*tK} Eq18(Rif_17)={tau*dU*(1-Rif_17)*tK} Eq19(Rif_t)={tau*dU*Rif_t*tth}")
    print(f"  Eq18+25={( -2*Azx/(1-Rif_t)*(t_tau/tK) )} vs Eq26={+(2*Azx/(1-Rif_t)*(t_tau/tK))}")

    print("\n=== 5. Finding 4: 3D dissipation 1/3 ratio ===")
    print(f"  div-free sinusoidal: {F(3,2)}/{F(9,2)} = {F(3,2)/F(9,2)}; Taylor: 5/15 = {F(5,15)}; scalar: {F(1,2)}/{F(3,2)} = {F(1,2)/F(3,2)}")
    print(f"  Eq36 g(0)={1-math.exp(0):.3f} < g(1)={1-math.exp(-0.65):.3f} < g(5)={1-math.exp(-3.25):.3f}")


if __name__ == "__main__":
    main()

