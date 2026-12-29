import math
import time
from fractions import Fraction as F
import mpmath as mp

mp.mp.dps = 50


def main():
    t0 = time.perf_counter()
    c_int = F(29979245800)
    c50 = mp.mpf(29979245800)
    statv_to_v = c_int / 10**8
    dt = 40

    def pulse_exact(Bz, u, A, tau, dt_v=dt):
        if Bz == 0 or u <= 0 or A <= 0 or dt_v != dt or tau < dt_v or tau % dt_v != 0:
            raise ValueError("invalid domain")
        phi = Bz * A
        cE = u * Bz
        four_pi_rho = (Bz * Bz) / (u * u)
        VA = abs(Bz) / F(abs(Bz.numerator), abs(Bz.denominator)) * u  # exact positive root of Bz^2/(4pi rho) = u^2
        assert VA * VA == (Bz * Bz) / four_pi_rho
        eightpi_F = four_pi_rho * u * u * VA
        r1 = eightpi_F * A * tau
        r2 = tau * cE * phi
        assert r1 == r2
        return {"phi": phi, "cE": cE, "four_pi_rho": four_pi_rho, "VA": VA, "eightpi_F": eightpi_F, "r1": r1, "r2": r2}

    print("=== [A] Exact Gauss-cgs special case: Bz=+-300 G, u=1e5 cm/s, A=1e15 cm^2, tau=120 s ===")
    rp = pulse_exact(F(300), F(10**5), F(10**15), F(120))
    rn = pulse_exact(F(-300), F(10**5), F(10**15), F(120))
    assert rp["r1"] == rn["r1"] == 108 * 10**25
    assert rn["phi"] == -rp["phi"] and rn["cE"] == -rp["cE"]
    assert rp["four_pi_rho"] == F(9, 10**6)
    print(f"  phi_z(+300) = {rp['phi']} Mx  phi_z(-300) = {rn['phi']} Mx")
    print(f"  c*E_perp(+300) = {rp['cE']}  c*E_perp(-300) = {rn['cE']}")
    print(f"  4*pi*rho = {rp['four_pi_rho']}  rho = {mp.nstr(mp.mpf(9)/mp.mpf(10**6)/(4*mp.pi), 6)} g/cm^3")
    print(f"  V_A = {rp['VA']} cm/s  8*pi*F = {rp['eightpi_F']}  8*pi*E = {rp['r1']} (sign-flip invariant: True)")

    print("\n=== [B] Unit conversions (50-digit mpmath) ===")
    e_statv = mp.mpf(rp["cE"].numerator) / c50
    e_vcm = e_statv * (c50 / mp.mpf(10**8))
    e_erg = mp.mpf(rp["r2"].numerator) / (8 * mp.pi)
    f_cgs = mp.mpf(rp["eightpi_F"].numerator) / (8 * mp.pi)
    d_km = mp.sqrt(mp.mpf(10**15) / mp.pi) / mp.mpf(10**5)
    print(f"  E_perp = {mp.nstr(e_statv, 10)} statV/cm = {mp.nstr(e_vcm, 6)} V/cm")
    print(f"  E_A = {mp.nstr(e_erg, 6)} erg  F = {mp.nstr(f_cgs, 6)} erg/cm^2/s = {mp.nstr(f_cgs*mp.mpf('1e-3'), 6)} W/m^2")
    print(f"  d = sqrt(A/pi) = {mp.nstr(d_km, 5)} km")

    print("\n=== [C] Continuous scale table & 5 kW/m^2 flux comparison ===")
    stv = c50 / mp.mpf(10**8)
    for ev in [mp.mpf("0.1"), mp.mpf("1.0")]:
        es = ev / stv
        for phi in [mp.mpf("1e17"), mp.mpf("5e17")]:
            for t in [40, 180]:
                E = c50 * t * es * phi / (8 * mp.pi)
                print(f"  E_perp={mp.nstr(ev,2)} V/cm phi={mp.nstr(phi,2)} Mx tau={t:3d} s -> E={mp.nstr(E,4)} erg")
    for ev in [mp.mpf("0.1"), mp.mpf("1.0")]:
        es = ev / stv
        bz_5kw = 8 * mp.pi * mp.mpf("5e6") / (c50 * es)
        print(f"  F=5 kW/m^2 at E_perp={mp.nstr(ev,2)} V/cm -> Bz={mp.nstr(bz_5kw, 5)} G")
    for ev in [mp.mpf("0.1"), mp.mpf("1.0")]:
        es = ev / stv
        for B in [100, 300, 500]:
            u_kms = c50 * es / B / mp.mpf(10**5)
            print(f"  E_perp={mp.nstr(ev,2)} V/cm Bz={B} G -> u={mp.nstr(u_kms, 5)} km/s")
    f_list = [mp.nstr(mp.mpf(10**5) * B * B / (8 * mp.pi) * mp.mpf("1e-3"), 5) for B in [100, 300, 500]]
    print(f"  F(u=1 km/s, Bz=100,300,500 G) [W/m^2] = {f_list}")

    print("\n=== [D] Nyquist sampling boundary ===")
    print(f"  dt={dt} s -> f_s=0.025 Hz, f_N=0.0125 Hz, P_N=2*dt={2*dt} s")
    for P in [130, 400, 40]:
        print(f"  period {P} s > {2*dt} s: {P > 2*dt}")

    print("\n=== [E] Viewing angle from (604\"E, 125\"S) ===")
    rr = mp.sqrt(mp.mpf(604**2 + 125**2))
    for rs in [mp.mpf("944.0"), mp.mpf("945.4"), mp.mpf("947.0")]:
        th = mp.degrees(mp.asin(rr / rs))
        ct = mp.cos(mp.radians(th))
        fac = (mp.cos(mp.radians(39)) / ct) ** 2
        print(f"  R_sun={mp.nstr(rs,5)}\" r={mp.nstr(rr,5)}\" theta={mp.nstr(th,5)} deg cos={mp.nstr(ct,5)} (cos39/cos)^2={mp.nstr(fac,5)}")

    print("\n=== [F] Rejected inputs & discrete cadence guard ===")
    bads = [
        ("Bz=0", (F(0), F(10**5), F(10**15), F(120), 40)),
        ("u=0", (F(300), F(0), F(10**15), F(120), 40)),
        ("A=0", (F(300), F(10**5), F(0), F(120), 40)),
        ("tau=20", (F(300), F(10**5), F(10**15), F(20), 40)),
        ("tau=180(off-grid)", (F(300), F(10**5), F(10**15), F(180), 40)),
        ("dt=0", (F(300), F(10**5), F(10**15), F(120), 0)),
        ("dt=20", (F(300), F(10**5), F(10**15), F(120), 20)),
    ]
    for lbl, args in bads:
        try:
            pulse_exact(*args)
            raise AssertionError(f"Should reject {lbl}")
        except ValueError:
            print(f"  rejected {lbl}")

    print(f"\nElapsed: {time.perf_counter() - t0:.2f} s")


if __name__ == "__main__":
    main()
