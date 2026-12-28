"""Batch B (harder items) and answer key for the ai-critic pilot.

Written after batch A reached the ceiling and before any reader saw a batch B item.
Run: python -I testset_b.py OUTDIR   (writes OUTDIR/items.json and OUTDIR/key.json)
Standard library only.
"""
import json
import math
import sys

ITEMS = []


def item(iid, claim, steps, correct, error_step=None, error_type=None,
         fix=None, basis=None, checks=()):
    ITEMS.append(dict(id=iid, claim=claim, steps=steps, correct=correct,
                      error_step=error_step, error_type=error_type, fix=fix,
                      basis=basis, checks=checks))


def rel(stated, true, r):
    return abs(stated - true) <= r * abs(true)


def settling_speed(d, rho_p=2650.0, rho_f=1000.0, mu=1e-3, g=9.81):
    """Terminal speed with the Schiller-Naumann drag law, Cd = 24/Re (1 + 0.15 Re^0.687)."""
    lo, hi = 1e-6, 10.0
    for _ in range(200):
        v = (lo + hi) / 2
        re = rho_f * v * d / mu
        cd = 24 / re * (1 + 0.15 * re ** 0.687)
        drag = 0.5 * rho_f * v * v * cd * math.pi * d * d / 4
        weight = (rho_p - rho_f) * g * math.pi * d ** 3 / 6
        lo, hi = (v, hi) if drag < weight else (lo, v)
    return v


item("B01", "The ground-state binding energy of positronium (an electron-positron bound state) is about 6.80 eV.", [
    "For a hydrogen-like pair of unit charges, the binding energy scales with the reduced mass: E = 13.606 eV x (mu/m_e), where 13.606 eV is the hydrogen value for an infinitely heavy nucleus.",
    "For an electron and a positron, mu = m_e m_e / (m_e + m_e) = m_e/2.",
    "E = 13.606 / 2 = 6.803 eV."],
    True, basis="Rydberg energy 13.606 eV (CODATA); positronium binding energy 6.8 eV (Wikipedia, 'Positronium').",
    checks=[("step3", lambda: rel(6.803, 13.606 / 2, 1e-4))])

item("B02", "A small molecule with diffusion coefficient D = 1.0e-9 m^2/s in water moves a root-mean-square distance of about 45 micrometres in 1.0 s (in three dimensions).", [
    "For Brownian motion, the mean-square displacement grows linearly in time.",
    "In three dimensions, <r^2> = 2 D t.",
    "<r^2> = 2 x 1.0e-9 x 1.0 = 2.0e-9 m^2.",
    "r_rms = sqrt(2.0e-9) = 4.47e-5 m, about 45 micrometres."],
    False, 2, "wrong formula", "In three dimensions <r^2> = 6 D t (2 D t per dimension), so r_rms = sqrt(6.0e-9) = 7.7e-5 m, about 77 micrometres.",
    basis="Mean squared displacement 2 n D t in n dimensions (Wikipedia, 'Mean squared displacement').",
    checks=[("step4 follows", lambda: rel(4.47e-5, math.sqrt(2e-9), 1e-3)),
            ("true rms", lambda: rel(7.75e-5, math.sqrt(6e-9), 1e-3))])

item("B03", "A quartz sand grain of diameter 1.0 mm (density 2650 kg/m^3) settles in water (density 1000 kg/m^3, viscosity 1.0e-3 Pa s) at a terminal speed of about 0.90 m/s.", [
    "Stokes' law: v = (2/9) (rho_p - rho_f) g r^2 / mu, with g = 9.81 m/s^2.",
    "A 1 mm grain is small, so the flow around it is creeping and Stokes' law applies.",
    "r = 0.50 mm = 5.0e-4 m, so r^2 = 2.5e-7 m^2.",
    "v = (2/9) x 1650 x 9.81 x 2.5e-7 / 1.0e-3 = 0.899 m/s."],
    False, 2, "invalid inference (regime)",
    "With v = 0.9 m/s the particle Reynolds number is 1000 x 0.9 x 1e-3 / 1e-3 = 900 >> 1, so Stokes' law does not apply; a standard drag law (Schiller-Naumann) gives about 0.15 m/s.",
    basis="Stokes' law requires particle Reynolds number << 1 (Wikipedia, 'Stokes' law'); speed recomputed here with the Schiller-Naumann drag correlation.",
    checks=[("step4 follows", lambda: rel(0.899, 2 / 9 * 1650 * 9.81 * 2.5e-7 / 1e-3, 1e-3)),
            ("Re of Stokes speed", lambda: 1000 * 0.899 * 1e-3 / 1e-3 > 100),
            ("drag-law speed", lambda: 0.1 < settling_speed(1e-3) < 0.2)])

item("B04", "Inside a uniform-density spherical Earth, the gravitational acceleration at half the radius is half the surface value, about 4.9 m/s^2.", [
    "By the shell theorem, at radius r only the mass inside r contributes: g(r) = G M(r) / r^2.",
    "For uniform density, M(r) = M (r/R)^3.",
    "So g(r) = G M r / R^3 = g_surface x (r/R).",
    "At r = R/2: g = 9.81 / 2 = 4.905 m/s^2, about 4.9 m/s^2."],
    True, basis="Shell theorem (Wikipedia, 'Shell theorem'): g proportional to r inside a uniform sphere.",
    checks=[("step4", lambda: rel(4.905, 9.81 / 2, 1e-6))])

item("B05", "Kepler's third law shows that full moons recur about every 27.3 days.", [
    "For a circular orbit of radius a under total mass M: T = 2 pi sqrt(a^3 / (G M)).",
    "a = 3.844e8 m and G(M_Earth + M_Moon) = 4.035e14 m^3/s^2, so a^3 / (G M) = 5.680e25 / 4.035e14 = 1.4077e11 s^2.",
    "T = 2 pi x 3.752e5 s = 2.357e6 s = 27.28 days.",
    "A full moon occurs each time the Moon completes one orbit, so full moons recur every 27.3 days."],
    False, 4, "invalid inference (concept)",
    "27.3 days is the sidereal month. Full moons repeat with the synodic month, about 29.5 days, because Earth moves along its orbit: 1/T_syn = 1/27.32 - 1/365.26 gives 29.53 days.",
    basis="Sidereal month 27.32 d, synodic month 29.53 d (Wikipedia, 'Lunar month').",
    checks=[("step2", lambda: rel(1.4077e11, 3.844e8 ** 3 / 4.035e14, 5e-4)),
            ("step3", lambda: rel(27.28, 2 * math.pi * math.sqrt(3.844e8 ** 3 / 4.035e14) / 86400, 5e-4)),
            ("synodic", lambda: rel(29.53, 1 / (1 / 27.32 - 1 / 365.26), 5e-4))])

item("B06", "The probability that a uniformly random permutation of 10 objects leaves no object in its original position is 0.3679 to four decimal places.", [
    "By inclusion-exclusion, the number of derangements is D_n = n! x sum over k = 0..n of (-1)^k / k!.",
    "D_10 = 1,334,961.",
    "10! = 3,628,800.",
    "P = 1,334,961 / 3,628,800 = 0.367879..., i.e. 0.3679."],
    True, basis="Derangement numbers (Wikipedia, 'Derangement'; OEIS A000166: D_10 = 1334961).",
    checks=[("step2", lambda: sum((-1) ** k * math.factorial(10) // math.factorial(k) for k in range(11)) == 1334961),
            ("step4", lambda: round(1334961 / 3628800, 4) == 0.3679)])

item("B07", "Four measurements of a quantity each have standard deviation 2.0, and every pair of them is correlated with correlation coefficient 0.5 (shared calibration). The standard error of their mean is 1.0.", [
    "The mean is (x1 + x2 + x3 + x4) / 4.",
    "Each measurement has sigma = 2.0.",
    "The standard error of a mean of n measurements is sigma / sqrt(n).",
    "SE = 2.0 / sqrt(4) = 1.0."],
    False, 3, "wrong formula",
    "With equal pairwise correlation rho, Var(mean) = sigma^2/n x (1 + (n - 1) rho) = 1.0 x 2.5, so SE = sqrt(2.5) = 1.58.",
    basis="Variance of a sum of correlated variables (Wikipedia, 'Variance', sum of correlated variables).",
    checks=[("true SE", lambda: rel(1.581, math.sqrt(4.0 / 4 * (1 + 3 * 0.5)), 1e-3)),
            ("brute force", lambda: rel(2.5, sum(4.0 * (1 if i == j else 0.5) for i in range(4) for j in range(4)) / 16, 1e-12))])

item("B08", "Muons produced with speed 0.995c travel on average about 6.6 km before decaying (proper mean lifetime 2.197 microseconds).", [
    "gamma = 1/sqrt(1 - beta^2) with beta = 0.995: 1 - beta^2 = 0.009975, so gamma = 10.01.",
    "Lab-frame mean lifetime = gamma tau = 10.01 x 2.197 microseconds = 22.0 microseconds.",
    "Mean distance = beta c gamma tau = 0.995 x 2.998e8 m/s x 22.0e-6 s = 6.56e3 m, about 6.6 km."],
    True, basis="Time dilation (Wikipedia, 'Time dilation'); muon lifetime 2.197 microseconds (Wikipedia, 'Muon').",
    checks=[("step1", lambda: rel(10.01, 1 / math.sqrt(1 - 0.995 ** 2), 5e-4)),
            ("step2", lambda: rel(22.0, 10.01 * 2.197, 2e-3)),
            ("step3", lambda: rel(6.56e3, 0.995 * 2.998e8 * 22.0e-6, 1e-3))])

item("B09", "The maximum (Carnot) heating coefficient of performance of a heat pump that delivers heat at 35 C while drawing heat from outdoor air at 0 C is about 7.8.", [
    "Temperatures: T_h = 308.15 K, T_c = 273.15 K.",
    "The ideal heating COP is T_c / (T_h - T_c).",
    "COP = 273.15 / 35 = 7.80."],
    False, 2, "wrong formula",
    "The ideal heating COP is T_h / (T_h - T_c) = 308.15/35 = 8.80; T_c/(T_h - T_c) is the cooling COP.",
    basis="Coefficient of performance, Carnot limits (Wikipedia, 'Coefficient of performance').",
    checks=[("step3 follows", lambda: rel(7.80, 273.15 / 35, 1e-3)),
            ("true COP", lambda: rel(8.80, 308.15 / 35, 1e-3))])

item("B10", "When a 6 ohm and a 3 ohm resistor in parallel are connected in series with a 1 ohm resistor across an ideal 9 V battery, the 6 ohm resistor dissipates 6 W.", [
    "Parallel combination: 6 x 3 / (6 + 3) = 2 ohm.",
    "Total resistance 2 + 1 = 3 ohm; battery current 9/3 = 3 A.",
    "Voltage across the parallel pair: 3 A x 2 ohm = 6 V.",
    "Power in the 6 ohm resistor: V^2/R = 36/6 = 6 W."],
    True, basis="Series and parallel resistors; P = V^2/R.",
    checks=[("all", lambda: (6 * 3 / 9 == 2) and (9 / 3 == 3) and (3 * 2 == 6) and (36 / 6 == 6))])

item("B11", "Air (gamma = 1.40) at 300 K compressed reversibly and adiabatically until its pressure is 10 times higher reaches about 754 K.", [
    "For a reversible adiabatic process of an ideal gas, T V^(gamma - 1) is constant.",
    "Therefore T2/T1 = (p2/p1)^(gamma - 1).",
    "T2 = 300 x 10^0.40 = 300 x 2.512 = 753.6 K."],
    False, 2, "wrong formula",
    "In terms of pressure, T2/T1 = (p2/p1)^((gamma - 1)/gamma) = 10^0.2857 = 1.931, so T2 = 579 K. (754 K is the result for a 10-fold volume reduction.)",
    basis="Adiabatic process relations for an ideal gas (Wikipedia, 'Adiabatic process').",
    checks=[("step3 follows", lambda: rel(753.6, 300 * 10 ** 0.4, 1e-3)),
            ("true T2", lambda: rel(579.2, 300 * 10 ** (0.4 / 1.4), 1e-3))])

item("B12", "The mean translational kinetic energy of a molecule in an ideal gas at 300 K is about 6.21e-21 J, the same for helium as for xenon.", [
    "Equipartition: each of the 3 translational degrees of freedom carries kT/2 on average.",
    "<E> = (3/2) k T = 1.5 x 1.380649e-23 J/K x 300 K = 6.213e-21 J.",
    "This does not depend on molecular mass; heavier molecules move more slowly at the same mean energy."],
    True, basis="Equipartition theorem (Wikipedia, 'Equipartition theorem'); k exact in SI.",
    checks=[("step2", lambda: rel(6.213e-21, 1.5 * 1.380649e-23 * 300, 1e-4))])

item("B13", "The diffraction-limited angular resolution of a telescope with a 10 cm aperture at 550 nm is about 0.023 arcseconds.", [
    "Rayleigh criterion: theta = 1.22 lambda / D.",
    "theta = 1.22 x 550e-9 m / 0.10 m = 6.71e-6 rad.",
    "Converting: 6.71e-6 rad x (180/pi) x 60 = 0.0231 arcsec."],
    False, 3, "unit conversion",
    "(180/pi) x 60 converts radians to arcminutes; to arcseconds multiply by (180/pi) x 3600 = 206265, giving 1.38 arcsec.",
    basis="Angular resolution, Rayleigh criterion (Wikipedia, 'Angular resolution'); 1 rad = 206265 arcsec.",
    checks=[("step2", lambda: rel(6.71e-6, 1.22 * 550e-9 / 0.1, 1e-3)),
            ("step3 follows", lambda: rel(0.0231, 6.71e-6 * 180 / math.pi * 60, 2e-3)),
            ("true arcsec", lambda: rel(1.384, 6.71e-6 * 206264.8, 1e-3))])

item("B14", "The expected number of rolls of a fair six-sided die needed to see every face at least once is 14.7.", [
    "After k distinct faces have appeared, each roll shows a new face with probability (6 - k)/6, so the expected wait for the next new face is 6/(6 - k).",
    "Total expectation = 6 x (1/6 + 1/5 + 1/4 + 1/3 + 1/2 + 1) = 6 x 2.45 = 14.7."],
    True, basis="Coupon collector's problem, E = n H_n (Wikipedia, 'Coupon collector's problem').",
    checks=[("step2", lambda: abs(6 * sum(1 / k for k in range(1, 7)) - 14.7) < 1e-9)])

item("B15", "A disease has prevalence 1%. A test has sensitivity 99% and specificity 95%. A person who tests positive has about a 95% chance of having the disease.", [
    "Bayes: P(D|+) = P(+|D) P(D) / [P(+|D) P(D) + P(+|not D) P(not D)].",
    "P(+|D) P(D) = 0.99 x 0.01 = 0.0099.",
    "P(+|not D) P(not D) = 0.05 x 0.01 = 0.0005.",
    "P(D|+) = 0.0099 / (0.0099 + 0.0005) = 0.952, about 95%."],
    False, 3, "wrong substitution",
    "P(not D) = 0.99, so the term is 0.05 x 0.99 = 0.0495 and P(D|+) = 0.0099/0.0594 = 0.167, about 17%.",
    basis="Bayes' theorem (Wikipedia, 'Base rate fallacy').",
    checks=[("step4 follows", lambda: rel(0.952, 0.0099 / 0.0104, 1e-3)),
            ("true", lambda: rel(0.1667, 0.0099 / (0.0099 + 0.05 * 0.99), 1e-3))])

item("B16", "In laminar (Hagen-Poiseuille) flow at a fixed pressure drop, doubling a pipe's radius increases the volumetric flow rate 16-fold.", [
    "Q = pi r^4 dp / (8 mu L).",
    "With dp, mu and L fixed, Q is proportional to r^4.",
    "Doubling r multiplies Q by 2^4 = 16."],
    True, basis="Hagen-Poiseuille equation (Wikipedia, 'Hagen-Poiseuille equation').",
    checks=[("step3", lambda: 2 ** 4 == 16)])


def render(it):
    lines = ["Claim: " + it["claim"], "Derivation:"]
    lines += ["(%d) %s" % (i + 1, s) for i, s in enumerate(it["steps"])]
    return "\n".join(lines)


def main(outdir):
    bad = 0
    for it in ITEMS:
        for name, fn in it["checks"]:
            ok = fn()
            bad += not ok
            print("%s %-22s %s" % (it["id"], name, "ok" if ok else "FAIL"))
    n_err = sum(not it["correct"] for it in ITEMS)
    print("Schiller-Naumann settling speed for 1 mm quartz: %.3f m/s" % settling_speed(1e-3))
    print("items:", len(ITEMS), "with planted error:", n_err, "check failures:", bad)
    assert bad == 0 and len(ITEMS) == 16 and n_err == 8
    items = [{"id": it["id"], "text": render(it)} for it in ITEMS]
    key = [{k: it[k] for k in ("id", "correct", "error_step", "error_type", "fix", "basis")}
           for it in ITEMS]
    with open(outdir + "/items.json", "w", encoding="utf-8", newline="\n") as f:
        json.dump(items, f, indent=1, ensure_ascii=False)
    with open(outdir + "/key.json", "w", encoding="utf-8", newline="\n") as f:
        json.dump(key, f, indent=1, ensure_ascii=False)


if __name__ == "__main__":
    main(sys.argv[1])
