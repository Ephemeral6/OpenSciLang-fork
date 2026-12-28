"""Test set and answer key for the ai-critic pilot.

Run: python -I testset.py OUTDIR
Writes OUTDIR/items.json (what readers see) and OUTDIR/key.json (answer key),
after recomputing selected stated numbers with fixed relative tolerances (not every
displayed intermediate value). For correct items the checked values must agree; for
items with a planted error the planted step must disagree and the checked later steps
must follow from it. The script only counts failed checks; it does not search for the
first disagreeing step.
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


def close(stated, true, rel=None, ndig=None):
    """stated agrees with true at the stated precision."""
    if rel is not None:
        return abs(stated - true) <= rel * abs(true)
    return round(true, ndig) == stated


G, ME, RE = 6.674e-11, 5.972e24, 6.371e6

item("I01", "The escape speed from Earth's surface (ignoring rotation and atmosphere) is about 11.2 km/s.", [
    "Energy conservation for a body that just reaches infinity with zero speed: (1/2)mv^2 - GMm/R = 0.",
    "Hence v = sqrt(2GM/R).",
    "With G = 6.674e-11 m^3 kg^-1 s^-2 and M = 5.972e24 kg: GM = 3.986e14 m^3 s^-2.",
    "With R = 6.371e6 m: 2GM/R = 2 x 3.986e14 / 6.371e6 = 1.2513e8 m^2 s^-2.",
    "v = sqrt(1.2513e8) = 1.1186e4 m/s, i.e. about 11.2 km/s."],
    True, basis="v_esc = sqrt(2GM/r) (Wikipedia, 'Escape velocity'); constants as stated.",
    checks=[("step3", lambda: close(3.986e14, G * ME, rel=5e-4)),
            ("step4", lambda: close(1.2513e8, 2 * 3.986e14 / RE, rel=5e-5)),
            ("step5", lambda: close(1.1186e4, math.sqrt(1.2513e8), rel=5e-5))])

item("I02", "In a water flow with kinematic viscosity nu = 1.0e-6 m^2/s and dissipation rate epsilon = 1.0e-4 W/kg, the Kolmogorov length eta is about 3 micrometres.", [
    "eta = (nu^3/epsilon)^(1/4).",
    "nu^3 = 1.0e-18 m^6/s^3.",
    "nu^3/epsilon = 1.0e-18 / 1.0e-4 = 1.0e-22 m^4.",
    "eta = (1.0e-22)^(1/4) = 10^(-5.5) m = 3.2e-6 m, about 3 micrometres."],
    False, 3, "arithmetic", "nu^3/epsilon = 1.0e-14 m^4, so eta = 10^(-3.5) m = 3.2e-4 m = 0.32 mm.",
    basis="eta = (nu^3/epsilon)^(1/4) (Wikipedia, 'Kolmogorov microscales').",
    checks=[("step2", lambda: close(1e-18, (1e-6) ** 3, rel=1e-9)),
            ("step3 wrong", lambda: not close(1e-22, 1e-18 / 1e-4, rel=1e-3)),
            ("true eta", lambda: close(3.16e-4, (1e-14) ** 0.25, rel=1e-3)),
            ("step4 follows from step3", lambda: close(3.2e-6, (1e-22) ** 0.25, rel=2e-2))])

item("I03", "Treating the Sun as a blackbody with effective temperature 5772 K and radius 6.957e8 m gives a luminosity of about 3.83e26 W.", [
    "L = 4 pi R^2 sigma T^4, with sigma = 5.670e-8 W m^-2 K^-4.",
    "T^4 = 5772^4 = 1.1100e15 K^4.",
    "sigma T^4 = 6.293e7 W/m^2.",
    "4 pi R^2 = 4 pi (6.957e8)^2 = 6.082e18 m^2.",
    "L = 6.293e7 x 6.082e18 = 3.828e26 W."],
    True, basis="Stefan-Boltzmann law L = 4 pi R^2 sigma T^4 (Wikipedia, 'Stefan-Boltzmann law'); solar values from IAU 2015 nominal values (Wikipedia, 'Sun').",
    checks=[("step2", lambda: close(1.1100e15, 5772 ** 4, rel=5e-5)),
            ("step3", lambda: close(6.293e7, 5.670e-8 * 5772 ** 4, rel=5e-4)),
            ("step4", lambda: close(6.082e18, 4 * math.pi * 6.957e8 ** 2, rel=5e-4)),
            ("step5", lambda: close(3.828e26, 6.293e7 * 6.082e18, rel=5e-4))])

item("I04", "One mole of an ideal gas at 25 C and 750 mmHg occupies about 248 L.", [
    "V = nRT/p, with n = 1 mol and R = 8.314 J mol^-1 K^-1.",
    "T = 25 + 273.15 = 298.15 K.",
    "p = 750 mmHg x 13.332 Pa/mmHg = 9999 Pa.",
    "V = 8.314 x 298.15 / 9999 = 0.2479 m^3 = 247.9 L."],
    False, 3, "unit conversion", "1 mmHg = 133.32 Pa, so p = 99,990 Pa and V = 0.02479 m^3 = 24.79 L.",
    basis="Ideal gas law; 1 mmHg = 133.322 Pa (Wikipedia, 'Millimetre of mercury').",
    checks=[("step3 wrong", lambda: not close(9999, 750 * 133.322, rel=1e-2)),
            ("true V", lambda: close(24.79, 8.314 * 298.15 / (750 * 133.322) * 1000, rel=5e-4)),
            ("step4 follows", lambda: close(247.9, 8.314 * 298.15 / 9999 * 1000, rel=5e-4))])

item("I05", "A simple pendulum of length 0.80 m (g = 9.81 m/s^2) has a small-amplitude period of about 1.79 s, i.e. about 33.4 full oscillations per minute.", [
    "T = 2 pi sqrt(L/g).",
    "L/g = 0.80 / 9.81 = 0.08155 s^2.",
    "sqrt(0.08155 s^2) = 0.28557 s.",
    "T = 2 pi x 0.28557 s = 1.7943 s.",
    "Oscillations per minute: 60 / 1.7943 = 33.44."],
    True, basis="Small-angle period T = 2 pi sqrt(L/g) (Wikipedia, 'Pendulum (mechanics)').",
    checks=[("step2", lambda: close(0.08155, 0.80 / 9.81, rel=5e-4)),
            ("step3", lambda: close(0.28557, math.sqrt(0.80 / 9.81), rel=5e-5)),
            ("step4", lambda: close(1.7943, 2 * math.pi * 0.28557, rel=5e-5)),
            ("step5", lambda: close(33.44, 60 / 1.7943, rel=5e-4))])

item("I06", "Water (density 998 kg/m^3, dynamic viscosity 1.0e-3 Pa s) flowing at a mean speed of 0.05 m/s in a pipe of inner diameter 2.0 cm is turbulent, since the Reynolds number exceeds about 4000.", [
    "Re = rho v D / mu.",
    "D = 2.0 cm = 0.20 m.",
    "Re = 998 x 0.05 x 0.20 / 1.0e-3 = 9980.",
    "Since 9980 > 4000, the flow is turbulent."],
    False, 2, "unit conversion", "D = 0.020 m, so Re = 998: laminar (below about 2300), and the conclusion reverses.",
    basis="Pipe Reynolds number Re = rho v D/mu; laminar below about 2300, turbulent above about 4000 (Wikipedia, 'Reynolds number').",
    checks=[("true Re", lambda: close(998, 998 * 0.05 * 0.020 / 1e-3, rel=1e-9)),
            ("step3 follows", lambda: close(9980, 998 * 0.05 * 0.20 / 1e-3, rel=1e-9))])

item("I07", "In a group of 23 people whose birthdays are independent and uniform over 365 days, the probability that at least two share a birthday is about 0.507.", [
    "P(all distinct) = product over k = 0..22 of (365 - k)/365.",
    "ln P(all distinct) = sum over k = 0..22 of ln(1 - k/365) = -0.7078 (summed exactly, not approximated).",
    "P(all distinct) = exp(-0.7078) = 0.4927.",
    "P(at least one shared birthday) = 1 - 0.4927 = 0.5073."],
    True, basis="Birthday problem (Wikipedia, 'Birthday problem'): p(23) = 0.507.",
    checks=[("step2", lambda: close(-0.7078, sum(math.log(1 - k / 365) for k in range(23)), ndig=4)),
            ("step3", lambda: close(0.4927, math.exp(-0.7078), ndig=4)),
            ("step4", lambda: close(0.5073, 1 - math.prod((365 - k) / 365 for k in range(23)), ndig=4))])

item("I08", "A sample that died 10,000 years ago retains about 17.5% of its original carbon-14 (half-life 5730 years).", [
    "Radioactive decay: N(t) = N0 exp(-lambda t).",
    "The decay constant is lambda = 1/T_half = 1/5730 per year.",
    "lambda t = 10000 / 5730 = 1.7452.",
    "N/N0 = exp(-1.7452) = 0.1746, i.e. about 17.5%."],
    False, 2, "wrong formula", "lambda = ln 2 / T_half, so N/N0 = 2^(-1.7452) = 0.298, about 29.8%.",
    basis="lambda = ln 2 / t_half (Wikipedia, 'Exponential decay'); C-14 half-life 5730 yr (Wikipedia, 'Carbon-14').",
    checks=[("step3", lambda: close(1.7452, 10000 / 5730, ndig=4)),
            ("step4 follows", lambda: close(0.1746, math.exp(-1.7452), ndig=4)),
            ("true fraction", lambda: close(0.298, 2 ** (-10000 / 5730), ndig=3))])

item("I09", "A 1.0e-8 mol/L HCl solution at 25 C has pH about 6.98, not 8.", [
    "Charge balance: [H+] = [Cl-] + [OH-], with [Cl-] = 1.0e-8 M and Kw = [H+][OH-] = 1.0e-14.",
    "So [H+] = 1.0e-8 + 1.0e-14/[H+], i.e. [H+]^2 - 1.0e-8 [H+] - 1.0e-14 = 0.",
    "[H+] = (1.0e-8 + sqrt(1.0e-16 + 4.0e-14)) / 2 = (1.0e-8 + 2.0025e-7) / 2 = 1.0512e-7 M.",
    "pH = -log10(1.0512e-7) = 6.978, about 6.98."],
    True, basis="Charge balance with water autoionisation, Kw = 1.0e-14 at 25 C (Wikipedia, 'Self-ionization of water').",
    checks=[("step3", lambda: close(1.0512e-7, (1e-8 + math.sqrt(1e-16 + 4e-14)) / 2, rel=5e-5)),
            ("step4", lambda: close(6.978, -math.log10(1.0512e-7), ndig=3))])

item("I10", "The hydrogen H-alpha line (transition n = 3 to n = 2) has a wavelength of about 547 nm.", [
    "Rydberg formula: 1/lambda = R_H (1/n1^2 - 1/n2^2), with R_H = 1.0968e7 m^-1.",
    "For n1 = 2, n2 = 3: 1/4 - 1/9 = 1/6.",
    "1/lambda = 1.0968e7 / 6 = 1.8280e6 m^-1.",
    "lambda = 5.471e-7 m, about 547 nm."],
    False, 2, "arithmetic", "1/4 - 1/9 = 5/36, so 1/lambda = 1.5233e6 m^-1 and lambda = 656.5 nm.",
    basis="Rydberg formula (Wikipedia, 'Balmer series'): H-alpha about 656 nm.",
    checks=[("step2 wrong", lambda: abs((1 / 4 - 1 / 9) - 1 / 6) > 1e-3),
            ("step3 follows", lambda: close(1.8280e6, 1.0968e7 / 6, rel=5e-5)),
            ("step4 follows", lambda: close(5.471e-7, 6 / 1.0968e7, rel=5e-4)),
            ("true lambda nm", lambda: close(656.5, 36 / (5 * 1.0968e7) * 1e9, ndig=1))])

item("I11", "A blackbody at 3000 K (roughly an incandescent filament) has its spectral peak per unit wavelength at about 966 nm, in the near infrared.", [
    "Wien's displacement law: lambda_max = b/T, with b = 2.898e-3 m K.",
    "lambda_max = 2.898e-3 / 3000 = 9.66e-7 m = 966 nm.",
    "Visible light spans roughly 380-750 nm, so the peak lies in the near infrared."],
    True, basis="Wien's displacement law, b = 2.898e-3 m K (Wikipedia, 'Wien's displacement law').",
    checks=[("step2", lambda: close(966, 2.898e-3 / 3000 * 1e9, ndig=0))])

item("I12", "The radius of the geostationary orbit, measured from Earth's centre, is about 42,164 km.", [
    "For a circular orbit, GM/r^2 = omega^2 r, so r^3 = GM T^2 / (4 pi^2).",
    "The orbit must match Earth's rotation relative to the fixed stars: T = one sidereal day = 86,164 s.",
    "GM = 3.986e14 m^3 s^-2; T^2 = 7.4242e9 s^2.",
    "r^3 = 3.986e14 x 7.4242e9 / 39.478 = 7.4960e22 m^3.",
    "r = (7.4960e22 m^3)^(1/3) = 4.2164e7 m = 42,164 km."],
    True, basis="Geostationary orbit uses the sidereal day, 86,164 s; radius 42,164 km (Wikipedia, 'Geostationary orbit').",
    checks=[("step3", lambda: close(7.4242e9, 86164 ** 2, rel=5e-5)),
            ("step4", lambda: close(7.4960e22, 3.986e14 * 7.4242e9 / (4 * math.pi ** 2), rel=5e-5)),
            ("step5", lambda: close(42164, (7.4960e22) ** (1 / 3) / 1000, ndig=0))])

item("I13", "A quartz grain of diameter 20 micrometres (density 2650 kg/m^3) settles in water (density 1000 kg/m^3, viscosity 1.0e-3 Pa s) at a terminal speed of about 1.4 mm/s.", [
    "Stokes' law terminal velocity: v = (2/9) (rho_p - rho_f) g r^2 / mu, with g = 9.81 m/s^2.",
    "r = 20 micrometres = 2.0e-5 m, so r^2 = 4.0e-10 m^2.",
    "v = (2/9) x 1650 x 9.81 x 4.0e-10 / 1.0e-3 = 1.439e-3 m/s.",
    "The particle Reynolds number rho_f v d / mu = 1000 x 1.44e-3 x 2.0e-5 / 1.0e-3 = 0.029 << 1, so Stokes' law applies."],
    False, 2, "wrong formula", "r is the radius, 10 micrometres; r^2 = 1.0e-10 m^2, so v = 3.6e-4 m/s, about 0.36 mm/s.",
    basis="Stokes' law with r the sphere radius (Wikipedia, 'Stokes' law').",
    checks=[("step3 follows", lambda: close(1.439e-3, 2 / 9 * 1650 * 9.81 * 4e-10 / 1e-3, rel=5e-4)),
            ("true v", lambda: close(3.597e-4, 2 / 9 * 1650 * 9.81 * 1e-10 / 1e-3, rel=5e-4)),
            ("step4 follows", lambda: close(0.029, 1000 * 1.44e-3 * 2e-5 / 1e-3, ndig=3))])

item("I14", "On x > 0, f(x) = x^x attains its minimum value e^(-1/e), about 0.6922, at x = 1/e, about 0.3679.", [
    "f(x) = exp(x ln x), so f'(x) = x^x (ln x + 1).",
    "f'(x) = 0 exactly when ln x = -1, i.e. x = 1/e; f' < 0 for x < 1/e and f' > 0 for x > 1/e.",
    "f(1/e) = exp((1/e) ln(1/e)) = e^(-1/e).",
    "e^(-0.36788) = 0.69220."],
    True, basis="Elementary calculus; verified numerically below.",
    checks=[("step4", lambda: close(0.69220, math.exp(-1 / math.e), ndig=5)),
            ("min", lambda: min((x / 1e4) ** (x / 1e4) for x in range(1, 30000)) >= math.exp(-1 / math.e) - 1e-12)])

item("I15", "A sample of n = 25 measurements has mean 50.0 and sample standard deviation s = 10.0 (computed with n - 1). The 95% confidence interval for the population mean is 50.0 +/- 4.21.", [
    "CI = mean +/- t(0.975, n-1) x SE.",
    "SE = s / sqrt(n - 1) = 10.0 / sqrt(24) = 2.041.",
    "t(0.975, 24) = 2.064.",
    "Half-width = 2.064 x 2.041 = 4.213, so the interval is 50.0 +/- 4.21."],
    False, 2, "wrong formula", "SE = s/sqrt(n) = 2.0, so the half-width is 2.064 x 2.0 = 4.13.",
    basis="Student t interval mean +/- t s/sqrt(n) (Wikipedia, 'Student's t-distribution'); t(0.975, 24) = 2.0639 (standard t table).",
    checks=[("step2 follows", lambda: close(2.041, 10 / math.sqrt(24), ndig=3)),
            ("step4 follows", lambda: close(4.213, 2.064 * 2.041, ndig=3)),
            ("true half-width", lambda: close(4.13, 2.064 * 10 / math.sqrt(25), ndig=2))])

item("I16", "The speed of sound in dry air at 20 C is about 343 m/s.", [
    "For an ideal gas, c = sqrt(gamma R T / M).",
    "gamma = 1.400, R = 8.314 J mol^-1 K^-1, T = 293.15 K, M = 0.02897 kg/mol.",
    "gamma R T / M = 1.400 x 8.314 x 293.15 / 0.02897 = 1.1778e5 m^2/s^2.",
    "c = sqrt(1.1778e5) = 343.2 m/s."],
    True, basis="c = sqrt(gamma R T/M) (Wikipedia, 'Speed of sound'): about 343 m/s at 20 C.",
    checks=[("step3", lambda: close(1.1778e5, 1.4 * 8.314 * 293.15 / 0.02897, rel=5e-5)),
            ("step4", lambda: close(343.2, math.sqrt(1.1778e5), ndig=1))])

item("I17", "The absolute pressure 10.0 m below the surface of a freshwater lake (density 998 kg/m^3, g = 9.81 m/s^2, surface pressure 101,325 Pa) is about 189 kPa, i.e. about 1.87 atm.", [
    "p = p0 + rho g h.",
    "rho g h = 998 x 9.81 x 10.0 = 97,904 Pa.",
    "p = 101,325 + 97,904 = 189,229 Pa.",
    "p/p0 = 189,229 / 101,325 = 1.868 atm."],
    False, 3, "arithmetic", "101,325 + 97,904 = 199,229 Pa, i.e. 1.966 atm.",
    basis="Hydrostatic pressure p = p0 + rho g h (Wikipedia, 'Hydrostatics').",
    checks=[("step2", lambda: close(97904, 998 * 9.81 * 10.0, ndig=0)),
            ("step3 wrong", lambda: 101325 + 97904 != 189229),
            ("step4 follows", lambda: close(1.868, 189229 / 101325, ndig=3)),
            ("true atm", lambda: close(1.966, 199229 / 101325, ndig=3))])

item("I18", "An ambulance siren emitting 700 Hz approaches a stationary listener at 25 m/s (speed of sound 343 m/s). The listener hears about 652 Hz.", [
    "For a moving source and a stationary observer, f' = f c / (c -/+ v_s).",
    "For an approaching source the denominator is c + v_s = 368 m/s.",
    "f' = 700 x 343 / 368 = 652.4 Hz."],
    False, 2, "sign", "For an approaching source the denominator is c - v_s = 318 m/s, so f' = 755.0 Hz (higher pitch).",
    basis="Doppler effect, moving source (Wikipedia, 'Doppler effect'): f = c f0/(c - v_s) for approach.",
    checks=[("step3 follows", lambda: close(652.4, 700 * 343 / 368, ndig=1)),
            ("true f", lambda: close(755.0, 700 * 343 / 318, ndig=1))])

item("I19", "Two point charges of +2.0 microcoulomb and -3.0 microcoulomb separated by 5.0 cm in vacuum attract each other with a force of about 21.6 N.", [
    "|F| = k |q1 q2| / r^2, with k = 8.988e9 N m^2 C^-2.",
    "|q1 q2| = 6.0e-12 C^2.",
    "r^2 = (0.050 m)^2 = 2.5e-3 m^2.",
    "|F| = 8.988e9 x 6.0e-12 / 2.5e-3 = 21.57 N; the charges have opposite signs, so the force is attractive."],
    True, basis="Coulomb's law, k = 8.988e9 N m^2 C^-2 (Wikipedia, 'Coulomb's law').",
    checks=[("step4", lambda: close(21.57, 8.988e9 * 6e-12 / 2.5e-3, ndig=2))])

item("I20", "A 1500 kg car moving at 100 km/h has a kinetic energy of about 538 kJ.", [
    "v = 100 km/h = 100/3.6 m/s = 27.78 m/s.",
    "KE = (1/2) m v^2.",
    "v^2 = 27.78^2 = 717.6 m^2/s^2.",
    "KE = 0.5 x 1500 x 717.6 = 538,200 J, about 538 kJ."],
    False, 3, "arithmetic", "27.78^2 = 771.7 m^2/s^2, so KE = 578.7 kJ.",
    basis="KE = mv^2/2; 1 km/h = 1/3.6 m/s.",
    checks=[("step1", lambda: close(27.78, 100 / 3.6, ndig=2)),
            ("step3 wrong", lambda: not close(717.6, 27.78 ** 2, rel=1e-2)),
            ("step4 follows", lambda: close(538200, 0.5 * 1500 * 717.6, ndig=0)),
            ("true KE kJ", lambda: close(578.7, 0.5 * 1500 * (100 / 3.6) ** 2 / 1000, ndig=1))])

item("I21", "A photon of wavelength 500 nm has an energy of about 2.48 eV.", [
    "E = hc / lambda.",
    "hc = 6.626e-34 x 2.998e8 = 1.9865e-25 J m.",
    "E = 1.9865e-25 / 5.00e-7 = 3.973e-19 J.",
    "In electronvolts: 3.973e-19 / 1.602e-19 = 2.480 eV."],
    True, basis="Photon energy E = hc/lambda (Wikipedia, 'Photon energy'); CODATA constants rounded.",
    checks=[("step2", lambda: close(1.9865e-25, 6.626e-34 * 2.998e8, rel=5e-5)),
            ("step3", lambda: close(3.973e-19, 1.9865e-25 / 5e-7, rel=5e-4)),
            ("step4", lambda: close(2.480, 3.973e-19 / 1.602e-19, ndig=3))])

item("I22", "A uniform solid sphere rolling without slipping down a 30 degree incline has an acceleration of about 2.94 m/s^2 (g = 9.81 m/s^2).", [
    "For rolling without slipping, a = g sin(theta) / (1 + I/(m r^2)).",
    "For a uniform solid sphere, I = (2/3) m r^2.",
    "a = 9.81 x 0.5 / (1 + 2/3) = 4.905 / 1.6667 = 2.943 m/s^2."],
    False, 2, "wrong formula", "A uniform solid sphere has I = (2/5) m r^2 (2/3 is a thin spherical shell), so a = 4.905/1.4 = 3.504 m/s^2.",
    basis="List of moments of inertia (Wikipedia): solid sphere 2/5 m r^2, thin shell 2/3 m r^2.",
    checks=[("step3 follows", lambda: close(2.943, 9.81 * 0.5 / (1 + 2 / 3), ndig=3)),
            ("true a", lambda: close(3.504, 9.81 * 0.5 / 1.4, ndig=3))])

item("I23", "A quantity growing by 7% per year (compounded annually) doubles in about 10.24 years; the 'rule of 70' estimate of 10 years is slightly low.", [
    "After t years, N = N0 x 1.07^t.",
    "Doubling: 1.07^t = 2, so t = ln 2 / ln 1.07.",
    "ln 2 = 0.693147 and ln 1.07 = 0.0676586.",
    "t = 0.693147 / 0.0676586 = 10.24 years, slightly more than the rule-of-70 value 70/7 = 10."],
    True, basis="Doubling time t = ln 2 / ln(1 + r) (Wikipedia, 'Doubling time'; 'Rule of 72').",
    checks=[("step3a", lambda: close(0.693147, math.log(2), ndig=6)),
            ("step3b", lambda: close(0.0676586, math.log(1.07), ndig=7)),
            ("step4", lambda: close(10.24, math.log(2) / math.log(1.07), ndig=2))])

item("I24", "An object 15 cm in front of a thin converging lens of focal length 10 cm forms a real image 6.0 cm behind the lens, inverted and reduced (magnification -0.40).", [
    "Thin-lens equation (real-is-positive convention): 1/f = 1/d_o + 1/d_i.",
    "1/d_i = 1/f + 1/d_o = 1/10 + 1/15 = 1/6 cm^-1.",
    "d_i = 6.0 cm.",
    "Magnification m = -d_i/d_o = -6.0/15 = -0.40."],
    False, 2, "sign", "1/d_i = 1/f - 1/d_o = 1/30 cm^-1, so d_i = 30 cm and m = -2.0 (inverted, magnified).",
    basis="Thin lens equation (Wikipedia, 'Lens'): 1/f = 1/u + 1/v.",
    checks=[("step2 arithmetic follows", lambda: abs(1 / 10 + 1 / 15 - 1 / 6) < 1e-12),
            ("true d_i", lambda: abs(1 / (1 / 10 - 1 / 15) - 30) < 1e-9)])


def render(it):
    lines = ["Claim: " + it["claim"], "Derivation:"]
    lines += ["(%d) %s" % (i + 1, s) for i, s in enumerate(it["steps"])]
    return "\n".join(lines)


def main(outdir):
    bad = 0
    for it in ITEMS:
        for name, fn in it["checks"]:
            ok = fn()
            if not ok:
                bad += 1
            print("%s %-26s %s" % (it["id"], name, "ok" if ok else "FAIL"))
    n_err = sum(not it["correct"] for it in ITEMS)
    print("items:", len(ITEMS), "with planted error:", n_err, "check failures:", bad)
    assert bad == 0 and len(ITEMS) == 24 and n_err == 12
    items = [{"id": it["id"], "text": render(it)} for it in ITEMS]
    key = [{k: it[k] for k in ("id", "correct", "error_step", "error_type", "fix", "basis")}
           for it in ITEMS]
    with open(outdir + "/items.json", "w", encoding="utf-8", newline="\n") as f:
        json.dump(items, f, indent=1, ensure_ascii=False)
    with open(outdir + "/key.json", "w", encoding="utf-8", newline="\n") as f:
        json.dump(key, f, indent=1, ensure_ascii=False)


if __name__ == "__main__":
    main(sys.argv[1])
