"""Batch C (small numerical slips) and answer key for the ai-critic pilot.

Written after batches A and B reached the ceiling and before any reader saw a batch C
item. Planted errors are small (0.4-8%) arithmetic slips or digit-swapped constants that
change a stated number beyond its stated precision; they are found only by recomputing.
Run: python -I testset_c.py OUTDIR   (writes OUTDIR/items.json and OUTDIR/key.json)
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


item("C01", "$2,500 invested at 4.5% annual interest compounded monthly grows to about $3,880 after 10 years.", [
    "A = P (1 + r/12)^(12 t).",
    "r/12 = 0.045/12 = 0.00375 and 12 t = 120.",
    "1.00375^120 = 1.5520.",
    "A = 2500 x 1.5520 = $3,880."],
    False, 3, "arithmetic", "1.00375^120 = 1.5670, so A = $3,917.",
    basis="Compound interest formula; recomputed.",
    checks=[("step3 wrong", lambda: not rel(1.5520, 1.00375 ** 120, 1e-3)),
            ("step4 follows", lambda: rel(3880, 2500 * 1.5520, 1e-4)),
            ("true A", lambda: rel(3917, 2500 * 1.00375 ** 120, 1e-3))])

item("C02", "A Lyman-alpha photon (wavelength 121.6 nm) has an energy of about 10.20 eV.", [
    "E = hc / lambda, with hc = 1239.84 eV nm.",
    "E = 1239.84 / 121.6 = 10.196 eV, about 10.20 eV."],
    True, basis="hc = 1239.84 eV nm (CODATA, rounded).",
    checks=[("step2", lambda: rel(10.196, 1239.84 / 121.6, 1e-4))])

item("C03", "The gravitational force between Earth (5.972e24 kg) and the Moon (7.342e22 kg) at their mean separation of 3.844e8 m is about 1.972e20 N.", [
    "F = G M m / r^2, with G = 6.647e-11 m^3 kg^-1 s^-2.",
    "r^2 = (3.844e8)^2 = 1.4776e17 m^2.",
    "F = 6.647e-11 x 5.972e24 x 7.342e22 / 1.4776e17 = 1.972e20 N."],
    False, 1, "wrong constant", "G = 6.674e-11 m^3 kg^-1 s^-2 (digits swapped), so F = 1.980e20 N.",
    basis="CODATA 2018 G = 6.67430e-11 m^3 kg^-1 s^-2.",
    checks=[("step2", lambda: rel(1.4776e17, 3.844e8 ** 2, 1e-4)),
            ("step3 follows", lambda: rel(1.972e20, 6.647e-11 * 5.972e24 * 7.342e22 / 3.844e8 ** 2, 5e-4)),
            ("true F", lambda: rel(1.980e20, 6.674e-11 * 5.972e24 * 7.342e22 / 3.844e8 ** 2, 5e-4))])

item("C04", "Dry air at 15 C and 101,325 Pa has a density of about 1.225 kg/m^3.", [
    "rho = p M / (R T).",
    "M = 0.028964 kg/mol, R = 8.314462 J mol^-1 K^-1, T = 288.15 K.",
    "rho = 101325 x 0.028964 / (8.314462 x 288.15) = 2934.78 / 2395.82 = 1.2250 kg/m^3."],
    True, basis="Ideal gas law; ISA sea-level density 1.225 kg/m^3 (Wikipedia, 'International Standard Atmosphere').",
    checks=[("step3a", lambda: rel(2934.78, 101325 * 0.028964, 1e-5)),
            ("step3b", lambda: rel(2395.82, 8.314462 * 288.15, 1e-5)),
            ("step3", lambda: rel(1.2250, 2934.78 / 2395.82, 1e-4))])

item("C05", "A sphere with Earth's mean radius, 6.371e6 m, has a volume of about 1.074e21 m^3.", [
    "V = (4/3) pi r^3.",
    "r^3 = (6.371e6)^3 = 2.5860e20 m^3.",
    "V = 4.1888 x 2.5860e20 = 1.0742e21 m^3."],
    False, 3, "arithmetic", "4.1888 x 2.5860e20 = 1.0832e21 m^3.",
    basis="Sphere volume; Earth's volume 1.08321e21 m^3 (Wikipedia, 'Earth').",
    checks=[("step2", lambda: rel(2.5860e20, 6.371e6 ** 3, 1e-4)),
            ("step3 wrong", lambda: not rel(1.0742e21, 4.1888 * 2.5860e20, 1e-3)),
            ("true V", lambda: rel(1.0832e21, 4 / 3 * math.pi * 6.371e6 ** 3, 1e-4))])

item("C06", "A satellite in a circular orbit 400 km above Earth's surface (Earth radius 6371 km) has a period of about 92.4 minutes.", [
    "r = 6371 km + 400 km = 6771 km = 6.771e6 m.",
    "T = 2 pi sqrt(r^3 / GM), with GM = 3.986e14 m^3/s^2.",
    "r^3 = 3.1043e20 m^3; r^3 / GM = 7.7879e5 s^2; sqrt(7.7879e5 s^2) = 882.49 s.",
    "T = 2 pi x 882.49 s = 5544.9 s = 92.41 min."],
    True, basis="Kepler's third law for a circular orbit.",
    checks=[("step3", lambda: rel(882.49, math.sqrt(6.771e6 ** 3 / 3.986e14), 1e-5)),
            ("step4", lambda: rel(92.41, 2 * math.pi * 882.49 / 60, 1e-4))])

item("C07", "A 0.050 M solution of acetic acid (Ka = 1.8e-5) has a pH of about 3.12.", [
    "For a weak acid with small dissociation, [H+] is approximately sqrt(Ka C).",
    "Ka C = 1.8e-5 x 0.050 = 9.0e-7, so [H+] = 9.487e-4 M.",
    "pH = -log10(9.487e-4) = 3.123."],
    False, 3, "arithmetic", "-log10(9.487e-4) = 3.023 (the exact quadratic gives 3.027), so the pH is about 3.02.",
    basis="Weak-acid approximation; recomputed.",
    checks=[("step2", lambda: rel(9.487e-4, math.sqrt(9.0e-7), 1e-4)),
            ("true pH", lambda: abs(3.023 + math.log10(9.487e-4)) < 5e-4),
            ("quadratic", lambda: abs(-math.log10((-1.8e-5 + math.sqrt(1.8e-5 ** 2 + 4 * 1.8e-5 * 0.05)) / 2) - 3.027) < 1e-3)])

item("C08", "The probability of exactly 3 heads in 10 tosses of a fair coin is about 0.1172.", [
    "P = C(10,3) / 2^10.",
    "C(10,3) = 120 and 2^10 = 1024.",
    "P = 120 / 1024 = 0.1171875, about 0.1172."],
    True, basis="Binomial distribution.",
    checks=[("step3", lambda: math.comb(10, 3) / 1024 == 0.1171875)])

item("C09", "The probability of being dealt a full house in a 5-card hand from a standard 52-card deck is about 0.001337.", [
    "Choose the rank of the triple (13 ways) and its suits (C(4,3) = 4 ways), then the rank of the pair (12 ways) and its suits (C(4,2) = 6 ways).",
    "Number of full houses = 13 x 4 x 12 x 6 = 3,474.",
    "Number of 5-card hands = C(52,5) = 2,598,960.",
    "P = 3,474 / 2,598,960 = 0.001337."],
    False, 2, "arithmetic", "13 x 4 x 12 x 6 = 3,744, so P = 0.001441.",
    basis="Poker probability (Wikipedia, 'Poker probability'): 3,744 full houses.",
    checks=[("step2 wrong", lambda: 13 * 4 * 12 * 6 == 3744),
            ("step3", lambda: math.comb(52, 5) == 2598960),
            ("step4 follows", lambda: rel(0.001337, 3474 / 2598960, 5e-4))])

item("C10", "A 2.2 microfarad capacitor charged to 330 V stores about 0.120 J.", [
    "E = (1/2) C V^2.",
    "V^2 = 108,900 V^2.",
    "E = 0.5 x 2.2e-6 x 108,900 = 0.11979 J, about 0.120 J."],
    True, basis="Capacitor energy.",
    checks=[("step3", lambda: rel(0.11979, 0.5 * 2.2e-6 * 330 ** 2, 1e-6))])

item("C11", "An electron accelerated from rest through 100 V has a de Broglie wavelength of about 0.1213 nm (non-relativistic).", [
    "lambda = h / p, with p = sqrt(2 m e V).",
    "2 m e V = 2 x 9.109e-31 x 1.602e-19 x 100 = 2.9815e-47 kg^2 m^2 s^-2.",
    "p = sqrt(2.9815e-47) = 5.4603e-24 kg m/s.",
    "lambda = 6.626e-34 / 5.4603e-24 = 1.2135e-10 m, about 0.1213 nm."],
    False, 2, "arithmetic", "2 x 9.109e-31 x 1.602e-19 x 100 = 2.9185e-47, so p = 5.4023e-24 kg m/s and lambda = 0.1227 nm.",
    basis="de Broglie wavelength; recomputed.",
    checks=[("step2 wrong", lambda: not rel(2.9815e-47, 2 * 9.109e-31 * 1.602e-19 * 100, 1e-3)),
            ("step3 follows", lambda: rel(5.4603e-24, math.sqrt(2.9815e-47), 1e-4)),
            ("step4 follows", lambda: rel(1.2135e-10, 6.626e-34 / 5.4603e-24, 1e-4)),
            ("true", lambda: rel(1.2265e-10, 6.626e-34 / math.sqrt(2 * 9.109e-31 * 1.602e-19 * 100), 1e-4))])

item("C12", "A blackbody at 288 K emits about 390 W/m^2.", [
    "j = sigma T^4, with sigma = 5.670e-8 W m^-2 K^-4.",
    "288^4 = 6.8797e9 K^4.",
    "j = 5.670e-8 x 6.8797e9 = 390.08 W/m^2, about 390 W/m^2."],
    True, basis="Stefan-Boltzmann law.",
    checks=[("step2", lambda: rel(6.8797e9, 288 ** 4, 1e-5)),
            ("step3", lambda: rel(390.08, 5.670e-8 * 6.8797e9, 1e-5))])

item("C13", "A monitor with a 27-inch diagonal has a diagonal of about 66.2 cm.", [
    "1 inch = 2.45 cm.",
    "27 x 2.45 cm = 66.15 cm, about 66.2 cm."],
    False, 1, "wrong constant", "1 inch = 2.54 cm exactly, so the diagonal is 68.58 cm.",
    basis="International inch, 1959: 1 in = 2.54 cm exactly.",
    checks=[("step2 follows", lambda: rel(66.15, 27 * 2.45, 1e-9)),
            ("true", lambda: rel(68.58, 27 * 2.54, 1e-9))])

item("C14", "The root-mean-square speed of nitrogen molecules (M = 0.028014 kg/mol) at 300 K is about 517 m/s.", [
    "v_rms = sqrt(3 R T / M).",
    "3 R T / M = 3 x 8.314 x 300 / 0.028014 = 2.6710e5 m^2/s^2.",
    "v_rms = sqrt(2.6710e5) = 516.8 m/s, about 517 m/s."],
    True, basis="Kinetic theory of gases.",
    checks=[("step2", lambda: rel(2.6710e5, 3 * 8.314 * 300 / 0.028014, 1e-4)),
            ("step3", lambda: rel(516.8, math.sqrt(2.6710e5), 1e-4))])

item("C15", "The escape speed from the surface of Mars (GM = 4.2828e13 m^3/s^2, radius 3.3895e6 m) is about 5.21 km/s.", [
    "v = sqrt(2 GM / R).",
    "2 GM / R = 2 x 4.2828e13 / 3.3895e6 = 2.5271e7 m^2/s^2.",
    "v = sqrt(2.5271e7) = 5207 m/s, about 5.21 km/s."],
    False, 3, "arithmetic", "sqrt(2.5271e7) = 5027 m/s, about 5.03 km/s.",
    basis="Escape velocity; Mars escape speed 5.03 km/s (NASA Mars fact sheet).",
    checks=[("step2", lambda: rel(2.5271e7, 2 * 4.2828e13 / 3.3895e6, 1e-4)),
            ("step3 wrong", lambda: not rel(5207, math.sqrt(2.5271e7), 1e-2)),
            ("true", lambda: rel(5027, math.sqrt(2.5271e7), 1e-4))])

item("C16", "One light-year (using the Julian year of 365.25 days) is about 9.4607e15 m.", [
    "Julian year = 365.25 x 86,400 s = 31,557,600 s.",
    "c = 299,792,458 m/s (exact).",
    "1 light-year = 299,792,458 x 31,557,600 m = 9.4607e15 m."],
    True, basis="IAU definition of the light-year (Wikipedia, 'Light-year').",
    checks=[("step1", lambda: 365.25 * 86400 == 31557600),
            ("step3", lambda: rel(9.4607e15, 299792458 * 31557600, 1e-5))])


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
            print("%s %-16s %s" % (it["id"], name, "ok" if ok else "FAIL"))
    n_err = sum(not it["correct"] for it in ITEMS)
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
