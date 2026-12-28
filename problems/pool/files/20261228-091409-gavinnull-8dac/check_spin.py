"""Independent check for legacy-f0af94331486 (J1023+0038 spin frequency vs J16/B20).

Inputs (all copied by hand from the arXiv TeX sources):
  IXPE: Baglio et al. 2025, arXiv:2412.13260v2, Sec. 3.1 / App. B
        nu = 592.42146705(9) Hz; T_asc = 60461.979580(14) MJD;
        IXPE obs 2024 May 29 12:30:51 -- 2024 Jun 14 14:57:45 (Sec. 2.1)
  J16:  Jaodand et al. 2016, arXiv:1610.01625, timing table (X-ray LMXB column)
        nu = 592.421467941696(11) Hz at MJD 56458, nudot = (-3.0413 +- 0.0090)e-15 Hz/s
  B20:  Burtovoi et al. 2020, arXiv:2007.09980, Table 3 ([N1,N2] = [-2,0])
        nu0 = 592.4214674668 +- 4e-10 Hz at t0 = 58518 MJD, nudot0 = (-2.53 +- 0.04)e-15 Hz^2
Exact rational arithmetic (fractions) is used; epochs in MJD (time-scale differences ignored, < 1e-3 d).
"""
from fractions import Fraction as F
import math

DAY = 86400
nu_m, s_m = F("592.42146705"), F("9e-8")
quoted = {"J16": (F("592.421466890"), F("3e-9")), "B20": (F("592.421467042"), F("7e-9"))}
ephem = {
    "J16": (F("592.421467941696"), F("11e-12"), F(56458), F("-3.0413e-15"), F("0.0090e-15")),
    "B20": (F("592.4214674668"), F("4e-10"), F(58518), F("-2.53e-15"), F("0.04e-15")),
}
t_start = F(60459) + F(12 * 3600 + 30 * 60 + 51, DAY)
t_end = F(60475) + F(14 * 3600 + 57 * 60 + 45, DAY)
epochs = {"T_asc": F("60461.979580"), "obs_start": t_start, "obs_mid": (t_start + t_end) / 2, "obs_end": t_end}


def z(nu_p, s_p):
    d = nu_m - nu_p
    return d, math.sqrt(s_m**2 + s_p**2), float(abs(d)) / math.sqrt(float(s_m**2 + s_p**2))


print("== z using the predicted values quoted in Baglio+2025 App. B ==")
for k, (nu_p, s_p) in quoted.items():
    d, s, zz = z(nu_p, s_p)
    within = d**2 <= 9 * (s_m**2 + s_p**2)  # exact rational test of |d| <= 3 sigma
    print(f"{k}: dnu = {float(d)*1e9:.3f} nHz, sigma = {s*1e9:.4f} nHz, z = {zz:.4f}, "
          f"z(meas err only) = {float(abs(d)/s_m):.4f}, |dnu|<=3sigma exact: {within}")

print("\n== own extrapolation of the published ephemerides ==")
for k, (nu0, s0, t0, nd, snd) in ephem.items():
    for name, t in epochs.items():
        dt = (t - t0) * DAY
        nu_p = nu0 + nd * dt
        s_p = math.sqrt(float(s0**2 + (snd * dt) ** 2))
        d, s, zz = z(nu_p, F(s_p))
        print(f"{k} @ {name} (MJD {float(t):.4f}): nu_pred = {float(nu_p):.12f} Hz +- {s_p*1e9:.2f} nHz; "
              f"dnu = {float(d)*1e9:.2f} nHz; z = {zz:.4f}")

print("\n== controls ==")
# negative control: a hypothetical prediction 300 nHz away must exceed 3 sigma
d, s, zz = z(nu_m - F("300e-9"), F("3e-9"))
print(f"neg control (dnu=300 nHz, s_p=3 nHz): z = {zz:.3f} (> 3 expected)")
# positive control: identical value gives z = 0
print(f"pos control (nu_p = nu_m): z = {z(nu_m, F('3e-9'))[2]:.3f}")
