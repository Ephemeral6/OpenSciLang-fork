"""Reference water properties (IAPWS-95 density, IAPWS-2008 viscosity) via the `iapws` package.

Used as an independent reference for the density drop quoted in Tigera et al. (2023), Sec. 2.2,
and for Eq. (3) viscosities. Run: python water_props.py
"""
import iapws
from iapws import IAPWS95

print("iapws", iapws.__version__)
print("P_MPa  T_C   rho_kg_m3     mu_mPa_s")
res = {}
for P in (0.101325, 0.084):
    for t in (4, 11, 20, 22, 25, 72, 73, 90):
        w = IAPWS95(T=t + 273.15, P=P)
        res[(P, t)] = w.rho
        print(f"{P:.6f} {t:4d} {w.rho:12.5f} {w.mu*1e3:10.5f}")

print("\nDensity drop, 100*(rho_cold - rho_hot)/denominator")
for P in (0.101325, 0.084):
    for th in (72, 73):
        rc, rh = res[(P, 11)], res[(P, th)]
        print(f"P={P:.6f} 11->{th} C : /rho_cold = {100*(rc-rh)/rc:.4f} %   /rho_hot = {100*(rc-rh)/rh:.4f} %")
