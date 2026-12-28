# Independent check of the ideal-film mass/area conversion (not the record's script).
# Two routes for the monolayer graphene areal mass density rho_A:
#  (a) C-C bond length d_CC = 0.142 nm: area per atom = (3*sqrt(3)/4) * d_CC^2
#  (b) lattice constant a = 0.246 nm: area per 2-atom cell = (sqrt(3)/2) * a^2
import math
u = 1.66053906660e-27          # kg (CODATA 2018)
mC = 12.011 * u                # kg, standard atomic weight of C
for label, area_per_atom in [("d_CC=0.142nm", 3 * math.sqrt(3) / 4 * (0.142e-9) ** 2),
                             ("a=0.246nm", math.sqrt(3) / 2 * (0.246e-9) ** 2 / 2)]:
    rhoA = mC / area_per_atom
    print(f"{label}: atoms/m2={1/area_per_atom:.4e} rho_A={rhoA:.6e} kg/m2 = {rhoA*1e6:.4f} mg/m2")
rhoA = mC / (math.sqrt(3) / 2 * (0.246e-9) ** 2 / 2)
area = 1.0e6                   # m2/yr ("10 00 000 m2", APL Sec. II A)
mass = 1.0e4 * 1.0e3           # kg/yr ("10 000 metric ton/year", APL Sec. II A)
for N in (1, 2, 3, 10):
    m = N * rhoA * area
    print(f"N={N}: film mass {m:.5f} kg/yr; ratio 1e7 kg / film = {mass/m:.4e}")
print(f"rho_A/0.335nm = {rhoA/0.335e-9:.2f} kg/m3")
# unit conversions
print("123 aF Pa^-1 mm^-2 ->", 123e-18 / 1e-6, "F Pa^-1 m^-2")
print("250000 cm^-2 ->", 250000 * 1e4, "m^-2")
print("10000 cm2/Vs ->", 10000 * 1e-4, "m2/Vs;", "350000 cm2/Vs ->", 350000 * 1e-4, "m2/Vs")
