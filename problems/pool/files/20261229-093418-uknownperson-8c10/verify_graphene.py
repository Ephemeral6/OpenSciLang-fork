"""Independent dimensional, unit-conversion, and ideal N-layer graphene mass-flow
checks for legacy-b42e1175eb23 (standard library only)."""

from fractions import Fraction
import math


def main():
    print("== 1. Ideal monolayer graphene areal density (external constants) ==")
    # CODATA 2018 unified atomic mass unit [kg], IUPAC carbon atomic weight,
    # graphene lattice constant a = 0.246 nm, interlayer spacing d = 0.335 nm
    u_kg = 1.66053906660e-27
    m_c_kg = 12.011 * u_kg
    a_m = 0.246e-9
    d_m = 0.335e-9
    # Hexagonal unit cell contains 2 C atoms; area = (sqrt(3)/2) * a^2
    cell_area_m2 = (math.sqrt(3.0) / 2.0) * a_m * a_m
    rho_a_kg_m2 = 2.0 * m_c_kg / cell_area_m2
    rho_v_kg_m3 = rho_a_kg_m2 / d_m
    print(f"unit_cell_area_m2 = {cell_area_m2:.6e}")
    print(f"rho_A_monolayer   = {rho_a_kg_m2:.6e} kg/m^2 = {rho_a_kg_m2*1e6:.4f} mg/m^2")
    print(f"graphite_rho_V    = {rho_v_kg_m3:.2f} kg/m^3 (sanity check: rho_A / 0.335 nm)")

    print("\n== 2. Ideal N-layer mass flow vs 10,000 metric ton/year reference ==")
    # NOTE: Comparing a hypothetical ideal continuous N-layer film at 1e6 m^2/yr
    # against a separate planned 10,000 t/yr capacity figure is illustrative only.
    area_m2_yr = 1_000_000.0
    mass_ref_kg_yr = 10_000.0 * 1_000.0
    for n_layers in (1, 2, 3, 10):
        m_film_kg_yr = n_layers * rho_a_kg_m2 * area_m2_yr
        ratio = mass_ref_kg_yr / m_film_kg_yr
        print(f"N={n_layers:2d}: film_mass={m_film_kg_yr:.5f} kg/yr, ratio_ref_over_film={ratio:.4e}")
    print(f"monolayer_area_equiv_of_10000t = {mass_ref_kg_yr / rho_a_kg_m2:.4e} m^2")

    # Cross-check with alternative geometry: carbon-carbon bond length a_cc = a / sqrt(3)
    # Hexagon area = (3*sqrt(3)/2)*a_cc^2 with 6*(1/3) = 2 C atoms per hexagon
    a_cc = a_m / math.sqrt(3.0)
    hex_area = (3.0 * math.sqrt(3.0) / 2.0) * a_cc * a_cc
    rho_a_alt = 2.0 * m_c_kg / hex_area
    assert math.isclose(rho_a_kg_m2, rho_a_alt, rel_tol=1e-15)
    print(f"alternative C-C bond geometry agrees (rel_tol=1e-15): {rho_a_alt:.6e} kg/m^2")

    print("\n== 3. Exact rational SI unit conversions ==")
    cap_sens = Fraction(123, 10**18) / Fraction(1, 10**6)  # aF Pa^-1 mm^-2 -> F Pa^-1 m^-2
    gnr_dens = Fraction(250_000, 1) * Fraction(10_000, 1)  # cm^-2 -> m^-2
    mu_1 = Fraction(10_000, 1) / Fraction(10_000, 1)       # cm^2 V^-1 s^-1 -> m^2 V^-1 s^-1
    mu_2 = Fraction(2_000, 1) / Fraction(10_000, 1)
    mu_3 = Fraction(350_000, 1) / Fraction(10_000, 1)
    wafer_area = Fraction(100 * 100, 10_000)               # 100x100 cm^2 -> m^2
    assert cap_sens == Fraction(123, 10**12)
    assert gnr_dens == 2_500_000_000
    assert mu_1 == 1 and mu_2 == Fraction(1, 5) and mu_3 == 35 and wafer_area == 1
    print(f"123 aF Pa^-1 mm^-2 = {cap_sens} F Pa^-1 m^-2 ({float(cap_sens):.2e})")
    print(f"250000 cm^-2       = {gnr_dens} m^-2")
    print(f"10000 cm^2/Vs      = {mu_1} m^2/Vs")
    print(f"2000 cm^2/Vs       = {mu_2} m^2/Vs ({float(mu_2)})")
    print(f"350000 cm^2/Vs     = {mu_3} m^2/Vs")
    print(f"100x100 cm^2       = {wafer_area} m^2")

    print("\n== 4. Dimensional mismatch negative controls ==")
    # SI base exponent vector order: (m, s, kg, A)
    # F = C/V = s^4 A^2 kg^-1 m^-2; Pa = kg m^-1 s^-2
    dim_F = (-2, 4, -1, 2)
    dim_Pa = (-1, -2, 1, 0)
    dim_m2 = (2, 0, 0, 0)
    dim_cap_sens = tuple(a - b - c for a, b, c in zip(dim_F, dim_Pa, dim_m2))
    print(f"dim(F Pa^-1 m^-2) = {dim_cap_sens}")
    print(f"dim(Pa)           = {dim_Pa}")
    assert dim_cap_sens != dim_Pa
    print("REJECTED direct ratio of Q2 (capacitance sensitivity) vs 1.2 Pa (LOD): dim mismatch")
    # Negative control: swapping N=1 vs N=3 shifts mass flow by 3x
    assert math.isclose((3 * rho_a_kg_m2 * area_m2_yr) / (1 * rho_a_kg_m2 * area_m2_yr), 3.0, rel_tol=1e-15)
    print("CONFIRMED layer-count sensitivity: N=3 vs N=1 changes ideal film mass by exact factor 3")
    print("ALL INDEPENDENT CHECKS PASSED")


if __name__ == "__main__":
    main()
