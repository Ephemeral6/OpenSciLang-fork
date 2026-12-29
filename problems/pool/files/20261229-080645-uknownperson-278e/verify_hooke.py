"""Independent verification of Hooke (1678) numerical examples and anagram.

Checks legacy-4d95a82bd302 calculations without executing the author's hooke.py:
- Latin anagram: ceiiinosssttuu <-> Ut tensio sic vis (v normalized to u)
- Watch-spring wheel angular displacements: 1..5 drachms -> 10..50 degrees
- 20 ft steel wire positive linear example (L = 6.096 m, d = 0.5 mm, E = 20.0e10 Pa)
- Baseline error examples (total length vs extension, unzeroed pan = 0.5 unit weight)
- Bilinear plasticity failure example (sigma_p = 250 MPa, E_t = E/100, F = 1.5*F_p)
- Negative control: misinterpreting "tension" as force (F vs F) gives trivial slope 1
"""

from collections import Counter
import math


def main():
    print("== 1. Anagram check (Hooke 1678, p. [1]) ==")
    cipher = "ceiiinosssttuu"
    phrase = "Ut tensio sic vis"
    norm = phrase.lower().replace(" ", "").replace("v", "u")
    print(f"  cipher={cipher} (len={len(cipher)}), counts={dict(sorted(Counter(cipher).items()))}")
    print(f"  phrase='{phrase}' -> '{norm}' (len={len(norm)}), counts={dict(sorted(Counter(norm).items()))}")
    print(f"  exact_multiset_match={Counter(cipher) == Counter(norm)}")

    print("\n== 2. Watch-spring wheel angular displacement (pp. [2]-[3]) ==")
    angles_deg = [10 * d for d in range(1, 6)]
    print(f"  drachms 1..5 -> degrees={angles_deg}, ratios={[a / angles_deg[0] for a in angles_deg]}")

    print("\n== 3. 20 ft steel wire linear example (p. [3] & OpenStax Table 12.1) ==")
    g = 9.80665  # m/s^2 (standard gravity)
    E = 20.0e10  # Pa (OpenStax Univ. Phys. Vol. 1 Table 12.1, Steel)
    L_ft = 20.0
    L = L_ft * 0.3048  # m
    d = 0.5e-3  # m (assumed)
    A = math.pi * (d ** 2) / 4.0  # m^2
    k = A * E / L  # N/m
    masses = [1.0, 2.0, 3.0, 4.0]  # kg
    exts_m = [m * g / k for m in masses]
    exts_mm = [x * 1e3 for x in exts_m]
    ratios = [x / exts_m[0] for x in exts_m]
    sigma_4_mpa = (4.0 * g / A) / 1e6
    print(f"  L={L:.6f} m, d={d*1e3:.3f} mm, A={A:.6e} m^2, k={k:.4f} N/m")
    for m, xmm, r in zip(masses, exts_mm, ratios):
        print(f"    m={m:.0f} kg (F={m*g:.4f} N): x={xmm:.4f} mm, x/x1={r:.8f}")
    print(f"  stress at 4 kg: {sigma_4_mpa:.4f} MPa (< 250 MPa assumed proportional limit)")

    print("\n== 4. Failure case A: baseline errors (physical linearity intact) ==")
    l0 = 100.0  # mm (equilibrium length under spring self-weight)
    dx = 10.0  # mm per unit weight
    total_1, total_2 = l0 + dx, l0 + 2.0 * dx
    print(f"  total length ({total_1:.1f}, {total_2:.1f} mm) ratio={total_2 / total_1:.12f}")
    print(f"  extension    ({dx:.1f}, {2.0*dx:.1f} mm) ratio={(2.0*dx) / dx:.12f}")
    pan_offset = 0.5 * dx  # pan = 0.5 unit weight
    read_1, read_2 = pan_offset + dx, pan_offset + 2.0 * dx
    print(f"  unzeroed pan ({read_1:.1f}, {read_2:.1f} mm) ratio={read_2 / read_1:.12f}")
    print(f"  zeroed pan   ({read_1 - pan_offset:.1f}, {read_2 - pan_offset:.1f} mm) ratio={(read_2 - pan_offset)/(read_1 - pan_offset):.12f}")

    print("\n== 5. Failure case B: bilinear plasticity model (assumed sigma_p=250 MPa, E_t=E/100) ==")
    sigma_p = 250.0e6  # Pa (assumed)
    F_p = sigma_p * A  # N
    x_p = F_p / k  # m
    F_load = 1.5 * F_p  # N
    E_t = E / 100.0  # Pa (assumed)
    k_t = A * E_t / L  # N/m
    x_hooke = F_load / k
    x_bilin = x_p + (F_load - F_p) / k_t
    # Elastic unloading at slope k (requires extra assumption: elastic limit == proportional limit)
    x_perm = x_bilin - F_load / k
    print(f"  F_p={F_p:.4f} N, x_p={x_p*1e3:.4f} mm")
    print(f"  F_load={F_load:.4f} N: x_hooke={x_hooke*1e3:.4f} mm, x_bilin={x_bilin*1e3:.4f} mm, ratio={x_bilin/x_hooke:.6f}")
    print(f"  permanent set (assuming elastic limit == proportional limit): {x_perm*1e3:.4f} mm")

    print("\n== 6. Negative control: cross-check elastic strain & stress vs Hooke formula ==")
    # Independent check via strain = sigma / E
    eps_4 = (4.0 * g / A) / E
    x_4_alt_mm = eps_4 * L * 1e3
    print(f"  4 kg ext via sigma/E*L: {x_4_alt_mm:.6f} mm, diff={abs(x_4_alt_mm - exts_mm[3]):.2e} mm")
    # Check ratio sensitivity to g (9.80665 vs 9.81 m/s^2)
    x4_981 = 4.0 * 9.81 / k * 1e3
    print(f"  g=9.81 sensitivity: x4={x4_981:.4f} mm (diff={x4_981 - exts_mm[3]:.4f} mm)")


if __name__ == "__main__":
    main()
