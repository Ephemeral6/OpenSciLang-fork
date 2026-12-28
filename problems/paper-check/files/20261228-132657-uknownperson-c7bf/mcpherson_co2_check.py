"""Recompute implied biological net CO2 (sequestration minus releases) from
McPherson et al. 2005 (NA-TP-05-05) Appendix B Tables B-1, B-4, B-7 using
Table A-1 emission factors (p. 55 / PDF p. 61).

Usage:
    python mcpherson_co2_check.py > mcpherson_co2_output.txt
"""

EF_ELEC = 1604.10 / 1000.0  # lb CO2 / kWh (Table A-1)
EF_GAS = 117.65 / 1000.0    # lb CO2 / kBtu (Table A-1)
LB_TO_KG = 0.45359237
CO2_PER_C = 44.0095 / 12.011

YEARS = [5, 10, 15, 20, 25, 30, 35, 40, "40-yr avg"]

# Inputs transcribed verbatim from McPherson et al. 2005 (NA-TP-05-05):
#   Table B-1 (p. 64 / PDF p. 70): Large tree (hackberry)
#   Table B-4 (p. 66 / PDF p. 72): Medium tree (red oak)
#   Table B-7 (p. 68 / PDF p. 74): Small tree (crabapple)
# Format: (Cooling kWh, Heating kBtu, Net CO2 lb)
TABLES = {
    "B-1 Large hackberry (Yard: West)": (
        [74, 188, 254, 301, 323, 333, 334, 333, 268],
        [938, 1987, 2778, 3400, 3796, 4028, 4136, 4105, 3146],
        [242, 568, 798, 979, 1097, 1171, 1213, 1225, 911],
    ),
    "B-1 Large hackberry (Yard: South)": (
        [30, 84, 140, 191, 233, 263, 283, 292, 189],
        [498, 885, 1464, 2032, 2555, 2955, 3227, 3336, 2119],
        [119, 271, 460, 642, 806, 933, 1024, 1069, 665],
    ),
    "B-1 Large hackberry (Yard: East)": (
        [47, 124, 181, 224, 250, 267, 275, 280, 206],
        [871, 1858, 2663, 3310, 3742, 4002, 4131, 4107, 3085],
        [191, 449, 666, 846, 973, 1062, 1118, 1140, 806],
    ),
    "B-1 Large hackberry (Public)": (
        [26, 64, 103, 137, 161, 184, 201, 212, 136],
        [1041, 2235, 3096, 3756, 4149, 4357, 4434, 4373, 3430],
        [177, 398, 593, 758, 878, 970, 1034, 1062, 734],
    ),
    "B-4 Medium red oak (Yard: West)": (
        [58, 129, 182, 213, 233, 238, 238, 235, 191],
        [518, 1063, 1493, 1816, 2040, 2152, 2197, 2198, 1685],
        [171, 375, 535, 645, 725, 758, 773, 770, 594],
    ),
    "B-4 Medium red oak (Yard: South)": (
        [19, 51, 79, 103, 120, 134, 141, 146, 99],
        [-226, -517, -633, -485, -363, -211, -95, 5, -316],
        [22, 63, 119, 199, 261, 312, 348, 369, 212],
    ),
    "B-4 Medium red oak (Yard: East)": (
        [34, 82, 120, 144, 159, 168, 171, 172, 131],
        [449, 956, 1371, 1703, 1934, 2056, 2109, 2120, 1587],
        [125, 287, 421, 521, 595, 634, 656, 660, 487],
    ),
    "B-4 Medium red oak (Public)": (
        [16, 36, 53, 69, 80, 89, 94, 97, 67],
        [663, 1363, 1898, 2275, 2533, 2657, 2702, 2697, 2099],
        [121, 260, 375, 469, 538, 578, 601, 607, 444],
    ),
    "B-7 Small crabapple (Yard: West)": (
        [6, 21, 56, 87, 114, 136, 162, 182, 96],
        [148, 432, 857, 1243, 1650, 1994, 2130, 2216, 1334],
        [34, 99, 223, 338, 457, 562, 660, 745, 390],
    ),
    "B-7 Small crabapple (Yard: South)": (
        [4, 12, 28, 42, 62, 78, 94, 107, 54],
        [116, 286, 345, 415, 681, 908, 773, 631, 519],
        [27, 69, 118, 168, 259, 341, 392, 439, 226],
    ),
    "B-7 Small crabapple (Yard: East)": (
        [5, 15, 38, 59, 80, 98, 117, 132, 68],
        [141, 407, 796, 1150, 1538, 1868, 1987, 2059, 1243],
        [31, 88, 187, 280, 389, 485, 571, 647, 335],
    ),
    "B-7 Small crabapple (Public)": (
        [4, 12, 26, 39, 56, 70, 82, 92, 48],
        [158, 473, 978, 1433, 1883, 2264, 2470, 2614, 1534],
        [32, 91, 189, 281, 390, 487, 573, 647, 336],
    ),
}


def main():
    # Positive control: Table 1 (p. 24) & text (p. 28) - Large hackberry Yard West Yr 20
    av_ctrl = 300.69 * EF_ELEC + 3400.13 * EF_GAS
    bio_ctrl = 979.10 - av_ctrl
    print(f"Control (Table 1, Hackberry Yard West Yr 20): avoided={av_ctrl:.2f} lb (text: 882 lb), "
          f"Net-avoided={bio_ctrl:.2f} lb (text: 109-12=97 lb)")

    # Check raw Net CO2 cells in [38, 58] lb (~17.2-26.3 kg)
    raw_hits = []
    bio_hits = []
    print("\nImplied biological net CO2 (Net CO2 - avoided CO2), lb (kg):")
    for name, (kwh, kbtu, net) in TABLES.items():
        parts = []
        for y, e, g, n in zip(YEARS, kwh, kbtu, net):
            if 38 <= n <= 58:
                raw_hits.append((name, y, n))
            bio = n - (e * EF_ELEC + g * EF_GAS)
            parts.append(f"{y}: {bio:.1f} ({bio * LB_TO_KG:.1f})")
            if 38 <= bio <= 58:
                bio_hits.append((name, y, bio, bio * LB_TO_KG))
        print(f"  {name}: " + "; ".join(parts))

    print(f"\nRaw Net CO2 cells in [38, 58] lb: {len(raw_hits)}")
    print(f"Implied bio net CO2 cells in [38, 58] lb (17.2-26.3 kg): {len(bio_hits)}")
    for h in bio_hits:
        print(f"  {h[0]} | {h[1]} | {h[2]:.1f} lb ({h[3]:.1f} kg)")

    # Other per-tree benchmarks reported in Ch. 2 (p. 10 / PDF p. 16)
    tf_lb = 50000 * 2000 / 1_000_000
    print(f"\nTrees Forever (50,000 short tons / 1M trees): {tf_lb:.1f} lb/yr ({tf_lb * LB_TO_KG:.1f} kg/yr)")
    chi_lb = 155000 * 2000 / 51_000_000
    print(f"Chicago (155,000 short tons / 51M trees): {chi_lb:.2f} lb/yr "
          f"(as C -> CO2: {chi_lb * CO2_PER_C:.2f} lb = {chi_lb * CO2_PER_C * LB_TO_KG:.2f} kg/yr)")


if __name__ == "__main__":
    main()