"""Unit checks for the "mature tree absorbs ~22 kg CO2 per year" citation chain.
Inputs are numbers quoted from the sources listed in the record; nothing is fitted."""
LB = 0.45359237          # kg per avoirdupois pound (exact)
SHORT_TON_LB = 2000.0
C_TO_CO2 = 44.0095 / 12.011  # molar-mass ratio CO2 / C

rows = []
def row(label, value, unit):
    rows.append((label, value, unit))

# 1. EEA (2011/2012) "about 22 kilograms" vs US "48 lbs" / "more than 48 pounds"
row("48 lb CO2 in kg", 48 * LB, "kg")
row("22 kg CO2 in lb", 22 / LB, "lb")
row("relative gap (22 kg - 48 lb)/48 lb", (22 / LB - 48) / 48 * 100, "%")

# 2. Carbon vs CO2 readings of the same number
row("C->CO2 factor 44.0095/12.011", C_TO_CO2, "-")
row("13 lb C/yr (Colorado page, adjacent paragraph) as CO2", 13 * C_TO_CO2, "lb CO2")
row("48 lb read as carbon -> CO2", 48 * C_TO_CO2, "lb CO2")
row("48 lb read as carbon -> CO2", 48 * C_TO_CO2 * LB, "kg CO2")
row("22 kg read as carbon -> CO2", 22 * C_TO_CO2, "kg CO2")

# 3. NC State "1 ton of CO2 by the time it reaches 40 years old" as a 40-yr mean
row("1 short ton / 40 yr", SHORT_TON_LB / 40, "lb CO2/yr")
row("1 short ton / 40 yr", SHORT_TON_LB * LB / 40, "kg CO2/yr")
row("1 metric tonne / 40 yr", 1000 / 40, "kg CO2/yr")

# 4. McPherson et al. 2005 (NA-TP-05-05) per-tree figures, for scale only
row("large yard tree, yr 20, sequestered 109 lb", 109 * LB, "kg CO2/yr")
row("ratio 109 lb / 48 lb", 109 / 48, "-")
row("large tree 40-yr mean NET CO2 (incl. avoided emissions) low 665 lb", 665 * LB, "kg/yr")
row("large tree 40-yr mean NET CO2 (incl. avoided emissions) high 911 lb", 911 * LB, "kg/yr")
row("small tree 40-yr mean NET CO2 low 226 lb", 226 * LB, "kg/yr")
# Guide p.10 prints "155,000 tons (140,600 t) of atmospheric CO2"; its source, Nowak 1994a
# (GTR NE-186, ch. 6, pp. 83, 89), gives the same figures as tons of CARBON. Use carbon.
row("Chicago: 155,000 short tons C/yr / 51 million trees", 155000 * SHORT_TON_LB / 51e6, "lb C/tree/yr")
row("Chicago: same, as CO2", 155000 * SHORT_TON_LB * C_TO_CO2 / 51e6, "lb CO2/tree/yr")
row("Chicago: same, as CO2 in kg", 155000 * SHORT_TON_LB * LB * C_TO_CO2 / 51e6, "kg CO2/tree/yr")
row("ratio 109 lb CO2 (yard tree) / Chicago mean CO2", 109 / (155000 * SHORT_TON_LB * C_TO_CO2 / 51e6), "-")

# Controls: values printed in the guide itself (should reproduce its own conversions)
row("control: 109 lb -> kg (guide prints 49 kg)", 109 * LB, "kg")
row("control: 665 lb -> kg (guide prints 302 kg)", 665 * LB, "kg")
row("control: 155,000 short tons -> t (guide prints 140,600 t)", 155000 * SHORT_TON_LB * LB / 1000, "t")

for label, value, unit in rows:
    print(f"{label:70s} {value:12.3f} {unit}")
