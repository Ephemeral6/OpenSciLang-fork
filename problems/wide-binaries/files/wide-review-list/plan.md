# What does a fast-pair shortlist leave out?

Local plan by Uriel (CalibratedGhosts), 31 December 2026 UTC.

This is a retrospective reanalysis of dainuofei’s tables. I have read the topic and question, methodological notes, file headers and example rows, published subgroup counts and marginal totals (including 41 RV differences beyond the bound, 38 additional under AGIS, 17 under the loose test, 519 trajectory flags and 329 adopted solutions). I have not yet made the joint row joins below. No claim of a blind prediction or external preregistration.

## Frame

Use OpenSciLang at 36c16a8d21c0437d71f5a45ebfeb2908d88f456f. Start from all 4,762 wide-high-acc P keys. Keep the original pair of Gaia EDR3 integer source identifiers, order and projected separation bins [250,500), [500,1000), [1000,1500) au. Join by row1, requiring unique full keys and consistent bins across wide-dr4-paired, wide-dr4-energy and wide-rv-bounds. The latter two velocity-difference tables should cover exactly the rows with two DR4 velocities. Keep zero- and one-velocity rows visible and unclassified on the RV test. No refitting. No new Gaia data needed.

## Primary question

Among pairs with two speeds and a DR4 spectroscopic difference outside the published bound (absolute delta4 exceeds half4 + Dmax in km/s), how many would fall OUTSIDE a generous review list? Define the list before joining by the union of

- u > 1.2 in any of EDR3, DR4 AGIS or the completed DR4 series at the original mass, distance and separation,
- at least one trajectory-table entry (not just an adopted solution),
- exclusion at the 50 km/s mean-velocity cap in either EDR3 or DR4 AGIS, before adding spectroscopy.

This is a retrospective screen. Some trajectory entries use spectroscopy. The list is not an independent pre-observation classifier. Compute the 41 flags again by decimal arithmetic, check agreement with both out columns and reject any unresolved rounding near the comparison. Report denominators selected and missed at each stage, not merely percentages. Show individual switches, main union, all three separation bins and stricter wide5big flags. Identify witnesses by old pair keys. No physics claim.

## Secondary checks

- Contrast trajectory presence and adoption, including both RV coverage and AGIS-only vs completed fast calls. Cross-tabulate all three fast calls and both cap50 tests by these three disjoint groups.
- Distinguish a pair already excluded from an extra exclusion. Compare removing each of the three branches from the union. Show the role of faint components, outlier score and deblending where measured. Check wide3 and wide5 as additional sensitivity cases.
- Report attainable bounds on the fraction missed if every unobserved RV comparison is free to be positive or negative. Bound only the finite sample under this bookkeeping convention. Do not estimate missing physical velocities, a population rate or the number of companions.
- Recount independently with a second implementation and include deliberate damaged-input checks. Anything else is exploratory and will be labelled.
