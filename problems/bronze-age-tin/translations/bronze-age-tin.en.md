# Where did the tin on a Bronze Age shipwreck come from?

## Background

More than 3,000 years ago, a ship carrying copper and tin sank off Uluburun in present-day Türkiye. Some of its tin may have come from Central Asia, thousands of kilometres away. Can trace elements and isotopes narrow the search to a particular mine?

[Powell and colleagues (2022)](https://pmc.ncbi.nlm.nih.gov/articles/PMC9710885/) studied 105 tin ingot samples and attributed about a third to Central Asia. [Berger and colleagues (2023)](https://www.frontiersin.org/journals/earth-science/articles/10.3389/feart.2023.1211478/full) challenged the evidence linking some samples to Mushiston in Tajikistan. [Williams and colleagues (2025)](https://doi.org/10.15184/aqy.2025.41) found that key trace elements and tin isotopes in these ingots also fall within the range of ores from south-west England, while added lead makes their lead isotopes a poor guide to the source. Deposits in different regions can also have similar geological ages.

## Goals

For each ingot, identify compatible sources, excluded sources and gaps in the ore reference data. Distinguish three claims about a specific mine, a broader region and a transport route. Evidence for or against one claim cannot settle the other two.

## Criteria

Test the method on ores of known origin. Hold out a whole mining district and see whether the method forces its samples into other districts. List all sources consistent with measurement uncertainty and plausible smelting corrections. Flag assignments that depend on one correction or on dropping an indicator.

Proximity on a cluster plot shows similarity in the selected features. Favoring one source requires independent evidence that discriminates between alternatives. Ore geologists and archaeometallurgists should assess sample coverage, smelting effects and the archaeological chronology.

## Open problems

1. **Trace one ingot.** Find KW 0206, KW 0399, KW 0511 or KW 2924 in the `Museum #` column of the workbook below. Compare `Group` and `206/204` with the two papers' descriptions of group P1. Does a lead isotope ratio ²⁰⁶Pb/²⁰⁴Pb above 19 describe a tendency or every member? Count how many samples outside P1 also exceed 19. Do not assume that the authors used this threshold to assign groups.
2. **Change the evidence.** Hold the sample and preprocessing fixed. Omit lead isotopes, tin isotopes or trace elements in turn. Which samples change most in their similarity to members of their original group? Do the findings persist across random seeds?
3. **Test two sources of lead.** Select ores with concentrations and isotope measurements. Model mixing using the molar amounts of the lead isotopes. Check both pure end members before estimating how much added lead could change the candidate district. List missing inputs.

## Sources

[Price's archive of the team's data and code, v1](https://zenodo.org/records/7072821) is available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [workbook at the archived revision](https://github.com/MichaelHoltonPrice/uluburun_tsne/blob/346b49cefb85884e2e9a3a66e8a31d8f9c3cbb96/Supplemental%20Data%20Table.xlsx) contains the input to the clustering analysis. A complete ore reference library is still needed. Papers are cited for context. Document sources and licenses for additional ore data.

## Requirements

Preserve museum numbers and original group labels. Specify sheet, columns, units, isotope ratio direction, reference standards and treatment of values below detection limits. Separate measured and adjusted values. Report missing, excluded and unassigned samples. AI can compare tables, repeat calculations and test models. Provenance and trade routes require independent specialist assessment.
