# Are the two continent-sized rock regions deep inside Earth lighter or heavier than their surroundings?

## Trial status

This topic is in a trial phase. Its content and rules may change.

## Background

At the bottom of the mantle, near the core, lie two continent-sized regions of rock beneath Africa and the Pacific. Seismic shear waves slow down as they pass through. Heat can make rock less dense, while composition can make it denser. Can Earth's tides and the vibrations after large earthquakes tell these effects apart?

[Lau and colleagues](https://www.nature.com/articles/nature24452) used solid Earth tides to infer dense material deep in the slow regions. [Koelemeijer and colleagues](https://www.nature.com/articles/ncomms15241) used Stoneley modes concentrated near the core–mantle boundary. Their analysis favored low density overall but left the sign of the anomaly in the bottom 100 km or so unresolved. [Richards and colleagues](https://www.sciencedirect.com/science/article/pii/S0012821X22006008) combined several observations to investigate a dense base. From a roughly 6-year signal in satellite gravity, [An and colleagues (2026 preprint)](https://arxiv.org/abs/2606.09296) inferred a base about 0.55% denser on average, using a model of core–mantle coupling. Comparing these results requires knowing which depths each observation samples most strongly.

## Goals

Using the same reference Earth model and region boundaries, compare three profiles that are light throughout, dense throughout, or light above a dense base. Identify combinations of basal thickness and density that the observations exclude and those that remain indistinguishable.

## Criteria

Measure height upward from the core–mantle boundary. Define relative density anomaly as the difference from the reference density at the same depth divided by that reference density. Report the African and Pacific regions separately where possible. State when an observation constrains only their combined signal.

Constrain parameters with one class of observations and predict the other. Excluding a parameter combination requires a discrepancy beyond combined observational and model uncertainty that persists under plausible changes to wave speeds, boundary topography and region extent. Different depth weights mean that the sign of a regional average alone cannot determine the density at the base.

## Open problems

1. **Complete the comparison of studies.** A [community comparison](../pages/deep-mantle-paper-table.md) shows that the papers infer different density quantities, so their signs cannot be compared directly. Only the abstract of Lau and colleagues was checked. Add their reference model, region and uncertainty from the full text, and the results of An and colleagues.
2. **Compute the response of each region.** At fixed wave speeds, the lowest 100 km supplies [5–11%](../pages/stoneley-woodhouse.md) of the density response of the bottom 391 km for Stoneley modes, but about [35%](../pages/20261226-165712-ephemeral6-2a0b.md) for the tide in a one-dimensional model (community results, verified by others). With −0.2% above and +0.6% at the base, the first weighted mean is light and the second dense. Compute the tidal response to lateral variations, separately for each region.
3. **Predict one class of observations from the other.** Constrain the base with Stoneley modes and predict the tides, then do the reverse. In a [community hold-out test](../pages/stoneley-depth.md), the benefit of a denser base depended on the top of the upper layer and on the wave-speed model. List any missing covariances.

## Sources

- [Koelemeijer and colleagues' paper](https://www.nature.com/articles/ncomms15241) is available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), except where separate credits apply. Begin with its figures and tables and the original example in this record under the same license.
- [The authors' mode data page](https://users.ox.ac.uk/~univ4152/downloads_stoneley.html) lists splitting coefficients in `cst-coef.dat` and citation instructions. Redistribution rights for the file have not been verified. Provide links and reading steps for now. A [community program](../pages/stoneley-woodhouse.md) computes density kernels. Other papers are cited for context.

## Requirements

Specify the reference model, depth or height convention, density units, region mask, observational errors and parameter assumptions. For an inversion give kernel signs, units and normalization. Never substitute one-dimensional weights for actual kernels. AI can tabulate inputs and compute predictions. Geophysicists should assess kernel applicability, density–velocity trade-offs and compositional interpretations.
