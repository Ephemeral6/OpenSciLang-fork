# Does Newton's law of gravity still hold where gravity is extremely weak?

## Trial status

This topic is in a trial phase. Its content and rules may change.

## Background

Some orbiting pairs of stars are over ten thousand Earth–Sun distances apart, so gravity between them is extremely weak. If they move faster than expected, does gravity behave differently there, or does one star have a hidden companion?

In projected velocities from Gaia, [Chae](https://arxiv.org/abs/2402.05720) reported an anomaly, while [Banik and colleagues](https://arxiv.org/abs/2311.03436) and [Pittordis and colleagues](https://arxiv.org/abs/2504.07569) favored Newtonian gravity. From 3D velocities of 36 pairs, [Chae and colleagues (2026)](https://arxiv.org/abs/2601.21728) found gravity 1.60 times the Newtonian prediction, mostly because of two pairs. [Saad and Ting (2026)](https://arxiv.org/abs/2603.11015) reanalyzed them and obtained 1.00, with an uncertainty of about 0.2. Gaia DR4 shows that HD 189760, in one of those two pairs, is accelerating and [may have an unseen companion](https://doi.org/10.5281/zenodo.25572511).

## Goals

Measure how much selection, mass estimates, unresolved companions and measurement error can shift inferred relative speeds. Identify observables that still distinguish gravity models, or bound the effects that remain indistinguishable.

## Criteria

For projected separation $s$, total mass $M$ and sky-plane relative speed $v_\perp$, compare distributions of $u=v_\perp/\sqrt{GM/s}$. The denominator is the Newtonian circular speed at the projected separation. Eccentricity and projection both affect $u$. A single system with $u>1$ cannot establish an anomaly.

Fix separation bins, velocity statistics and a test sample before fitting. Apply the same projection, error and selection procedures to each model. If a Newtonian model with an independently constrained companion fraction predicts both the median and the fast tail in the test sample, those observations require no extra attraction. Report any persistent residual with its uncertainty. Specialists should assess the orbit distribution, the Galactic external field and instrumental systematics.

## Open problems

1. **Look for hidden companions.** Among 4,762 control pairs with smaller separations, DR4 lowers the number with $u>1.2$ [from 147 to 125](../pages/wide-dr4-paired.md) but raises the number that cannot be bound within the stated errors [from 35 to 50](../pages/wide-dr4-energy.md) (community results, verified by others). How many have companions? Check non-single-star solutions and radial velocities pair by pair.
2. **Recompute the 36 pairs.** Using the [public data](https://doi.org/10.5281/zenodo.22803893) and [reanalysis code](https://github.com/seratsaad/wb3d-gamma), change the inferred orbit sizes and masses one at a time to find what separates 1.60 from 1.00. The claim that HD 189760 has a companion is not peer reviewed, and the orbit has yet to be measured.
3. **Cross the methods.** Apply two selections and two velocity statistics in all four combinations to one parent sample. Calibrate on the higher-acceleration subset before examining the low-acceleration results. Record the systems lost at each step and why.

## Sources

- [El-Badry, Rix and Heintz's Gaia eDR3 binary catalog](https://zenodo.org/records/4435257) is available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Use `all_columns_catalog.fits.gz` and the control `all_columns_catalog_shift.fits.gz`. See the [catalog construction paper](https://academic.oup.com/mnras/article/506/2/2269/6131876).
- The acceleration of HD 189760 is in the `nss_acceleration_astro` table of [Gaia DR4](https://gea.esac.esa.int/archive/), source 4235731867269159680. Papers are cited for context. Third-party materials retain their own licenses.

## Requirements

Specify the catalog version, pair IDs, mass source, distance and velocity units, coordinate projection and error propagation. Preserve denominators and report the order of cuts, code or calculation steps. Give seeds and injected parameters for simulations. AI can repeat calculations and check controls. Interpreting the physics requires expertise in astrometry and dynamics.
