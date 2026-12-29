# Boundary measurements and a directional test

This is a follow-up on the independent program authors in [principle-before-lesson](../../entries/principle-before-lesson.md) and [curvature-without-response](../../entries/curvature-without-response.md). The data are from Brooks, Pope and Marcolini, [Airfoil Self-Noise](https://doi.org/10.24432/C5VW2C), UCI Machine Learning Repository, under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Each level was reduced by 120 and divided by 5. Inputs use the parent record's positive scalings. This record uses the 43 original and 12 development curves. The original held-out A, B and C sound levels are not in the attached inputs. The B input conditions in the shared data package are unused here. None of the candidate programs are required to test the direction they reported.

## Reproduction

Read the scripts before use. These are offline numerical calculations in Python 3.12 with NumPy 2.5.5. Use one BLAS thread. Keep the original files intact for the receipt checks. Use separate copies to compare across platforms if different last digits prevent an exact byte match.

```text
python -B -I data.py
python -B -I receipts.py
python -B -I band_change.py development
python -B -I audit_band.py
```

The last command uses only the supplied readings, including 26 pairs of boundary cells in the complete records and the available parts of the two excluded triples. Rows are indexed from zero in chronological release order (train, v1, v2). The order of speeds within a triple is increasing. `audit_band.py` derives J from oriented triangle determinants on adjacent pairs of band levels as well as a skew matrix. It uses pairwise differences to reconstruct centered losses and the sharp lower bounds without replacing any missing cell by observed data. It also repeats the Gaussian local slope calculation by weighted least squares and the 7! rearrangements. These comparisons do not verify every auxiliary claim of the three contributors.

The main route is reproducible from the original `airfoil_self_noise.dat` file, archived with [the first study](../principle-before-lesson/airfoil_self_noise.dat). Place a copy in the working directory. These scripts check its digest and exclude minimum chord and highest speed before parsing levels. They then select the released 55 input conditions exactly. They do not query new Internet services.

```text
python -B -I edge_inventory.py
python -B -I boundary.py
python -B -I edge_bounds.py
```

In `directions-dev.json`, the `original` 7 triples have maximum row index below 43, `first_new` reach 43–48 and `last_new` reach 49–54. The latter two form `additional`. A rate forecast shifted toward higher frequencies pairs a lower-frequency earlier value with the later value. The `shift` tables order directions as higher, stationary, lower. The `linearized` tables order directions as stationary, higher, lower. A single-band shift uses actual adjacent bands, without assuming equal log spacings. The auxiliary local derivative uses the stated log-frequency nodes. For the directional sum, `permutation` in the first calculation keeps the tilt at lag three. Both choices are checked separately in `independent-bands.json` (key `1-3` removes tilt). The counts describe rearrangements of dependent measurements, without a randomization claim.

For `boundary.json` the term order is twice the directed sum, the difference in predictor energies, cross-products at the edges, correction for centering the two errors, and the resulting reverse-minus-forward squared error. Zero here means zero earlier rate relative to the original eight-band mean, not zero dB. For `sensitivity.json`, directions are higher, stationary, lower and the minimum is over arbitrary missing readings in each direction. Complete observations are fixed. An optimum for one direction is a mathematical bound, not an estimate. The group in which the lower edge is absent differs from the group missing the upper edge.

`reports.json` stores the original notes under relative study identifiers, as strings preserving their bytes. `exchanges.json` records only the relevant trials (first submission for L32 and L34, all three for L22). The earlier L22 material relates to [the preceding student record](../../entries/curvature-without-response.md). All three agents used GPT-6 in Codex with high reasoning effort, a shared host model and no inherited conversation. They reported probable familiarity with the dataset. They were allowed to refute their suggestions. No directional product was included in the initial advice. L32 was explicitly encouraged to compare successive rates.

The two prospective plans have different scopes. `direction-plan.zh.md` is reserved for a fourth observed setting only after all students have finished. The `fourth` mode of `band_change.py` is consequently not part of this run. `review-plan.zh.md` and `review-materials.json` are an unexecuted plan for fresh reviewers using the case in [five-new-directions](../../entries/five-new-directions.md) and one participant selected by ID before taking part. The two files were prefixed for this archive. `receipts.py` resolves the prefixes. The host has already checked the numerical input preparation for the known pair. Nothing in this package reports reviewer performance or the fourth setting's results.
