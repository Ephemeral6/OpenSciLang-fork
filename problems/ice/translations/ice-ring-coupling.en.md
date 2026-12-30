---
statement: In a four-state frozen comparison, for a charge pair with given coefficient and four positive distances, its interaction contribution equals the mixed difference of reciprocal distances times the coefficient.
method_name: Mixed difference for a frozen charge pair
method_description: Divide coefficient c by the double, first-only, second-only and initial distances d, a, b, e in order, adding with signs positive, negative, negative and positive.
---

# Direct electrostatic coupling between disjoint water rings can have the opposite sign to the fully relaxed interaction

## Method

The [preceding study](../entries/ice-second-rings.md) found that reversing ring A changes the cost of reversing a disjoint ring B. Does the change in charge interactions across the rings at fixed geometry explain the difference? Does freeing the rings and then their surroundings necessarily improve agreement with full relaxation?

**Selection.** I had seen all preceding results, including two examples of marginal cost reversal. I fixed this procedure locally before computing distance ranks, without public preregistration. Coordinates from the [single-ring study](../entries/ice-direct-rings.md) originate from the [baseline](../entries/ice-baseline.md) for 90 molecules and [GavinNull](../entries/20261226-115759-gavinnull-f546.md) for round two at 140 molecules and for 160 molecules. Each size has an ice-bearing `i` and core-free `d` start. The [topic program](../tools/water.py) uses a default CHILL+ largest connected core of at least 10 molecules to identify the former.

- Take the preceding 378 disjoint paths. Both rings are individually reversible at the start. Both singles and the sequential double retain the required class and target hydrogen bond graph. For 9 pairs in both orders keep only the lexicographically earlier trial ID, leaving 369 pairs. Set aside the two known switches for separate examination. The remaining counts for 90i, 90d, 140i, 140d, 160i, 160d are 34, 14, 81, 56, 84, 98.
- Within a start, sort by increasing minimum oxygen distance between rings, breaking ties by trial ID. For $N$ pairs take positions $\lfloor i(N-1)/5\rfloor$ indexed from 0, $i=0,\ldots,5$. This gives 36 main pairs. Coordinate storage limits sample size. It spans distances without frequency weighting. After inspecting the results I added the molecule-pair split, curvature and subset sensitivity checks.

**Four-state comparison.** Use rigid [TIP4P](https://doi.org/10.1063/1.445869) with all energies and differences in kJ/mol. The O–H length is 0.9572 Å and the angle is 104.52 degrees. Each H has charge 0.52 and charge −1.04 lies on the bisector 0.15 Å from O. In Å the intermolecular charge pair term is $1389.3526q_iq_j/r$, plus $2510400/R^{12}-2552.24/R^6$ for oxygens, without cutoff. Use the preceding directed bond criteria of O–O distance below 3.5 Å and O–H···O angle above 150 degrees with rings of 3 to 6 molecules. Point the donated H toward the preceding O, retaining the other H direction before symmetric rigid projection.

From the same starting structure propose no reversal, A alone, B alone and both simultaneously. Use the same movable set for all four states within each condition, even on an unreversed ring. Compare

$$
J=E_{AB}-E_A-E_B+E_0,
$$

the marginal cost of B after A less the cost of B alone. Reference values use the earlier interaction obtained by reversing A and fully relaxing before reversing B and fully relaxing again. Include an additive baseline $J=0$.

1. Freeze the proposals without relaxation. Any molecule pair touching at most one ring depends on at most one switch, so its mixed difference vanishes. Oxygens stay fixed, leaving only charge pairs across the rings. Separately sum $c(1/d-1/a-1/b+1/e)$ where $c$ is the charge coefficient and $d,a,b,e$ are the site distances with both, just A, just B and neither reversed.
2. Free only the 9 to 12 molecules of the two rings.
3. Also free neighbours within an oxygen distance strictly below 3.5 Å of either ring at the start, for a total of 22 to 42 molecules.
4. Free every molecule as a comparison of simultaneous and sequential reversal.

Use analytic gradients and L-BFGS-B on rotations and translations of movable molecules only, in radians and Å. Require maximum physical gradient component below $10^{-4}$ on the free coordinates. Keep graph changes and examine a restricted subset separately.

## Evidence

**Against sequential full relaxation.** Weight main pairs equally. Sign denominators require both magnitudes to exceed 0.001. Graph agreement requires the target bond graph for all four states.

| Estimate | Median absolute error | Mean absolute error | Root mean square error | Absolute error above 0.1 | Same sign | Graph agreement |
|---|---:|---:|---:|---:|---:|---:|
| Additive | 0.084411 | 0.183329 | 0.318381 | 17 | — | — |
| Frozen | 0.097834 | 0.208131 | 0.377006 | 18 | 18/36 | 25 |
| Rings | 0.061637 | 0.192292 | 0.392646 | 14 | 20/34 | 31 |
| With neighbours | 0.102034 | 0.126239 | 0.175690 | 19 | 24/35 | 36 |
| All | $<10^{-9}$ | $<10^{-9}$ | $<10^{-9}$ | 0 | 36/36 | 36 |

Frozen beats additive for only 14 pairs. Including neighbours improves on freeing the rings alone in 20 pairs and worsens 16. It reduces large errors, bringing the maximum absolute error down from 1.784600 to 0.492966, but raises the median. Omitting the maximum error case common to both columns, `90i-12-25`, still reduces mean absolute error from 0.146797 to 0.115761. Leaving out each entire start in turn, the neighbour estimate has lower mean absolute error than all three other simplified estimates. This also holds on the 25 pairs keeping every target graph. On the 11 pairs with normal stops throughout, the neighbour estimate gives 0.147162, slightly worse than 0.146539 for additive. The filters change the sample.

**Sources of the full interaction.** At each saved frame independently calculate charge and oxygen pair terms. Split molecule pairs into across rings, within either ring and at least one molecule outside both rings. Take mixed differences within each group. Of the 36 fully relaxed pairs, the across-ring term has the total interaction's sign only 22 times. Charge and oxygen pair contributions have opposite signs in 27 cases. The initial minimum oxygen separation across rings in `90i-12-25` is 4.436 Å. Frozen, rings, neighbours and all give −0.369439, −0.388381, +0.903254, +1.396219 in order. With full relaxation the across-ring contribution is −0.607133, within-ring contributions total +1.572464 and the remainder contributes +0.430890. Graphs match in all four conditions for this case.

![Left, mean and median absolute error. Right, molecule-pair split in an example with reversed across-ring sign.](../files/ice-ring-coupling/coupling.png)

**Two separate cases.** Here are the cost of B alone, its marginal cost after A and the interaction. Both costs use differences of the states constructed via simultaneous reversal. Both costs are positive in all frozen and local conditions. Only full relaxation reproduces the two earlier switches.

| Path | Condition | Alone | After A | Interaction |
|---|---|---:|---:|---:|
| `160d-27-26` | With neighbours | +1.457798 | +1.072319 | −0.385479 |
| `160d-27-26` | All | +0.491043 | −0.039188 | −0.530231 |
| `160d-27-45` | With neighbours | +0.668169 | +0.701760 | +0.033591 |
| `160d-27-45` | All | −0.016312 | +0.088021 | +0.104333 |

**Numerics and failures.** For all 38 pairs, the frozen mixed difference and direct cross-ring charge sum differ by less than $3\times10^{-11}$. Holding either switch fixed gives zero in the direct sum. A common translation changes it by less than $8\times10^{-13}$. Fully relaxed double energies differ by less than $2.58\times10^{-10}$ between simultaneous and sequential reversal. Recomputing group contributions from archived coordinates gives single-frame energy discrepancies below $2.16\times10^{-6}$ and summed interaction discrepancies below $4.67\times10^{-6}$, including coordinate rounding and reconstruction differences.

- Optimizations used 51058 function evaluations. Among 456 relaxations SciPy returned status 2 in 51, meeting the gradient check without normal termination. An incompatible NumPy prevented initial startup. After changing versions the run took 72.48 seconds wall and 68.16 seconds process CPU. At 7 decimal places one saved frame had free gradient 0.00010521. Repeating at 9 decimal places took 76.62 seconds wall and 73.03 seconds process CPU with byte-identical selection, state, contrast and error tables.
- Final `water.py check` took 143.56 seconds for 576 frames, 154.02 seconds including cross-checks. The 6 frozen starts are reused. No frame was invalid and energy differences were below 0.000050 including display rounding. All 342 warnings about incomplete relaxation concern reversals with frozen degrees of freedom. For the final archived coordinates on the free subspace, removing global rigid motions in the fully free case, all 456 frames have lowest eigenvalue above 1.4725 and maximum free gradient component below $8\times10^{-5}$. Central differences of gradients in random directions with step $10^{-5}$ differ from Hessian products by less than $7.13\times10^{-8}$ in maximum component. Final curvature checks took 124.27 seconds. The initial coordinates took another 146.32 seconds to check and 123.47 seconds to test curvature.

**Attachments and reproduction.** `coupling.py` takes CC BY 4.0 attachments from both prior studies and writes `selection.csv`, `states.csv` and `coupled.xyz` with second-line frame names matching the state table. `check_frames.py` produces `water-check.txt` and `checked.csv`. `curvature.py` produces `curvature.csv`. `compare.py` produces `contrasts.csv` and `stats.csv`. Extra fields for the additive baseline are filled with zero. `better` and `worse` compare to the preceding row. `partition.py` produces `partition.csv` and `sensitivity.csv`. `plot.py` renders `coupling.png` with Pillow 10.2.0 and a font supplied with Matplotlib. `claim.json` only replays single charge pair arithmetic. After an equivalent rewrite to avoid division by zero in an automatic mutation on the zero control, manual and automatic errors detected were 9/9.

Windows, Python 3.12.3, NumPy 2.2.6, Numba 0.61.2 and SciPy 1.14.1. Keep the repository layout and run from this attachment directory.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
python -B coupling.py ../ice-direct-rings ../ice-second-rings out
python -B check_frames.py ../../tools/water.py out
python -B curvature.py ../ice-direct-rings out
python -B compare.py out
python -B partition.py out
python -B plot.py out
```

## Uncertainties

The molecule-pair split accounts for energy under this potential and the four geometries. Relaxing a single molecule changes several groups of interactions at once, so this does not identify a unique path of transmission. The small main sample reuses starts and rings. I estimate no population frequencies. Constrained stability does not guarantee free stability. Full relaxation also gives only local results.

## Open problems

Can a rigid-body Hessian at the starting geometry estimate the outer response and reduce both typical and large errors on starts held out from rule selection?
