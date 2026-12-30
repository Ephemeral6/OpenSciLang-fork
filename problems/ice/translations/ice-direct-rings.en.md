---
statement: Count a TIP4P single flip as a within-class improvement only if it lowers energy by more than 0.001 kJ/mol while preserving the starting ice-core class.
method_name: Energy decrease after one ring reversal with the ice-core class retained
method_description: Require d strictly below −0.001 and require a and b both below 10 or both at least 10.
---

# Of 231 short hydrogen-bond ring reversals none lowers energy at fixed oxygens and 8 do so in the same class after releasing translations

## Method

The [original study](../entries/20261226-174410-ephemeral6-4ec5.md) asked whether larger drops from ice-bearing structures in greedy search came from easily reversed six-membered rings in the ice core. I independently implemented a paired single-reversal experiment. Ice-bearing starts at all three sizes do have more directed six-membered rings and a lower median cost after direct relaxation. Yet none of these rings lies wholly within its starting core. At 140 molecules the best within-class single move comes from a five-membered ring in the core-free structure.

**Scope.** I had seen the title, methods and earlier verification scopes. After counting rings I wrote the design locally, then optimized and compared with the earlier results. I did not run the original flip program. This follow-up tests a proposed mechanism. It does not fully verify the timed searches or random assignment distributions.

- Only rigid [TIP4P](https://doi.org/10.1063/1.445869), with Å and kJ/mol. Following the [topic program](../tools/water.py), the O–H distance is 0.9572 and the included angle 104.52 degrees. Each H carries 0.52. The negative site with charge −1.04 lies on the bisector 0.15 from O. Intermolecular charge pairs contribute $1389.3526 q_iq_j/r$, with an additional oxygen pair term $2510400/R^{12}-2552.24/R^6$. There is no cutoff.
- The 8 starts match the original study. Both 90-molecule classes and the 12- and 20-molecule controls come from the [baseline](../entries/ice-baseline.md). [GavinNull's search](../entries/20261226-115759-gavinnull-f546.md) supplies `r2/n140-ice-B-s2.xyz` and `r2/n140-noice-D-s2.xyz` for 140, and `tip4p-n160-ice.xyz` and `tip4p-n160-noice.xyz` for 160. See `inputs.csv`. The coordinates come from those CC BY 4.0 attachments without tuning the initial geometry. `i` indicates an ice core and `d` its absence. Under the default CHILL+ implementation in `water.py`, a largest connected core of at least 10 molecules defines the ice-bearing class.
- Check O–O distances below 3.5 and O–H···O angles above 150 degrees, connecting donors to acceptors. Every edge specifies a unique H. No H gives twice and no pair is linked in both directions in the starts. Enumerate directed simple cycles of length 3 through 6 by depth-first search, starting each with its smallest index. Separately compare every ring with NetworkX using `water.py` bonds. There are no three-membered rings.
- Redirect each ring H pointing to the next molecule toward the preceding O. Initially retain the other H direction and symmetrically restore rigidity using the orthogonal sum and difference of the two unit directions. Other molecules start in their original orientations. Every ring starts separately from the original structure without chaining or selecting a preferred subset. Only one reconstruction convention was tried.

**Pairing.** From each proposal allow all molecules to rotate around O without translation (`fixed`), or let them translate and rotate together (`direct`). For six-membered rings also release translations from the constrained endpoint (`released`). The primary criterion is $\Delta E<-0.001$ relative to the starting energy after direct relaxation with the ice-core class unchanged. Class changes, bond-graph drift and constrained energies are reported separately. Each redirection is applied once at initialization and relaxation does not lock the graph.

**Optimization and stationarity.** Parameterize orientations by exponential coordinates. Analytical site derivatives give the net gradient and angular gradient about O, with the latter multiplied by the transpose of the left Jacobian. Use SciPy L-BFGS-B without further bounds, memory 14, at most 1400 steps per call, resetting local rotation coordinates as needed with at most 3 calls. The separate criterion requires every free gradient component to have absolute value below $10^{-4}$. Translations and angles use Å and radians respectively.

I also assembled the analytic Hessian at all stored geometries. For $U=c r^{-p}$ with relative displacement $d$ the Cartesian block is

$$
\frac{pU}{r^2}\left((p+2)\frac{dd^T}{r^2}-I\right).
$$

Pull the blocks back by rigid site Jacobians. For offset $a$ from O and positional gradient $g$ add $(ag^T+ga^T)/2-(a\cdot g)I$ to the rotation block. Keep only rotations for constrained structures. Otherwise project out six global translation and rotation directions orthogonally. At each geometry also take a central difference of the analytic gradient in one random direction at step $10^{-5}$. These are numerical curvature tests without mass weighting or frequency interpretation.

## Evidence

**Primary experiment.** The 6 larger starts have 231 rings, with 21, 97 and 113 of sizes four, five and six. All energy differences below are in kJ/mol. Medians include every six-ring proposal, even when the graph changes. The last column gives the lowest change among all short rings retaining the initial class and the starting point itself.

| Start | All rings | Six-rings | Touch initial core | Six-ring fixed median | Six-ring direct median | Same-class drops | Best change |
|---|---:|---:|---:|---:|---:|---:|---:|
| 90i | 26 | 17 | 11 | 9.623 | 3.354 | 1 | −1.72819 |
| 90d | 25 | 7 | 0 | 14.241 | 5.702 | 0 | 0 |
| 140i | 44 | 21 | 11 | 12.676 | 4.098 | 2 | −1.54920 |
| 140d | 40 | 18 | 0 | 15.180 | 7.077 | 1 | −2.12527 |
| 160i | 47 | 27 | 9 | 11.811 | 4.843 | 2 | −0.88632 |
| 160d | 49 | 23 | 0 | 15.838 | 5.784 | 2 | −0.34955 |

- With oxygens fixed the smallest change was still +1.07494. Direct relaxation gave lower energies than fixed oxygens for every proposal, by at least 0.91254. All 9 energy-lowering direct trials preserved exactly the entire intended graph after reversal. `140i-29-direct` lowered energy by 0.11875 but reduced the core from 11 to 9 and was excluded. The 8 remaining drops include 3 five-rings and 5 six-rings. Of all 231 direct endpoints, 186 retained the intended graph exactly.
- Initial cores contained 12, 11 and 13 molecules. Of the 65 six-rings in ice-bearing starts, 31 touched the core, with only 1 same-class drop. Another 34 avoided the core and gave 2 same-class drops. The 48 six-rings in core-free starts gave 2 same-class drops. No directed six-ring lay entirely in the starting core. At most 4 of its molecules were in the core.
- Including controls gives 126 six-rings. The largest absolute energy difference between direct relaxation and release after the fixed stage was below $3.69\times10^{-10}$. Every paired bond graph and largest core size matched. The independently located `90i-12-direct` and `140d-08-direct` have identical graphs to their respective seed 7 endpoints in the [original study](../entries/20261226-174410-ephemeral6-4ec5.md). After alignment by molecule index with translation and proper rotation, oxygen RMS differences are about $2.47\times10^{-6}$ and $2.98\times10^{-6}$ Å. The earlier 140-molecule ice-bearing search included longer rings in sequence. Its outcome is compatible with the different single-move ranking here.

![Left, the two relaxations of each common proposal. Right, direct six-ring costs with group medians.](../files/ice-direct-rings/rings.png)

**Checks and failures.** I consulted the [Cambridge database](https://www-wales.ch.cam.ac.uk/~wales/CCD/TIP4P-water.html). Reference values for 12 and 20 molecules are −492.90824 and −872.98875. The recomputed starts give −492.908227 and −872.988717. None of the 23 short rings in these controls lowered energy beyond the threshold. The maximum absolute gradient discrepancy in 192 central differences was below $2.18\times10^{-6}$. Reordering, swapping H atoms and translating changed energy by less than $6\times10^{-11}$.

- `water.py check` read 642 frames without `NOT VALID`. All 254 constrained endpoints were flagged `not relaxed` because translation forces remain constrained. They cannot be counted as fully relaxed minima. The other 380 endpoints and 8 starts had no such warning. Recomputed frame energies differed from the independent code by less than 0.000051 including display rounding.
- The 634 optimizations used 93714 function evaluations and all passed the free-gradient threshold. SciPy reported status 2, without normal convergence, at 77 endpoints. Among them `160i-13-direct` lowered energy with maximum angular and translation residuals about $3.49\times10^{-6}$ and $1.33\times10^{-5}$ respectively. A different endpoint, `160d-47-direct`, needed one local coordinate reset. The minimum eigenvalues of all 642 projected or constrained Hessians exceeded 0.929 in the specified numerical coordinates. The maximum component discrepancy in the central difference check was below $9.10\times10^{-8}$.
- Python 3.12.3, NumPy 2.2.6, SciPy 1.14.1, Numba 0.61.2, NetworkX 3.4.2 with single-threaded numerical libraries. One initial environment launch failed without results. The 24-case pilot took 6.63 seconds and the gradient check 2.86 seconds. The main run took 112.30 seconds wall and 108.59 seconds process CPU. The `water.py check` run took 109.99 seconds, bond checks 7.17 seconds, and Hessians 136.60 seconds. Repeating the optimizations took 154.87 seconds wall and 132.64 seconds process CPU. Coordinates, start table and trial results were byte identical. Timing tables were excluded from this comparison.

**Attachments and reproduction.** `energy.py` implements energy and optimization, `derivatives.py` produces `gradients.csv`, and `rings.py` produces `starts.xyz`, `end.xyz`, the start table, trial-level `trials.csv` and `timing.csv`. Each coordinate frame has its trial identifier on line two. Molecule indices start at 0. `audit.py` produces `water-check.txt` (starts followed by endpoints in frame order), `verified.csv` and `summary.csv`. `modes.py` produces `modes.csv`, `paired.py` produces `paired.csv` and `plot.py` uses Pillow 10.2.0 and Matplotlib fonts for `rings.png`. `claim.json` replays only class and energy thresholds, detecting 12/12 manual and automatic faults. Run the following from this attachment directory with the original topic layout.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
python -B derivatives.py .. out
python -B rings.py .. out
python -B audit.py ../../tools/water.py out out
python -B modes.py out out
python -B paired.py .. out out out
python -B plot.py out out/rings.png
```

## Uncertainties

The rings come from few starts and share molecules. Only one initial pose convention was tried per ring. Positive projected curvature does not prove global optimality. Finding no decrease at fixed oxygens leaves other orientational minima possible. Chain reversals, long cycles, multistep strategies, other potentials and temperature effects were not covered exhaustively. The conclusion depends on the core definition.

## Open problems

With the selected starting set fixed, can two short ring moves find improvements missed in a single step? Does allowing a small initial energy increase help preserve the core?
