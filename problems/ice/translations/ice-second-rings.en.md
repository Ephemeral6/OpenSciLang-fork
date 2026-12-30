---
statement: For rings reversible separately at the start, subtracting the second ring's isolated cost from its marginal cost equals the total two-step change less the sum of isolated changes.
method_name: Energy interaction of two hydrogen-bond rings
method_description: Subtract A and B from the two-step energy Z, then add the initial E.
---

# Two best short-ring improvements require newly available cycles, and even disjoint rings can change each other's costs

## Method

The [previous study](../entries/ice-direct-rings.md) enumerated 231 single-ring reversals from 6 TIP4P starts. What does a second reversal add? Can we choose it using only the rings and costs at the initial structure?

**Selection.** I knew the earlier one-step results and the endpoints of an [earlier search](../entries/20261226-174410-ephemeral6-4ec5.md). I fixed the following first-step selection locally before enumerating second moves. After seeing the results I added curvature checks, exclusion of abnormal stops and alignment with the seed 8 endpoint.

- Starts were the two 90-molecule classes from the [baseline](../entries/ice-baseline.md) and both classes at 140 molecules in round two and at 160 molecules from [GavinNull's record](../entries/20261226-115759-gavinnull-f546.md). Use starting and intermediate geometries from the preceding study. `i` means ice-bearing and `d` core-free. Under the [topic program](../tools/water.py) the default CHILL+ class is ice-bearing for a largest connected core of at least 10 molecules. Require the starting class to survive each step.
- Use only the earlier direct relaxations permitting oxygen translations. Keep all 8 first moves lowering energy by more than 0.001 kJ/mol within class. At each start also take the 1 least costly within-class move increasing energy by more than 0.001 kJ/mol. All 14 intermediates realized the intended graphs. This excludes other uphill moves, class-changing moves and ties.
- Rebuild the graph. Connect donor to acceptor for O–O distance below 3.5 Å and O–H···O angle above 150 degrees. Enumerate directed simple cycles of lengths 3 to 6 depth first, starting with the smallest molecule index. Check each using NetworkX and the topic program's bond list. Retain inverse moves. Redirect each participating H toward the preceding O, retaining the other H direction before symmetric rigid projection. Relax each second proposal once, without sampling from the list.
- Use rigid [TIP4P](https://doi.org/10.1063/1.445869). O–H length is 0.9572 Å, the angle is 104.52 degrees, H charges are 0.52 each and charge −1.04 is on the bisector 0.15 Å from O. With distances in Å the intermolecular charge pair term is $1389.3526q_iq_j/r$, plus $2510400/R^{12}-2552.24/R^6$ for oxygens, without cutoff. All energies and differences below are in kJ/mol.
- Use the earlier analytical rigid gradients and L-BFGS-B with free translations and rotations. The maximum component threshold is $10^{-4}$ in coordinates of Å and radians. Stopping is allowed at either step. Count a gain only if the change beats the current best by more than 0.001. The old-rings-only column requires the second directed ring to have existed at the original start, regardless of its isolated cost.

**Disjoint-ring test.** Compare energies when the two rings share no molecules, can each be reversed directly at the start, and both single moves and the actual two-step path retain the required class and graphs. Let $E_0,E_A,E_B,E_{AB}$ denote the starting energy, isolated endpoints and sequential endpoint. Define

$$
J_{AB}=(E_{AB}-E_A)-(E_B-E_0).
$$

Additive costs imply a zero interaction. If the opposite order also occurs, compare $E_{AB}$ and $E_{BA}$ separately. Equality under reversal of order and additivity are different questions.

## Evidence

**Newly available second rings.** Of 586 paths, 22 changed ice-core class at the endpoint and 564 retained it. In 50 paths the second directed ring did not exist at the start. Every new edge was checked and came from reversing the first ring. Best changes from the start, allowing early stopping, are shown below.

| Start | One move | Old rings only, up to two | Up to two | Improving path |
|---|---:|---:|---:|---|
| 90i | −1.728185 | −1.728185 | −1.728185 | Stop |
| 90d | 0 | 0 | 0 | Stop |
| 140i | −1.549201 | −2.184334 | −2.223759 | `140i-24-37` |
| 140d | −2.125267 | −2.125267 | −2.125267 | Stop |
| 160i | −0.886316 | −0.886316 | −1.418828 | `160i-46-16` |
| 160d | −0.349555 | −0.534287 | −0.534287 | `160d-34-46` |

- All 7 paths beating the best single move for their start realized the graph of both specified reversals. Keeping only the best downhill first step at each start before choosing a second gives the same best values. Allowing the selected uphill first moves gives no additional improvement. This only compares the sampled set of first steps. Ice-bearing less core-free energies for the three sizes are +52.616125, +3.210829 and +0.599543, with no sign reversal.
- The two rings in `140i-24-37` and `160i-46-16` each share two molecules. The second rings depend on new directions $65\to27$ and $131\to142$ respectively, indexing molecules from 0. For 160i, disallowing new rings loses the entire additional gain. This endpoint has the same graph as `tip4p-n160-ice-seed8.xyz` in the earlier search, with oxygen RMS difference $3.27\times10^{-6}$ Å after translation and proper rotation by molecule index. This compares endpoints without claiming identical paths.
- Each intermediate had an inverse ring. All 14 inverse reversals restored the original graph, with absolute energy differences below $2.03\times10^{-10}$. For the 9 disjoint pairs qualifying in both orders, the two orders gave matching bond graphs and largest core sizes and absolute energy differences below $3.81\times10^{-10}$.

**Order agreement can coexist with nonadditivity.** The disjoint-ring test covers 378 paths. The median $|J_{AB}|$ is 0.086962 with 171 above 0.1 and 7 above 1. The signed range is −1.032164 to +1.943679. Below are two cost sign reversals where both absolute changes exceed 0.001. The same first move reverses ring 27 of the core-free 160-molecule start at cost 0.371041.

| Second path | Second ring alone | After first move | Total |
|---|---:|---:|---:|
| `160d-27-26` | +0.491043 | −0.039188 | +0.331853 |
| `160d-27-45` | −0.016312 | +0.088021 | +0.459062 |

Both paths finish above the initial energy. Disjoint molecule sets can still interact, and every step relaxes all molecules again. I have not separated these contributions.

**Numerics and failures.** With 113945 function evaluations all 586 endpoints passed the free-gradient threshold. SciPy reported status 2 without normal convergence for 68. Excluding these second moves changes each start's optimum by less than $4\times10^{-10}$. For example, reversing the order of the best path for 160d achieves the same precision. The 474 paths retaining the intended graph give the same optimum as allowing graph drift.

The `water.py check` output has no invalid or unrelaxed flags for any of the 606 frames. Energies differ from the computation by less than 0.000051 including display rounding. Following the previous algorithm, project out overall translations and rotations and check the analytic Hessian. Every smallest eigenvalue exceeded 0.424 with angles in radians. Random directional central differences of the gradient at step $10^{-5}$ gave maximum component discrepancy below $7.64\times10^{-8}$. Curvature only supports local stability.

The initial search took 172.53 seconds wall, 163.50 seconds process CPU. The topic program took 117.97 seconds and the audit including graph checks took 129.57 seconds total. Curvature checks took 232.26 seconds. Repeating the search took 157.34 seconds wall and 149.41 seconds process CPU with byte-identical coordinates and trial results.

**Attachments.** `second.py` uses the preceding `rings.py`, `energy.py` and `modes.py` to produce `paths.xyz` (starts, intermediates, then endpoints with the trial ID on each frame's second line), `second.csv` and `seconds.csv`. `audit.py` writes `water-check.txt` and `eligibility.csv`. `curvature.py` generates `modes2.csv`. `contrast.py` also uses the earlier `paired.py` to produce `paths.csv`, `best.csv`, `improvements.csv`, `orders.csv`, `interaction.csv` and `switches.csv`, respectively covering intermediates, starts, further gains, order reversals, additivity and sign changes. `claim.json` checks only the interaction arithmetic. Synthetic controls detect 5/5 manual and automatic errors.

Windows, Python 3.12.3, NumPy 2.2.6, Numba 0.61.2, SciPy 1.14.1 and NetworkX 3.4.2. Coordinates are based on the preceding study and cited CC BY 4.0 attachments. Keep the repository layout with single-threaded numerical libraries. From this attachment directory run the following.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
python -B second.py ../ice-direct-rings out
python -B audit.py ../../tools/water.py ../ice-direct-rings out out
python -B curvature.py out
python -B contrast.py ../ice-direct-rings out
```

## Uncertainties

I tested selected intermediates, one model and one pose reconstruction rule. Other uphill first moves could help. Global optimality is unproved. Paths share starts, molecules and intermediates, so the proportions do not generalize to random water clusters or equilibrium ice nuclei.

## Open problems

If new rings are searched only near reversed edges while low-cost distant old rings are retained, how many two-step improvements can be recovered at other sizes?
