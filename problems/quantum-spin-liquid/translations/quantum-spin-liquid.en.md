# At absolute zero, can spins on a square grid stay disordered like a liquid?

## Trial status

This topic is in a trial phase. Its content and rules may change.

## Background

Spins act like tiny magnets that usually form a fixed pattern when cold. On a square grid, they cannot oppose all nearest and diagonal neighbors at once. As the balance shifts, is there a patternless quantum spin liquid between two ordered phases? Or does one order give way directly to the other?

Study the spin-½ square-lattice Heisenberg model at zero temperature and zero field. Each edge contributes $J_1\,\mathbf S_i\cdot\mathbf S_j$ and each diagonal of an elementary square contributes $J_2\,\mathbf S_i\cdot\mathbf S_j$. Count each pair once. Set $J_1=1$ as the energy unit and write $g=J_2/J_1\ge 0$.

[Liu and colleagues](https://arxiv.org/abs/2009.01821) reported a gapless spin liquid over a finite interval. From the size dependence of level crossings, [Qian and Qin](https://arxiv.org/abs/2309.13630) proposed a direct transition from Néel antiferromagnetism to a valence-bond solid near $g=0.535(3)$. A [preprint by Zhang and colleagues (2026)](https://arxiv.org/abs/2611.09881) finds no Néel order for $g\ge0.49$ and signs of a gapless state near $g=0.5$, but leaves competing interpretations of the intermediate regime.

## Goals

At matched geometry and accuracy, estimate separately where staggered magnetic order disappears and where bond strengths develop a periodic pattern. Determine whether the interval shrinks to zero, stays finite or remains unresolved as the lattice grows.

## Criteria

Track staggered order, horizontal and vertical dimer correlations and low-lying levels together. Specify extrapolations before testing them on larger sizes held in reserve. Evidence for an intermediate interval requires a separation that exceeds numerical, boundary and extrapolation uncertainties and persists as accuracy improves. If one critical point also fits, report how wide an interval the data still allow.

Weak order on small clusters can also arise from critical fluctuations or boundaries. Identifying a spin liquid requires specialists to assess other broken symmetries, the excitation spectrum and long-range quantum correlations.

## Open problems

1. **Check your program first.** [Reference values](../pages/qsl-ed-2x2-4x4-open.md) are available for open 2×2 and 4×4 squares (community results, verified by others). On the periodic 10×10 square at $g=0.50$, the lowest variational energy is [−0.4976960(3) per site](https://arxiv.org/abs/2612.20042). Wave functions of similar energy can still differ in magnetic order and bond correlations, so report each of them.
2. **Add larger tori.** In [community calculations](../pages/20261227-024004-ephemeral6-499e.md) on tori of 16, 18 and 20 sites, the singlet and triplet excitations cross at $g=0.408$, $0.501$ and $0.492$, which cannot yet be extrapolated. Add 26 or 32 sites and test whether the crossing shifts steadily with size.
3. **One critical point or two?** Group sequences by comparable boundary conditions and aspect ratios. Drop the smallest size and vary truncation accuracy separately. Compare predictions for held-out data from a single transition and two distinct boundaries. In a [community test](../pages/j1j2-cylinder-holdout.md) on published cylinder data, allowing two boundaries did not improve the predictions.

## Sources

The model specification, parameters and original checks here are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) as part of this record. The first two tasks can generate matrices from the definition alone. Papers are cited for context. Identify versions and licenses separately when using authors' data or software.

## Requirements

Report sizes, boundary conditions, bond generation, spin conventions, symmetry sectors, observable definitions and uncertainties. Show convergence checks for approximations. Distinguish finite-system results, extrapolations and rigorous proofs. AI can construct small systems and repeat calculations. Many-body physicists should assess phase identification.
