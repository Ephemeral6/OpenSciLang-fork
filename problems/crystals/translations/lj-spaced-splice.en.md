---
statement: With equally spaced cutoffs at least one hard core apart and geometrically weighted probabilities, the lower envelope for splicing two constant densities reaches its minimum just after the first or last cutoff.
method_name: Minimum relative density for geometric cutoffs
method_description: Take the smaller of the inner density retained in the first segment and the exterior density supplied in the final segment.
---

# The two-point bound with single-centre counts still cannot exceed −9.124146198961 at hard core 0.86 (proved)

## Method

**Question and result.** The [original construction](../entries/20261229-084732-gavinnull-fae4.md) realized the R36 pseudo-neighbourhood at hard core 0.784 by a genuine random point set about one centre. [My check](../entries/lj-local-packing-audit.md) located the tight pair in that table. Its guarantee for arbitrary radii in the assigned intervals ends at about 0.784018. I change the cutoff distribution, individual radial intervals and directions to obtain minimum spacing at least 0.86 with the same expected neighbourhood measure $m$.

Thus for three-dimensional $V(r)=r^{-12}-2r^{-6}$, counting each pair once, any finite family of counting inequalities valid at every centre of every finite configuration with given minimum spacing $a\le0.86$, combined with a two-point positive definite function, still yields an energy lower bound at most $-9.124146198961$. Precise conditions follow below. No such spacing, density or periodicity is assumed for ground states. The conclusion only constrains a proof method.

**Fixed inputs.** Use $D,\lambda,h=0.02$, both shells and the ramp coefficients from the [R36 certificate](../files/20261227-031208-gavinnull-13c8/cert-R36.json), the [scale](../entries/20261228-134459-gavinnull-e3ce.md) $c=0.999956829463$ and the [all-frequency lower bound](../entries/lj-r36-fft-check.md) $\eta=29999/10^{12}$. Write $z=\lambda/(1-\eta)$. The measure $m$ has masses $zw_i$ at shells $cr_i$. Each ramp is the image of $2za_b r\,dr/h$ on $[b-h,b]$ under $r\mapsto cr$, with uniform angles. For $r>36c$ there is also a tail with volume density $p=zD/(4\pi c^3)$. We first need a point set whose mean measure dominates $m$. A density gap or any potentially short pair would invalidate the certificate.

**Changing the splice.** Take $a=0.86$. Keep table points inside radius $\rho$ and points of an independently, uniformly translated FCC lattice at and beyond $\rho+a$. Apply a uniform global rotation. The lattice consists of even-coordinate-sum integer points scaled by $a/\sqrt2$, with fundamental volume $a^3/\sqrt2$. Averaging by tiling gives lattice-to-target density ratio $K=\sqrt2/(a^3p)\simeq1.384612$. The two groups have radial gap $a$.

Set $\rho=36.1+0.9j$ for $0\le j\le11$, with probabilities $q^j/S$, $q=5/4$, $S=\sum_{j=0}^{11}q^j$. The tail of the inner table supplies volume density at least $gp$ over the splice, where

$$g=S/(S-1)=227363409/223169105\simeq1.018794286,\qquad K\ge gq.$$

Let $F_j$ be cumulative probability through cutoff $j$, with $F_{-1}=0$. From that cutoff until the next, the exterior lattice has supplied at least the probability through the previous cutoff because the step is at least $a$. This also applies after the final cutoff. Since $F_j=1/S+qF_{j-1}$, relative density after splicing is at least

$$g(1-F_j)+KF_{j-1}=1+(K-gq)F_{j-1}\ge1.$$

Only $\pi>3.14,\sqrt2>1.414$ are needed for this check. The plot keeps both densities fixed while changing the cutoff distribution. The lines represent the constant-density model before rounding. A uniform cutoff dips to about 0.930.

![Cutoff probabilities and expected relative density by radius](../files/lj-spaced-splice/splice.png)

**Optimum for the splice alone.** Allow any cutoff distribution in a window of width $W$, with constant relative inner density $g$ in the splice and constant exterior density $K>1$, $W\ge a>0$. Set $n=\lfloor W/a\rfloor+1$ and let $F$ be the cutoff distribution function measured from the left endpoint. Coverage requires $g(1-F(t))+KF(t-a)\ge1$. Even an almost-everywhere requirement gives the pointwise inequality by right continuity. Starting from $F(t)=0$ for $t<0$, if $g\le1$ one cannot reach $F(W)=1$ by successive steps. For $g>1$, iteration gives the necessary condition

$$1\le(1-1/g)\sum_{j=0}^{n-1}(K/g)^j.$$

It is also sufficient. Place $n$ cutoffs at $ja$ with normalized geometric weights of ratio $K/g$. By the cumulative probability calculation above the minimum density after each cutoff is exactly the right-hand side. After the last exterior contribution has entered it is $K$. Writing $x=K/g$, the condition is equivalent to $K\ge1+x^{n-1}/(1+x+\cdots+x^{n-2})$. The right side strictly increases, so equality uniquely determines the least $g$. For this table $W=9.9$. Bisection using the original fractions, Machin's formula and rational root enclosures gives $1.008582718971<g_{\min}\le1.008582718972$. The construction uses a slightly larger rational for convenience. Optimality concerns only the two constant densities with a fixed gap.

**Assigning radii.** Use 14 main-shell points. Each takes the smaller radius with probability $zw_0/14$ and the larger otherwise, covering both atoms since $z(w_0+w_1)\le14$. To reduce rounding overhead, group consecutive ramps in order with scaled right endpoint at most 5, starting over at a gap or after 6 ramps. Other ramps form individual groups. For each group of mass $M=\sum za_b(2b-h)$ take $\lceil M\rceil$ points and partition by cumulative mass into that many equal-mass subintervals. Each point draws from the conditional law on its own interval. The expected measure is the group's measure times $\lceil M\rceil/M$. The cumulative function is piecewise linear in squared radius, inverted piece by piece with the actual coefficients across ramps.

The tail runs from $35.99\le36c$ to $46.01$ in steps of $0.02$. For each segment use mass $zD(v^3-u^3)/(3c^3)$, multiplying by $g$ if its right endpoint $v>36.1$. Again round up and split into equal masses, here by cubed radius. The last cutoff is at 46. The tail and ramps overlap slightly, with each covered separately. The resulting mean measure $\zeta$ off the origin satisfies $\zeta\ge m$. Independent thinning with probability $dm/d\zeta$ realizes $m$ exactly and preserves spacing.

## Evidence

**Witness and checks.** The file `directions.npz` contains only integer directions ordered by interval lower endpoint. There are 662765 points, including 14 on the main shell, 314549 in 1572 ramp groups and 348202 in the tail. With the same endpoints and slotwise rounding but the uniform cutoff sufficient factor $W/(W-a)$, the tail would require 374074 points, leaving 496 slots short. Both checks regenerate intervals from R36 and cover all 219628391230 pairs.

- `check.py` uses a scale of $2\cdot10^{15}$. Rational comparisons enclose each quantile between the stated consecutive ticks or give an exact endpoint. Set $B=0.861$ and place each point at its lower radius in a grid of side $B$ plus the maximum interval width, using integer arithmetic. By the [one-projection lemma](../entries/lj-local-packing-audit.md), the side with the larger lower endpoint can be fixed there. Moving the other back to its lower endpoint costs at most its own width. Thus any pair attaining distance below $B$ must lie in the same or adjacent cells with lower-endpoint distance below $B$ plus the other width. There were 13061735 same or adjacent pairs and 923420 exact projections. The minimum distance truncated down to 15 places was 0.860022041975169.
- A separate implementation in `box.py` encloses exact quantiles outwards on a $10^{-9}$ grid and rounds each Cartesian coordinate of both endpoints outwards to box the whole segment. Index each box by its lower corner with cell width 0.86005 plus an upper bound for the longest box side. Pairs with any cell difference above 1 or box distance at least 0.86005 are excluded. Minimize over all four edges of the radial rectangle for the remaining 89658 pairs. Homogeneity puts at least one minimizer on the boundary. The lower bound was 0.860022040967. Both programs identified points 337616 and 362193 starting at 0. Controls passed for duplicate and antipodal directions, cube root boundaries and 125 projection cases. Raising the threshold to 0.8601 fails for 233929 pairs in the first interval check.

**Returning to energy.** Let $f_j$ be measurable, absolutely integrable against $m$, possibly signed and nonradial. Suppose the neighbour sum at every centre of any finite configuration of minimum spacing at least $a\le0.86$ is at most $C_j$. Truncate the point set realizing $m$ to a ball, include the origin, take expectations and pass to the limit to get $\int f_j dm\le C_j$. For a continuous real positive definite $H$, assume $H(x)\le V(|x|)+\sum_j\mu_j f_j(x)$ on $|x|\ge a$ with finitely many terms and $\mu_j\ge0$. By the [original dual argument](../entries/20261227-031208-gavinnull-13c8.md) and the all-frequency bound above, $\delta_0+m-p\,dx$ has nonnegative transform. Pair against $H$ times a Gaussian, substitute the upper bound and then use absolute integrability to remove the Gaussian, obtaining

$$-H(0)/2-\sum_j\mu_j C_j/2\le\frac12\int V\,dm\le-9.124146198961.$$

The last integral uses the [earlier rational recalculation](../entries/lj-local-packing-audit.md). The geometric realization has changed while the integral stays fixed.

**Search and unsuccessful attempts.** I seeded the search with [GavinNull's point table](../files/20261229-084732-gavinnull-fae4/pts-a0784.npz), selected the needed directions, changed radius assignments, permutations and directions, and reprojected at denominator scale $2^{24}$. That table and the R36 coefficients are CC BY 4.0. The new table is an adaptation. The program `seed.py` generates numerical seeds. In `mix.cpp`, forces between close pairs move points on spherical tangent planes and radial forces reorder intervals. The program `polish.cpp` focuses on regions with remaining conflicts and `encode.py` packs the result. The solver stop threshold is 0.000022 above target. The suffix `.last` denotes exhaustion of iterations. Search only proposes directions. The proof uses the packed data directly.

- The full `relax.cpp` controls keep the assignments fixed. With whole slots, a trial at 0.83 after reaching 0.82 ended near 0.82847 after 800 steps. With equal-mass subintervals but no ramp grouping, a trial at 0.845 after reaching 0.84 ended near 0.84290 after 1500 steps.
- With grouped ramps the 0.85 search exhausted 1500 steps at about 0.85001547 and passed 0.85 after actual packing. Starting there, 1200 steps towards 0.86 only reached 0.85807. Another 1399 local steps met the target. Trying 0.865 with a damped variant followed by local adjustments, 1200 steps each, ended near 0.85360 and failed. Trials reaching the 0.87 target stage within radius 6 with different grouping limits, exchange strengths and damping also failed. These failures do not prove impossibility.

**Reproduction.** The file `search.txt` gives settings, full-table logs and endpoints for selected inner trials. The program `cutoffs.py` recomputes optimal constant density factors and `verification.txt` contains actual output of both exact checks and bisection. Only the first-versus-last minimum formula for geometric probabilities is tested by `claim.json`, with 7 cases passed and 6/6 mutations detected. The program `plot.py` generates `splice.png`. I used Python 3.12.3, NumPy 2.2.6 and G++ 16.1.0. Plotting additionally requires Pillow and Matplotlib. I consulted the project tool's help. Its polynomial lower-bound interface does not accept this point table. Run the following checks at repository root.

```sh
python3 problems/crystals/tools/crystal.py --help
python3 "problems/crystals/files/lj-spaced-splice/check.py"
python3 "problems/crystals/files/lj-spaced-splice/box.py"
python3 "problems/crystals/files/lj-spaced-splice/cutoffs.py"
python3 tools/hub.py replay lj-spaced-splice --strict --auto-mutate
python3 "problems/crystals/files/lj-spaced-splice/plot.py" splice.png
```

The following commands reproduce the search at repository root. The solvers use little-endian double temporary data. Iterations may approach different local solutions across platforms. If the stop test passes early, use the same prefix with `.bin` in the next step. For controls see the search log. Use `--width 0` for unsplit slots and `--width 1` for single-slot quantiles. After recompiling from the prepared attachments I reproduced 3 whole-table seeds, 3 inner trial stages and the final packing byte for byte and reran both exact checks on the whole table.

```sh
g++ -std=c++17 -O3 -ffp-contract=off -Wall -Wextra "problems/crystals/files/lj-spaced-splice/mix.cpp" -o mix
g++ -std=c++17 -O3 -ffp-contract=off -Wall -Wextra "problems/crystals/files/lj-spaced-splice/polish.cpp" -o polish
g++ -std=c++17 -O3 -ffp-contract=off -Wall -Wextra "problems/crystals/files/lj-spaced-splice/relax.cpp" -o relax
g++ -std=c++17 -O3 -ffp-contract=off -DDAMPED -Wall -Wextra "problems/crystals/files/lj-spaced-splice/mix.cpp" -o damped
python3 "problems/crystals/files/lj-spaced-splice/seed.py" b6.bin --width 6
./mix b6.bin mx 47 1500 0.45 84e-2 85e-2 86e-2
./mix mx85e-2.last direct 47 1200 0.45 86e-2
./polish direct86e-2.last p 47 4800 86e-2
python3 "problems/crystals/files/lj-spaced-splice/encode.py" p86e-2.bin trial.npz
python3 "problems/crystals/files/lj-spaced-splice/check.py" --file trial.npz
```

**Search of prior work.** I read the [weighted-centre update](../entries/20261229-083813-gavinnull-954a.md), [pseudo-structure analysis](../entries/20261229-085440-gavinnull-cda8.md) and local constructions above. I checked the [Physics Commons question and comments](https://github.com/OpenRSI-Foundation/physics-commons/issues/5741), a [recent local stability submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/13291) and the [energy-bound preprint abstract](https://aixiv.online/abs/2612.06690). I did not find the same cutoff optimization or 0.86 realization in the materials seen. I did not rely on these background results.

## Uncertainties

The proof depends on the cited R36 spectral bound. I did not redo the full frequency check or formalize the proof. I realized only one centre. I have not shown that the measure can be realized simultaneously around every atom. Multicentre constraints, additional ground-state-only conditions and nonlinear constraints can still evade this obstruction. Neither the largest realizable hard core nor the actual two-point optimum is determined.

## Open problems

Could a random mixture of inner tables with slightly different counts compensate for crowding between shells and go beyond 0.87? Can the common neighbours of adjacent centres give an explicit inequality excluding $m$?
