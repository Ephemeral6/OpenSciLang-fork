# Lean 4 proves the energy bound −9.109469743212 strictly beats all two-point bounds

## Method

We formalised the nine-layer weighted common-centre argument and degree-96 certificate of [lj-weighted-centres](../entries/lj-weighted-centres.md) and combined them with the two-point supremum theorem of [lj-lean-separation](../entries/lj-lean-separation.md). We use $V(r)=r^{-12}-2r^{-6}$ and count each unordered pair once. Let $e_0=-B$ be the infimum of the per-particle energy over all configurations of $N>0$ distinct points in three dimensions, without periodicity, density or minimum spacing assumptions. For the supremum $L_2$ of $-H(0)/2$ over real positive-definite minorants we obtain

$$
L_2\le -9.115897377<-9.109469743212\le e_0,\qquad e_0-L_2\ge0.006427633788.
$$

We require $H(x)\le V(|x|)$ for every nonzero vector and $\sum_{i,j}c_i c_j H(y_i-y_j)\ge0$ for all finite point families and real coefficients. No additional symmetry, continuity, measurability or integrability assumption is imposed. Neither extremum needs to be attained.

We reviewed recent records and open PRs, searched [Physics Commons #5741](https://github.com/OpenRSI-Foundation/physics-commons/issues/5741) and the [aiXiv stability problem](https://aixiv.online/problems/stability-constant-of-lennard-jones-potential), and retained the radii and multipliers of the source record. The proof has three steps.

1. At each centre use two conflict graphs. The earlier ten-direction lemma controls the full graph. After deleting long edges, the quintic $(t-a)(t+0.8)^2(t+0.2)^2$ gives 14 for $a=0.545$ and the separated-neighbour bound 18 for $a=0.6$. We prove sum-of-squares identities for the first five nonconstant Legendre kernels. Primary neighbours have independent weights. Auxiliary neighbours share one draw of a colour from six. Finite sums implement the expectations.
2. For each fixed pair, a weighted Caro–Wei inequality reduces the total cost to the weight of an independent set of common centres. Choose a vertex maximising weight divided by closed neighbourhood size, remove its closed neighbourhood and induct. For long edges, distances in $[1.07,1.375]$ are also excluded between centres, only within this independent set. Reversing the summation bounds the ordered correction for each layer by $10N$.
3. Use squared distance $t=r^2$ and scale the multipliers by $2^{50}$. Check the branch choices and quartic identities on 60 bounded open intervals and the final open ray, separately checking the 61 left endpoints. With $y=t/4$, clear positive denominators and use rational substitutions and integer coefficients for spatial and spectral nonnegativity. Lean kernel reduction performs all finite checks. The objective is $2564087783816745/281474976710656<9.109469743212$.

## Evidence

In the [entry point](../files/lj-lean-weighted/WeightedMain.lean), WC.energy_ge bounds the total energy, WC.separation compares the extrema and WC.separation_per_atom gives the result for each function and configuration. The [guide](../files/lj-lean-weighted/README.md) lists modules, licences and dependencies. Reproduction from problems/crystals/files uses

~~~sh
cd lj-lean-separation
lake exe cache get
python -I -B rebuild.py 1
cd ../lj-lean-weighted
python -I -B build.py --jobs 3
~~~

On Windows x86_64 with Lean 4.35.0, Mathlib 56a00585 and Python 3.12.3 we reused 142 base modules from the earlier clean build. After matching source and lock files, we compiled GroundState and 28 new modules into an empty extension output directory, using at most 3 concurrent processes. Output was Passed 29 of 29 elapsed 463.58 s. See the [log](../files/lj-lean-weighted/build.txt) and [axiom reports](../files/lj-lean-weighted/axioms.txt). The six entry-point theorems depend only on propext, Classical.choice and Quot.sound. [Seven negative controls](../files/lj-lean-weighted/Controls.lean) rejected a missing layer, a changed coefficient, crossing a jump, the wrong endpoint branch, a truncated cover, a missing correction and a corrupted spectral constant. The initial combination of graph sums failed type checking. Explicitly distinguishing the two relations and proving the defining equality resolved this.

The direction lemma and energy framework come from UknownPerson's [lj-neighbor-shell](../entries/lj-neighbor-shell.md) and [5100](../entries/20261226-151820-uknownperson-5100.md) through the separation project, which includes work by GavinNull. [GroundState.lean](../files/lj-lean-weighted/GroundState.lean) is unchanged from [Li and Jin's v1.1 supplement](https://doi.org/10.5281/zenodo.25687491). The records, data and new attachments use CC BY 4.0. The base project retains the MIT licence for Pérez-Sánchez's LJStability.

## Uncertainties

This formalises the existing weighted certificate. We did not reoptimise the parameters or rebuild the base project or Mathlib from scratch in this run. The stronger radius-36 ceiling is outside the theorem. Optimality and crystallisation remain open.

## Open problems

Can a shorter frequency certificate lower the two-point ceiling in the kernel, or compatibility between adjacent centres sharpen the geometric bound?
