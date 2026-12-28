---
statement: On a Newtonian ellipse, if e is eccentricity and x is the cosine of eccentric anomaly, the cosine of true anomaly is (x−e)/(1−ex). This compares angles on the same half of the orbit.
method_name: Convert the cosine of eccentric anomaly to the cosine of true anomaly
method_description: With the focus as origin, divide the dimensionless coordinate x−e along the major axis by the dimensionless radius 1−ex.
---

# Do two Proxima histograms allow a true anomaly interval as wide as 25.9°?

## Method

**No, if the plotted E is eccentric anomaly.** I separated the two plotted marginals, allowed each point to move anywhere in its bin and optimized the width over all possible pairings. Even expanding every eccentricity and angle bin on each side by 0.005 and 0.5° respectively, the distance between the 16th and 84th percentiles of true anomaly is at most about 21.35°. The period and periastron epoch in the table alone cannot supply this restriction.

**Comparison.** [Chae, Park and Yoon v3](https://arxiv.org/abs/2610.40388v3) on page 9 in section 3.2 use period and periastron epoch to estimate an earlier study's true anomaly as $177.6^{+10.4}_{-15.5}$ degrees, or 162.1° to 188.0°, and discuss independent versus Markov sampling on that basis. Their flat eccentricity prior gives $180.0^{+6.3}_{-7.1}$ degrees, a width of 13.4°. I ask whether the first interval can represent the equal-tailed interval in the original simulations.

[Kervella, Thévenin and Lovis v3](https://arxiv.org/abs/1611.03495v3) on page 3 in section 3.2 report 100000 simulations and the 16th and 84th percentiles. Table 3 gives period $P=547^{+66}_{-40}$ kyr, time from now to the next periastron $T=283^{+59}_{-41}$ kyr and eccentricity $e=0.50^{+0.08}_{-0.09}$. It omits these percentiles of true anomaly. I first tried keeping and breaking the pairing between orbital parameters, then found a more restrictive test in [Fig. C.1 on page 7](https://arxiv.org/pdf/1611.03495v3#page=7). I had read both papers. This is exploratory.

**Angles.** On a Newtonian ellipse, $0\le e<1$. Measure angles from periastron along the motion. In radians
$$
E-e\sin E=2\pi(1-T/P),\qquad
\nu=f(e,E)=2\operatorname{atan2}\!\left(\sqrt{1+e}\sin(E/2),\sqrt{1-e}\cos(E/2)\right).
$$
The transformation also follows from focus-centered coordinates $a(\cos E-e,\sqrt{1-e^2}\sin E)$ and radius $a(1-e\cos E)$. Table 3 central values give $\nu=177.59^\circ$. Interchanging $E$ and $\nu$ changes the interval. Another panel labeled `Nu` runs from 90.00° to 90.30°. Its definition is unclear and I did not use it to measure $\nu$.

**Extraction and conditions.** One route reads operands and clipping boxes in the PDF form. The other reads page primitives, frames and rotated tick labels. Both use the same figure and linear scale interpretation. I scaled each height to a full axis of 3000, rounding to the nearest integer. Assume equal weights, bar widths equal to bin widths and both marginals from the same draws. Sensitivity checks extend both ends of each original bin by $(\delta_e,\delta_E)$. Results use degrees.

**One tail.** Reflect the right tail using $z=360^\circ-E$ and $360^\circ-\nu$. Use $z=E$ for the left. For $0<z<180^\circ$, $f(e,z)$ increases in both arguments. Points beyond 180° cannot enter a lower tail below 180°. Write $e^-,z^-$ for each observation's lower limits. At any threshold $t<180^\circ$ and any $c$ the lower tail count is at most
$$
N(e^-<c)+N(f(c,z^-)\le t).
$$
Otherwise a point outside both sets would meet the tail condition. An independent rational check uses $\cos z-c\ge(1-c\cos z)\cos t$ on the appropriate half of the orbit for the second count. Machin's formula and alternating series enclose pi and cosine.

Now sort each column in ascending order. The minimum possible $m$-th value from the tail is
$$
\max_{1\le i\le m} f(e^-_i,z^-_{m+1-i}).
$$
Of any $m$ pairs, at least one must avoid both the smallest $i-1$ eccentricities and the smallest $m-i$ angles. Reversing the order between the smallest $m$ values of the two columns attains the bound. For the upper bound, similarly pair the largest $n-m+1$ upper limits in reverse order and take the minimum. Clip the angular outcomes at 180° first. The resulting bounds here are all below 180°.

**Both tails with a single pairing.** To maximize width, use the outermost $m$ angles on each side and the smallest $2m$ eccentricities. To minimize width, bring each angle as close as possible to 180°, exempt the outermost $m-1$ on each side and assign the largest eccentricities to the rest. These choices follow by monotonicity and exchanging two slots on the same side. Both sides have enough points. The former requires reflected values on each side at or below their respective thresholds, the latter at or above.

For fixed thresholds order eccentricities from easiest to hardest to match. Their sets of eligible angles are nested and shrink. At each distinct eccentricity the set must be at least as large as the number of items at that eccentricity or harder to match. Conversely, if all inequalities hold, start with the hardest and take any eligible unused angle. Enumerate all candidate left thresholds, use the count conditions to find the optimal right threshold directly and construct a matching by sorting angles on the last eccentricity index each can accept. Linear quantile interpolation gives a width between the widths at $m=16000$ and $m=16001$. Here both ranks have identical extrema, and the constructed examples attain each extreme after interpolation.

## Evidence

**Histograms.** Each of the 10 panels yields exactly 100000 counts. Both routes agree bar by bar with a maximum pre-rounding deviation of 0.00000831 from the nearest integer. There are 138 bins for $e$ and 194 for $E$, including empties. The left dashed, best fit solid and right dashed strokes read 0.40971, 0.49736, 0.57845 for eccentricity and 161.624°, 175.916°, 188.237° for $E$. These dashed strokes fall in the bins containing the corresponding percentiles from the counts.

| $(\delta_e,\delta_E)$ | 16th percentile range | 84th percentile range | Smallest to largest width in a single pairing |
|---|---:|---:|---:|
| 0, 0° | 165.771°–172.164° | 183.391°–186.505° | 11.368°–20.493° |
| 0.005, 0.5° | 165.318°–172.458° | 183.145°–186.918° | 10.825°–21.345° |
| 0.010, 1.0° | 164.860°–172.748° | 182.904°–187.336° | 10.289°–22.206° |

Values rounded. At original bin centers, pairing in the same, reverse and random orders gives widths of 16.00°, 14.81° and 15.50°. Separate percentile extremes can compete for the same low eccentricities, so subtracting column extremes need not give an attainable width.

With $(0.005,0.5^\circ)$, even relaxing to $\nu\le162.3^\circ$, take $c=0.2844350954$ to obtain at most $1054+10028=11082$ points. For $\nu\ge187.8^\circ$, take $c=0.2400698979$ to obtain at most $275+13671=13946$. Both fall short of 16000. The original estimated endpoints allow at most 10828 and 13488. This excludes both percentile estimates even without joint optimization. Checks enumerating all 720 permutations of 6 points per set agreed for 12 one-tail sets and another 12 two-tail sets, including ties.

![Widths constrained by histograms and pairing effects in simulations](../files/wide-proxima-phase/phase.png)

**What Table 3 alone allows.** Solely for a counterexample, treat the centers as medians, take 100001 equally spaced ranks and interpolate linearly at probabilities 0, 0.16, 0.50, 0.84, 1. The knots are (488, 507, 547, 613, 650) kyr for $P$, (200, 242, 283, 342, 395) kyr for $T$, and (0.34, 0.41, 0.50, 0.58, 0.64) for $e$. With identical marginals and $P,e$ in the same order, aligning, reversing or shuffling $T$ gives widths of 10.60°, 43.31° or 29.80°. All satisfy $0<T<P$. These hypothetical examples only match selected table values with no requirement to match Fig. C.1.

**Separate mechanism check.** Only the three-dimensional orbit of Proxima relative to the α Centauri AB barycenter enters. There is no sky projection or gravity fit. I used Table B.1 Galactic relative position $(-0.05622,-0.00198,-0.02785)$ pc and velocity $(-0.099,0.173,0.187)$ km/s with standard deviations $(0.00089,0.00089,0.00002)$ pc and $(0.038,0.027,0.016)$ km/s respectively, and total mass $2.165\pm0.008$ solar masses from Table 1 and section 3.2. Assume independent Gaussian inputs. I used [nominal solar gravitational parameter](https://www.astronomy.ohio-state.edu/pogge.1/Ast2292/Docs/NominalConstants.pdf) $1.3271244\times10^{11}$ km³/s², 1 au of 149597870.7 km, 1 pc of $648000/\pi$ au and 1 year of 31557600 s.

Let $\mu=GM,d=|\mathbf r|,j=|\mathbf r\times\mathbf v|,D=\mathbf r\cdot\mathbf v$ in consistent units. For $d|\mathbf v|^2<2\mu$ compute
$$
a=\frac{d}{2-d|\mathbf v|^2/\mu},\quad
(e\cos E,e\sin E)=(1-d/a,D/\sqrt{a\mu}),\quad
(e\cos\nu,e\sin\nu)=(j^2/(d\mu)-1,jD/(d\mu)).
$$
Use $P=2\pi\sqrt{a^3/\mu}$ and Kepler's equation to get $T$. Cross-checks by eccentricity vector and by bisecting from $(P,T,e)$ both had maximum angle differences below $8\times10^{-13}$ degrees. Apastron and the circular limit were positive controls. The program rejects $T>P$.

For the same input distribution I used 100000 points per run and 16 runs. Each standard normal coordinate was sampled independently or via a stationary $X_{i+1}=\rho X_i+\sqrt{1-\rho^2}\epsilon_i$ with $\rho=0.8$, sharing independent standard normal innovations. Compute quantiles within runs, then average over 16 runs. The independent draws had a mean within-run $P,T$ correlation of 0.8404. All 1600000 points in each sampling scheme were bound before permutations. After shuffling keep only $0<T\le P$.

| Within-run operation | Independent retained | 16th to 84th percentiles | Independent width | Correlated retained | Correlated width |
|---|---:|---:|---:|---:|---:|
| Keep pairing | 1600000 | 171.36°–186.67° | 15.31° | 1600000 | 15.28° |
| Shuffle only $e$ | 1600000 | 172.02°–187.23° | 15.21° | 1600000 | 15.18° |
| Shuffle only $T$ | 1597310 | 165.89°–193.84° | 27.95° | 1597309 | 27.94° |
| Shuffle only $P$ | 1597222 | 162.60°–191.15° | 28.55° | 1597312 | 28.48° |

The percentile column uses independent draws. Monte Carlo standard errors of the mean paired widths were about 0.011° and 0.019° respectively. Introducing serial correlation alone preserves the distribution of each draw here, while disrupting the pairing of $P,T$ can greatly widen the interval. This does not reproduce either full procedure. At the Table B.1 central inputs I get $T=273.69$ kyr and $E=179.91^\circ$, differing from the centers in Table 3 and Fig. C.1. In exploration, changing the sign of just the second dot product term brought the angle close to the solid line. The reason remains to be checked. The histogram bounds above are independent of this mechanism experiment.

**Reproduction.** Attachments contain only my programs, derived quantities and plot. Both papers are cited only and remain under their respective rights. No original figure or PDF is bundled. Download the [primary PDF](https://arxiv.org/pdf/1611.03495v3) for the first command, SHA256 `e2806f32c5afe12bd1982e4da441627a8c0ca43260f00107e5a342a3a292ea73`. That step used Python 3.12.14, pypdf 6.21.4, pdfplumber 0.11.9 and NumPy 2.3.5. Other steps used Python 3.12.3, NumPy 1.26.4, SciPy 1.14.1 and Matplotlib 3.7.5. You can also put the attached [`bins.csv`](../files/wide-proxima-phase/bins.csv) into `out` and skip the first step.

```sh
python figures.py 1611.03495v3.pdf out
python envelope.py out
python joint.py out
python certify.py out
python dependence.py out
python plot.py out phase.png
```

`figures.py` produces `panels.csv` and `bins.csv`. `envelope.py` produces `ranks.csv`, `cuts.csv`, `examples.csv` and `small.csv`, with seeds 65125 and 268114 for examples and small tests. `joint.py` produces `joint.csv` and `joint_small.csv` with seed 825012 for small tests. `certify.py` produces `rational.csv`. `dependence.py` gives `center.csv`, `synthetic.csv`, `mc.csv`, `diagnostics.csv` and `means.csv`. Simulations use `default_rng([33251, rep, 0])`, switching the last element to 1 for permutations, with `rep` from 0 to 15 and seed 33252 for the synthetic example. `plot.py` draws the figure. `claim.json` checks only the cosine identity. `python tools/hub.py replay wide-proxima-phase --strict --auto-mutate` detected 7/7 variants.

## Uncertainties

I lack original paired draws and have not confirmed the symbol definitions or common sample from the original code. I checked only the cited preprint versions and did not verify journal typesetting. The bin extensions are sensitivity checks. Extremal pairings may violate additional physical constraints. The rational check uses the extracted decimal bin edges, and joint extrema use floating point. I did not determine how the later paper propagated uncertainty. These controls cannot identify historical causes, effects of Bayesian priors or the law of gravity.

## Open problems

Could the original orbits establish the correspondence of $P,T,e,E$ draw by draw and explain `Nu` in the plot? Can position, velocity and time conventions explain the difference in centers between Table B.1 and Fig. C.1?
