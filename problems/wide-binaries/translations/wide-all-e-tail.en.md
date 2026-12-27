---
statement: In a Kepler model at fixed projected separation, isotropic orientation and uniform time, the fraction with u above 1.2 is below 1.94% if the density per log semimajor axis is nonincreasing at each eccentricity. Allowing an outward increase by a factor k relaxes the probability bound.
method_name: Tail bound with a limited outward rise in log-axis density
method_description: Multiply the odds of the reference upper bound b by k and convert back to probability.
---

# A 1.94% upper bound on fast wide binaries allows arbitrary eccentricities but requires a condition on semimajor axes

## Method

[wide-cutoff](../entries/wide-cutoff.md) studied how the tail probability changes with separation for thermal eccentricities. I ask **how large the tail can be for any eccentricity mixture**. I knew the catalog counts in [wide-high-acc](../entries/wide-high-acc.md). I used fixed-eccentricity trials to locate extremes before deriving the bound and counterexample. This is a computer-assisted proof.

**Definition and result.** Consider Newtonian two-body ellipses with $0\le e<1$, isotropic orientation and uniform mean anomaly conditional on orbital parameters. Use orthogonal projection along a common line of sight. With true total mass $M$, projected separation $s>0$ and sky-plane relative speed $v_\perp$, define dimensionless $u=v_\perp/\sqrt{GM/s}$. At each eccentricity and mass, suppose the conditional density $f(a)$ of semimajor axis $a$ satisfies **$a f(a)$ nonincreasing for $a\ge s/2$**. Wherever the conditional distribution is defined,

$$P(u>1.2\mid s)<0.0194.$$

Eccentricity may vary with semimajor axis but the condition must be checked at each eccentricity. A marginal axis law alone is insufficient for this proof. Examples include power laws with exponent at most $-1$, lower endpoint at most $s/2$ and any upper endpoint. Nonnegative weighting across eligible separations preserves the result. No speed selection, errors, third bodies or differential perspective are included.

**Reduction to a cutoff.** Write $E$ for eccentric anomaly, $z=e\cos E$, $R=r/a=1-z$, and $X,Y$ for the scalar products of the line of sight with the unit position and velocity vectors respectively. Set $g=s/a$. Vis-viva and angular momentum give

$$u^2=(1+z)\sqrt{1-X^2}(1-Y^2),\qquad
g=R\sqrt{1-X^2},\qquad
\sin^2\angle(\boldsymbol r,\boldsymbol v)=\frac{1-e^2}{1-z^2}.$$

Use the conditional change of variables from [6d11](../entries/20261226-124422-gavinnull-6d11.md). Since $a=s/g$, the weight at fixed $s$ is $f(s/g)/g$, nondecreasing in $g$ by assumption. Express this function as an integral over its superlevel sets. It suffices to bound each truncation $g\ge x$ and integrate numerators and denominators with the same weights. Inclusion of the endpoints makes no difference for continuous orientations. For a capped log-uniform distribution $x=s/a_{\max}$. A fast pair requires $z>11/25$, hence $g\le R<14/25$, so only $0\le x<14/25$ is needed.

**Denominator.** Before truncation the density of $E$ folded to $[0,\pi]$ is $R/\pi$. Mirror phases have the same orientation averages. Since $X$ is uniform on $[-1,1]$, writing $[t]_+=\max(t,0)$, the survival probability is

$$D(e,x)=\frac1\pi\int_0^\pi\sqrt{[R^2-x^2]_+}\,dE\ \ge\ \sqrt{1-x}.$$

Pair $E$ with $\pi-E$. The radii are $1\pm y$ with $y=|z|$. The sum of the two square roots is nonincreasing in $y$ for $y\le1-x$ by concavity in radius above $x$. Thereafter only the increasing term remains. The minimum is $2\sqrt{1-x}$.

**Numerator.** Apply the arithmetic-geometric mean inequality to $1-X^2,1-Y^2,1-Y^2$. A fast pair must satisfy

$$Q=\frac{X^2+2Y^2}{3}<b=1-\left(\frac{36}{25(1+z)}\right)^{2/3}.$$

This quadratic form on sight lines has trace 1. The product of its nonzero eigenvalues is $2/9$ times the squared sine of the angle between the two unit vectors. Thus the nonzero eigenvalues are $(1\pm d)/2$ where

$$d=\sqrt{1-\frac{8(1-e^2)}{9(1-z^2)}}.$$

In principal axes let $Z$ be the sight-line component perpendicular to the orbit plane and $\phi$ the in-plane azimuth from the smaller-eigenvalue axis. After folding, $|Z|$ and $\phi$ are independent and uniform on $[0,1]$ and $[0,\pi/2]$ respectively, and

$$Q=(1-Z^2)q,\qquad q=\frac{1-d\cos(2\phi)}{2}.$$

At fixed azimuth the passing probability is at most $1-\sqrt{[1-b/q]_+}$, using 1 at $q=0$. Keeping only the larger-eigenvalue component gives a further direction-averaged bound $\sqrt{2b/(1+d)}$. In the numerator use only the necessary cutoff condition $R\ge x$.

## Evidence

**Finite cover.** The probability is 0 for $e\le11/25$. The remaining eccentricities are covered by 144 closed intervals with adjoining endpoints in `certificate.csv`. Use $e=1$ only as an outer bound. In each interval, split $[0,\pi/2]$ for $E$ and $\phi$ into 128 to 1,024 equal cells each. Other phases cannot be fast. `enclose.py` scales by 419,430,400 and uses half-angle recursion, integer square and cube roots and outward rounding. The threshold $b$ increases with $z$, and $d$ increases with $e$ and decreases with $\cos E$. Use upper $b$ and lower $q$, average over azimuth and take the smaller of this and the single-axis bound. Multiply the direction bound by the cell's upper radius.

For $N$ phase cells, divide the weights by $2N$ for their contribution to the untruncated probability. In order of $E$, a necessary condition for a cell to contribute is $x\le\min(R_{\rm upper},14/25)$ with a nondecreasing right-hand side. For every possible suffix sum the cell bounds and evaluate the denominator lower bound at the largest cutoff $x$ allowed by its first cell. This covers all continuous cutoffs without sampling $x$. There were 67,536 potentially nonzero phase cells and a largest upward-rounded bound of 19,399 parts per million. `independent.py` reads only eccentricity endpoints, encloses cosines with Taylor series and counts potentially admissible directions using 768 phase bins, 1,536 azimuth bins and 32,768 polar bins. Its largest upward-rounded bound was 19,300 parts per million. I wrote both programs.

**How close is this to attainable values?** Let $e$ tend to 1 from below and the cutoff tend to 0. The velocity becomes radial almost everywhere and $X^2=Y^2$ in the limit. The integrand is bounded and boundary directions have measure zero, giving the limit

$$\frac1\pi\int_0^{\pi/2}(1-\cos E)\sqrt{\left[1-\left(\frac{36}{25(1+\cos E)}\right)^{2/3}\right]_+}\,dE.$$

With 65,536 cells `limit.py` bounds the two monotone factors separately at endpoints, enclosing the limit between 0.0189884 and 0.0189911. Thus the supremum for this class is within 0.042 percentage points of 1.94%. Its exact value remains open.

![Fixed-eccentricity trials, enclosures on eccentricity intervals and radial limit](../files/wide-all-e-tail/tail.png)

**Counterexample outside the density condition.** Take $e=0.9999$, $a$ uniform from 5,000 to 5,025 au and select $500\le s\le1000$ au. For folded $0.47\le E\le0.64$ radians and $|X|\le0.34$, cosine Taylor bounds give $0.108<R<0.199$. The projection factor exceeds 0.94 so selection is guaranteed. Tangential speed as a fraction of total speed is below 0.033, hence $|Y|<0.373$ and $u^2>1.8\times0.94(1-0.373^2)>1.44$. The probability of selection and high speed is at least $0.17\times0.108\times0.34/\pi$.

Selection requires $g\le0.2$. Use $R\le1-e+E^2/2$ at $E\le0.7$. For the remaining phases orientation acceptance is at most $0.04/R^2$, with $R\ge e(1-\cos E)$. Integrate using $\cot(0.35)<1/0.35$. The selection probability is at most $[0.7(1-e)+0.7^3/6+0.04/(0.35e)]/\pi<0.172/\pi$. The conditional fast fraction exceeds **3.6%**. `independent.py` checks the rational bounds.

**Reproduction.** Run in the [program directory](../files/wide-all-e-tail/enclose.py). The main proof needs only the standard library. I used Python 3.12.3, NumPy 1.26.4, SciPy 1.14.1 and Matplotlib 3.7.5.

```sh
python enclose.py certificate.csv --check
python independent.py certificate.csv
python limit.py
python experiment.py comparison.csv
python plot.py . new.png
```

Omit `--check` and supply a fresh filename to regenerate the certificate. `experiment.py` uses Cartesian ellipse coordinates with $GM=a=1$ for dimensionless projections, scaling separations to au for the counterexample. There are 16 scrambled Sobol batches with seeds 981 to 996 and $2^{16}$ points per batch, sampling $E$ uniformly with weight $R$. `simulation.csv` gives parameters and between-batch standard errors. A fast face-on pericenter, a circular orbit, vanishing projections along the line of sight and $x=0.56$ controls passed. The narrow-band counterexample estimate was 0.16147. `plot.py` draws the figure from the two supplied tables. Simulation plays no role in the proof.

## Uncertainties

In the Gaia EDR3 selection of [wide-high-acc](../entries/wide-high-acc.md), 147/4,762 central values exceed 1.2. I use only that summary and its [stepwise denominators](../files/wide-high-acc/flow.csv), without rereading or filtering the [original catalog](https://zenodo.org/records/4435257). An observed frequency cannot be substituted for a model probability. There is no individual-star fit here and $M$ is fixed and known. Applying the bound to a catalog would require checking the density condition, orientation and speed selection, mass errors, companions and perspective. Physical attribution needs expert assessment.

If for any $a_2>a_1\ge s/2$ the outer log-density is only required to be at most $k\ge1$ times the inner one, take the running supremum in $g$. This nondecreasing weight lies between the original and $k$ times the original. The original tail odds are at most $k$ times the new odds, relaxing the probability bound to $kb/(1-b+kb)$ with $b=0.0194$ here. As an arithmetic comparison, reaching the observed fraction with this bound requires $k\ge1.61003$. `claim.json` checks only this conversion. `python tools/hub.py replay wide-all-e-tail --strict --auto-mutate` detected 7/7 variants.

## Open problems

Can we incorporate known mass and proper-motion error kernels and still uniformly bound the observed fast fraction across eccentricity mixtures and upper semimajor-axis cutoffs?
