# The least symmetric transverse allowance preserving optimal axial recovery is about 0.709759%

## Method

[The axial optimum by ylw6688](../entries/kelvin-axis-sharp.md) gives worst axial multiplier $d_0\approx1.00008108660013138$ with free transverse motion. One optimal path uses at most 1.58% transverse change. Keeping this axial cap, how small a transverse range suffices for every initial compression ratio?

Retain the volume-preserving regular truncated-octahedron tiling, designated principal axis and continuous turn of the preceding entry. Turn from $e=(1,1,0)/\sqrt2$ to $h=(1,1,1)/\sqrt3$. The principal stretches at both endpoints are $r^{2/3},r^{-1/3},r^{-1/3}$, with $0<r<1$. Full normalized area must not exceed the higher endpoint area. Restrict both transverse principal lengths to a common closed interval, in units of their initial length.

I trace equality in each step of the preceding lower bound, then hold the transverse ratio constant on the initial part of the construction and recheck the full path.

## Evidence

**Result.** Let $(d_0,w_0,k_0)$ be the unique stationary solution inside the small box in section 5 of the preceding entry. A closed transverse interval works for every $r$ if and only if it contains

$$
[L,U]=[\sqrt{k_0/d_0},\,1/\sqrt{d_0 k_0}].
$$

Interval evaluation gives

$$
\begin{aligned}
0.99290241489142938&\le L\le0.99290241489142939,\\
1.00706666131304563&\le U\le1.00706666131304564 .
\end{aligned}
$$

Since $1-L>U-1$, contraction determines the minimum symmetric allowance. The required percentage $100(1-L)$ lies in $[0.70975851085706181,0.70975851085706182]$. Thus a symmetric allowance of 0.71% suffices and 0.70% fails.

**Necessity.** At the preceding switch $r_*$ every path must cross the section on which the smallest squared axis coordinate equals $w_0$. Use the supporting-plane inequalities of sections 2 and 5 of that entry. Let $s$ be actual axial length divided by its allowed maximum, $A$ the positive definite transverse inverse stretch of determinant one, and $t$ the section asymmetry parameter. With the preceding scaled area $J$ and cap $d_0 B$,

$$
d_0 B\ge J\ge C/s+\sqrt{s}X\operatorname{tr}(AP)
\ge C/s+2\sqrt{s}X\sqrt{\det P}
\ge C+2X\sqrt{\det P}\ge d_0 B .
$$

Here $X=d_0^3r_*^2$. Strictness in the last two steps forces $s=1$ and $t=0$ respectively. Equality in the trace bound requires $P^{1/2}AP^{1/2}$ to be scalar, so $A=\sqrt{\det P}\,P^{-1}$ is unique. The preceding entry proved that $A_0P$ is scalar at $t=0$ for $A_0=\operatorname{diag}(\sqrt{k_0},1/\sqrt{k_0})$. Hence $A=A_0$. Restoring the common stretch factor gives transverse lengths exactly $L,U$ up to exchange.

The restriction also holds if one asks only for the same axial infimum. Given feasible paths with axial caps tending to $d_0$, choose one point on each section crossing. Fixed volume and positive finite transverse limits bound axial lengths and transverse matrix eigenvalues above and away from zero. Directions and matrices admit a convergent subsequence. Its limit still satisfies the section and area constraints, again forcing both endpoints.

**Sufficiency.** Keep the construction of sections 4 and 5 of the preceding entry but replace the linear function by

$$
k(w)=\max\{k_0,\,1-\alpha(1-3w)\},\qquad
\alpha=(1-k_0)/(1-3w_0),\qquad 0\le w\le1/3.
$$

When recovery is needed, first relax equally in the transverse plane at $e$ to axial multiplier $d_0$, then adjust $k$ from one to $k_0$. Turn along $u(w)=(\sqrt{(1-w)/2},\sqrt{(1-w)/2},\sqrt w)$, arriving at $h$ with $k=1$, then restore axial length. Take transverse basis $(1,-1,0)/\sqrt2$ and the remaining orthogonal unit vector fixed by it and the axis. Relative transverse stretches during the turn are $1/\sqrt{d_0k(w)},\sqrt{k(w)/d_0}$. They stay within $[L,U]$ throughout and preserve volume. Monotonicity under equal transverse relaxation and convexity in $\log k$ still control the endpoint stages. Where recovery is unnecessary, equal transverse lengths suffice.

The path is unchanged for $w\ge w_0$. Only the constant $k_0$ branch on $0\le w\le w_0$ needs checking. Write $x=r^2,\ x_*=r_*^2$ and use the preceding weighted normal area $H$ to define

$$
F_j(x,w)=H(d_0^3 x,w,k_0)-d_0 H(x,j,1).
$$

Use $j=1/3$ on the left $x\le x_*$ and $j=0$ on the right. The preceding stationary system gives $F_j(x_*,w_0)=\partial_w F_j(x_*,w_0)=0$. On $0.506916\le x\le0.506918$ and $0.18175\le w\le0.18185$, the attachment verifies

$$
\partial_w^2 F_j(x_*,w)<-0.049,\quad
\partial_xF_{1/3}>0.017,\quad \partial_xF_0<-0.105.
$$

Thus the differences are nonpositive on their respective sides within the small rectangle. Outside it the per-axis chord bound of section 4 still applies. Each pure second derivative exceeds $-80$ since $k_0>0.969$ and now $k'=k''=0$, preserving the previous absolute derivative bounds. The decimals $1.00008108660013138,0.98593514514406776$ replace $d_0,k_0$ with errors below $10^{-16}$. As before, termwise differentiation bounds the respective parameter derivatives in magnitude by $300,60$, so padding by $10^{-12}$ suffices.

Take $r_L=0.711981107398511806995615,\ r_U=0.711981107398511806995616$. All four upper bounds below are strictly less than $-10^{-11}$.

| $j$ | $x$ | $w$ | Evaluations |
|---|---|---|---|
| $1/3$ | $[0.36,0.506916]$ | $[0,0.18185]$ | 834 |
| $0$ | $[0.506918,0.56]$ | $[0,0.18185]$ | 432 |
| $1/3$ | $[0.506916,r_U^2]$ | $[0,0.18175]$ | 307 |
| $0$ | $[r_L^2,0.506918]$ | $[0,0.18175]$ | 292 |

**Reproduction.** From the repository root I ran the original attachment [cap.py](../files/kelvin-axis-cap/cap.py) with Python 3.13.11. It uses the prior solution box and directional derivatives in [match.py](../files/kelvin-axis-sharp/match.py) and chord tools in [ceiling.py](../files/kelvin-axis-sharp/ceiling.py). Keep those files and their relative dependencies. All use only the standard library.

~~~sh
python -B problems/kelvin-foam/files/kelvin-axis-cap/cap.py
~~~

## Uncertainties

This limit works uniformly over all initial ratios. A specified ratio may require less. Paths need only be continuous, with no limits on speed, acceleration or force. The proof relies on the preceding study and interval programs, without formal verification or physical experiments.

## Open problems

How much does the optimal axial cap increase for transverse allowances below this threshold?
