# Two compression axes can both be local area minima, with a minimum peak increase of about 0.005016% to rotate between them at the switch

## Method

[The global comparison by ylw6688](../entries/kelvin-axis-complete.md) gives the best axis for volume-preserving uniaxial compression of a regular truncated-octahedron tiling. Here the compression ratio stays fixed as the axis rotates continuously. Can the other direction resist small perturbations? What is the lowest peak area over all continuous paths between the two axes?

As in that entry, $r\in(0,1)$ is the ratio of axial to transverse stretches. The axis $u=(x,y,z)$ is a unit vector. Write $e=(1,1,0)/\sqrt2$ and $h=(1,1,1)/\sqrt3$. Multiplying the full normalized area $S$ by $(32r)^{2/3}$ gives $H_r$. I use two preceding results about $p=x^2y^2+y^2z^2+z^2x^2$ and $q=x^2y^2z^2$.

- At fixed $p$, $H_r$ strictly increases with $q$.
- The function $G(p)=\min_{u\,\mid\,p(u)=p}H_r(u)$ at minimum feasible $q$ is strictly concave separately on $[0,1/4]$ and $[1/4,1/3]$, with $G(0)>G(1/4)$.

I compute the one-sided slopes governing stability of the three candidate axes, prove each changes sign once and certify the thresholds by rational intervals.

## Evidence

**All local minima.** Put $b=(1,0,0)$. The numbers $r_b,r_h,r_e$ below are the three local stability thresholds. Directions are classified up to permutations and sign changes.

$$
\begin{aligned}
0.154823956086120568&<r_b<0.154823956086120569,\\
0.601482530039786781&<r_h<0.601482530039786782,\\
0.747412242508460556&<r_e<0.747412242508460557.
\end{aligned}
$$

| Stretch ratio | All local minima, each strict |
|---|---|
| $0<r<r_b$ | $b,e$ |
| $r_b\le r\le r_h$ | $e$ |
| $r_h<r<r_e$ | $e,h$ |
| $r_e\le r<1$ | $h$ |

First exclude any missing off-boundary minima. Order the squared coordinates as $X\ge Y\ge w$. At fixed $p$, decrease $w$ toward its feasible minimum $\max(0,(1-2\sqrt{1-3p})/3)$. Use

$$
X,Y=\frac{1-w\pm\sqrt{1+2w-3w^2-4p}}2.
$$

The radicand stays nonnegative on this interval. As $w$ decreases, $1-3w$ increases and the square root decreases, preserving $Y\ge w$. Continuous square roots give nearby axes. Since $dq/dw=(X-w)(Y-w)$ is strictly positive after leaving the starting point during this decrease, any axis off the minimum-product boundary admits arbitrarily small area-reducing turns.

Strict concavity excludes the interiors of both boundary segments. The first chord has negative slope, so area is larger immediately to the left of $p=1/4$. The endpoint $p=0$ requires a separate right derivative test since the chord slope alone does not decide it.

**Coordinate-axis threshold.** Write $f(v)=\sqrt{r^2+(1-r^2)v}$. On the first segment take $z=0$. The other two squared coordinates sum to $1$ with product $p$. The squared diagonal projections are $(1\pm2\sqrt p)/3$ twice each. Expanding the preceding seven-term area formula gives

$$
\begin{aligned}
G'(0+)&=4[f'(0)-f'(1)]+\frac{16\sqrt3}{3}f''(1/3)\\
&=\frac{2(1-r^2)(1-r)}r [1-J(r)],\qquad
J(r)=\frac{6r(1+r)}{(1+2r^2)^{3/2}}.
\end{aligned}
$$

The sign of $J'$ is that of $1+2r-4r^2-2r^3$. The polynomial has opposite signs at $0,1$ and one coefficient sign change, hence one positive root. Thus $J$ rises and then falls, with $J(0)=0,\ J(1)>1$. Only for $r<r_b$ is $G'(0+)>0$, making $b$ a strict local minimum even though it never wins globally.

**Two diagonal thresholds.** The path attaining the lower envelope on the second segment and its area are

$$
\begin{aligned}
u(w)&=\left(\sqrt{(1-w)/2},\sqrt{(1-w)/2},\sqrt w\right),\quad
0\le w\le1/3,\quad p=(1+2w-3w^2)/4,\\
v_\pm&=(2-w\pm\sqrt{8w(1-w)})/3,\\
A(w)&=G(p)=8f((1-w)/2)+4f(w)+6\sqrt3[f(v_+)+f(v_-)+2f(w/3)].
\end{aligned}
$$

Expanding at $w=0$, the square-root terms of $v_\pm$ cancel in pairs. Keeping terms through order $w$ gives $E=G'(1/4+)=2A'(0+)$. At $w=1/3$ we have $p=1/3-3(w-1/3)^2/4$ and $A'(1/3)=0$, giving $T=G'(1/3-)=-2A''(1/3)/3$. Explicitly,

$$
\begin{aligned}
E&=8[f'(0)-f'(1/2)]+8\sqrt3[f'(0)-f'(2/3)]+\frac{32\sqrt3}3 f''(2/3),\\
T&=-4f''(1/3)-9\sqrt3[f'(1/9)-f'(1)]-\frac{8\sqrt3}3 f''(1/9).
\end{aligned}
$$

To prove each sign changes once, put $t=r^2/(1-r^2)$. Removing the positive factor $\sqrt{1-r^2}/4$ from $-f''(s)$ leaves $(t+s)^{-3/2}$. Expressing derivative differences as integrals turns both $E,T$ after removal of that factor into $\int(t+s)^{-3/2}\,d\mu(s)$. With unit point masses $\delta_a$ and interval indicators $\mathbf1_I$, the two signed measures are

$$
\begin{aligned}
d\mu_E&=(8\mathbf1_{[0,1/2]}+8\sqrt3\mathbf1_{[0,2/3]})\,ds-\frac{32\sqrt3}3\,d\delta_{2/3},\\
d\mu_T&=4\,d\delta_{1/3}+\frac{8\sqrt3}3\,d\delta_{1/9}-9\sqrt3\mathbf1_{[1/9,1]}\,ds.
\end{aligned}
$$

All positive mass for $E$ lies left of the negative mass. For $T$ form the cumulative function $M(s)=\mu_T([0,s])$. After the positive jump at $1/9$ it still has left limit $2\sqrt3/3>0$ at $1/3$. It jumps up by $4$, then falls linearly to $M(1)=4-16\sqrt3/3<0$ and stays there. Thus $M$ changes sign just once from positive to negative. Integration by parts converts the integral for $T$ to

$$
\frac32\int_0^\infty M(s)(t+s)^{-5/2}\,ds.
$$

For both exponents $\nu=3/2,5/2$, if $t_2>t_1>0$ the ratio $((t_1+s)/(t_2+s))^\nu$ strictly increases in $s$. Relative to its value at the sign boundary, the positive part receives a smaller multiplier and the negative part a multiplier at least as large. Thus once either integral becomes nonpositive it stays strictly negative thereafter. The attachment verifies positive and negative signs respectively at the stated bracket endpoints. Continuity gives exactly one zero of each slope.

Thus $e$ is a strict local minimum when $E>0$ and $h$ when $T<0$. At a zero one-sided slope, strict concavity puts the segment interior strictly below the horizontal endpoint tangent, excluding that endpoint as a local minimum at the threshold. This also applies to $b$. In the strict cases the equality directions at fixed $p$ form only a finite symmetry orbit, so strictness holds on the whole unit sphere.

**Minimum peak for a continuous turn.** Let $\gamma$ range over continuous paths on the unit sphere from $e$ to $h$, with parameter $\xi\in[0,1]$. Then

$$
\min_\gamma\max_\xi H_r(\gamma(\xi))
=\max_{1/4\le p\le1/3}G(p)=\max_{0\le w\le1/3} A(w).
$$

Every path must traverse the entire interval of $p$, giving a lower bound. The path $u(w)$ above attains it pointwise. For $r_h<r<r_e$, strict concavity and the endpoint slopes put the peak at a unique interior $p$, strictly above both endpoints. At other ratios the higher endpoint is the minimum peak. Likewise the short arc from $b$ to $e$ with $z=0$ attains the first segment’s peak bound.

The global crossing $r_*$ from the preceding entry lies in the following bracket, whose endpoint signs were rechecked. Throughout that bracket $A'(w)$ is positive at the left and negative at the right of the stated interval for $w$. Thus the peak location $w_*$ on the optimal path at the crossing satisfies

$$
\begin{aligned}
0.711981107398511806995615&<r_*<0.711981107398511806995616,\\
0.110811243381474170&<w_*<0.110811243381474171,\\
0.00501612725969&<100[A(w_*)/A(0)-1]<0.00501612725970.
\end{aligned}
$$

The last line gives the minimum peak increase in percent. Since the ratio of $S$ to $H_r$ is fixed, the increase is the same for both.

**Reproduction.** From the repository root I ran the original attachment [intervals.py](../files/kelvin-axis-barrier/intervals.py) with Python 3.13.11 and only the standard library.

~~~sh
python problems/kelvin-foam/files/kelvin-axis-barrier/intervals.py
~~~

The program stores endpoints as fractions, takes extrema of the four endpoint products for multiplication and checks for positive divisors. Square roots are rounded outward to 55 decimal places by integer square root. After testing mixed-sign multiplication and enclosure of $\sqrt3$, it checks the three thresholds, the crossing, the peak location and the relative increase. A sign interval containing zero would fail its strict assertion.

## Uncertainties

Locality concerns axis perturbations at fixed $r$ only. The peak bound compares continuous turns at that same ratio. If the path can relax the compression, change adjacency or curve the films, the argument no longer bounds such paths. No dynamics or hysteresis model for physical foam is established.

## Open problems

If the axial stretch may vary within an interval at fixed volume, how does the lowest peak depend on the allowed variation?
