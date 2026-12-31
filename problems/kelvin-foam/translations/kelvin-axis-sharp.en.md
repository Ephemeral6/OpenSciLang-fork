# With independent transverse stretches, turning between diagonal axes needs the most recovery exactly where the optimal axis switches

## Method

[The split-transverse study by ylw6688](../entries/kelvin-axis-split.md) gave a feasible path with 0.0082% axial recovery and a positive lower bound without a numerical value. Here I make that lower bound directly comparable to the upper bound. Every path has to cross a common section of directions. On this section, a supporting plane of the norm controls arbitrary transverse stretches and their principal directions at once.

Use a common volume-preserving linear map of the regular truncated-octahedron tiling with the designated axis always principal. Endpoint axes are $e=(1,1,0)/\sqrt2$ and $h=(1,1,1)/\sqrt3$. Both endpoints have axial and transverse stretches $r^{2/3},r^{-1/3},r^{-1/3}$ with $0<r<1$. Full normalized area may never exceed the larger endpoint value. Define $d(r)$ as the infimum over feasible continuous paths of peak axial length divided by initial axial length, without extra bounds on transverse principal stretches.

**Result.** Using the [global switch](../entries/kelvin-axis-complete.md) enclosure $0.711981107398511806995615<r_*<0.711981107398511806995616$, I obtain

$$
1.00008108660013138=d_-\le d(r_*)\le\sup_{0<r<1} d(r)\le d_+=1.00008108660013139.
$$

Section 5 proves that $d(r_*)$ is attained and that the switch is the unique worst ratio. Worst recovery is about 0.00810866% of the compressed axial length. The new construction uses transverse changes within 1.58%, slightly wider than the preceding 1.54%. Removing transverse restrictions altogether still cannot beat the lower bound.

## Evidence

**1. A section crossed by all paths.** Set $r=r_*$ and use $d=d_-$ below. Along the path the smallest squared coordinate of the unit axis varies continuously from $0$ to $1/3$ and must pass through

$$
w=0.181802888884777824.
$$

There, up to cubic symmetry, use the orthonormal frame below with axis $u$.

$$
\begin{aligned}
a&=(1+t)/\sqrt{2(1+t^2)},\quad b=(1-t)/\sqrt{2(1+t^2)},\quad
g=\sqrt{1-w},\quad z=\sqrt w,\\
u&=(ag,bg,z),\quad m=(b,-a,0),\quad n=(az,bz,-g).
\end{aligned}
$$

The ordered axial coordinates satisfy $x\ge y\ge z>0$ with $x^2\le1-2w<4w\le4y^2$, hence $0\le t=(x-y)/(x+y)\le1/3$.

**2. Eliminate all transverse freedoms.** Write $X=d^3r^2$ and let the actual axial length here be $sdr^{2/3}$ with $0<s\le1$ under the tested cap. For original unit face normal $l_i$, take components $p_i=l_i\cdot u$ and column vector $v_i=(l_i\cdot m,l_i\cdot n)^T$. Weights $W_i$ are $4$ on each of three coordinate axes and $6\sqrt3$ on each of four body diagonals.

After dropping rigid rotations, the transverse inverse stretch with its common scale removed is an arbitrary symmetric positive definite matrix $A$ with $\det A=1$. Multiplying normalized area by $d(32r)^{2/3}$ gives the quantity and cap

$$
\begin{aligned}
J&=\sum_i W_i\|(p_i/s,\sqrt{sX}\,A v_i)\|,\\
dB&=d\left[8\sqrt{(1+r^2)/2}+12\sqrt{2+r^2}+(4+12\sqrt3)r\right].
\end{aligned}
$$

The two endpoints tie, so the cap uses $e$. Take a test matrix $A_0=\operatorname{diag}(\sqrt k,1/\sqrt k)$ with $k=0.985935145144067761$ and define

$$
\begin{aligned}
\ell_i&=\sqrt{p_i^2+X\|A_0v_i\|^2},\quad
C=\sum_i W_i p_i^2/\ell_i,\quad M=\sum_i W_i v_iv_i^T/\ell_i,\\
P&=(A_0M+MA_0)/2,\qquad L=2X\sqrt{\det P}.
\end{aligned}
$$

Bound each norm below by the dot product with the unit vector $(p_i,\sqrt X A_0v_i)/\ell_i$. Symmetry of $A$ and the trace-determinant inequality on $P^{1/2}AP^{1/2}$ give

$$
J\ge C/s+\sqrt{s}X\operatorname{tr}(AP)\ge C/s+\sqrt{s}L\ge C+L.
$$

For positivity and the last step, $0.50<X<0.51$, $0.70<\ell_i\le1$ and $\|A_0-I\|<0.01$. In operator norm, $\sum_i W_i l_i l_i^T=(4+8\sqrt3)I$ gives $C>17$, $17.8I\prec M\prec26I$ and $\|P-M\|<0.26$. Thus $17I\prec P\prec27I$ and $L<28<2C$. The lower bound decreases in $s$ on $0<s\le1$.

**3. A strict margin over the section.** Define $D(t)=C+L-dB$. Here I prove $D''\le8000$ with primes denoting derivatives in $t$. The frame rotates about the third coordinate axis by the negative of $\arctan t$, whose first two derivatives have magnitude at most one. The first and second derivatives of the component vector $(p_i,v_i)$ thus have norms at most $1,2$ respectively. Its quadratic form $\ell_i^2$ has matrix norm one, so the corresponding derivative magnitudes are bounded by $2,6$. The same bounds apply to $p_i^2$ and $v_iv_i^T$.

Differentiating gives $1/\ell_i<1.43,\ |(1/\ell_i)'|<3,\ |(1/\ell_i)''|<27$. The product rule and $\sum W_i<54$ give $|C''|,\|P''\|\le2700$ because $54\cdot1.01(6\cdot1.43+4\cdot3+27)<2700$. Put $Y=\sqrt{\det P}$ and $Q=P^{-1/2}P'P^{-1/2}$. Then

$$
\frac{Y''}Y=\tfrac12\operatorname{tr}(P^{-1}P'')+\tfrac14(\operatorname{tr}Q)^2-\tfrac12\operatorname{tr}(Q^2)
\le 2700/17.
$$

The last two terms sum to a nonpositive number since $Q$ is real symmetric of size two. Hence $D''\le2700+1.02\cdot27\cdot2700/17<8000$. On each subinterval $D$ is at least the smaller endpoint value minus $1000$ times the squared interval length. The attachment encloses endpoints by outward-rounded integer intervals and bisects when positivity remains unconfirmed. On all 1770 final subintervals this lower bound exceeds $2.10\times10^{-19}$, so $J>dB$. This excludes every path capped by $d_-$.

**4. Feasible ceiling.** Now take $d=d_+$. Use the preceding three-step construction and its notation $H$. Outside the diagonal coexistence interval $r_h<r<r_e$ no recovery is needed for this turn. Otherwise first increase axial length along $e$ by the factor $d$, adjust the transverse parameter from one to $1-\alpha$, follow the symmetric turning path from the preceding entry and finally restore the initial stretches at $h$. During rotation take

$$
\alpha=0.03093955784950583,\quad k(w)=1-\alpha(1-3w),\quad
u(w)=(\sqrt{(1-w)/2},\sqrt{(1-w)/2},\sqrt w),\quad 0\le w\le1/3.
$$

Here $w$ varies on the path. The transverse length ratios are $1/\sqrt{dk}$ and $\sqrt{k/d}$. The previous monotonicity and convexity in $\log k$ still control the endpoint stages. For rotation verify

$$
F_j(x,w)=H(d^3x,w,k(w))-dH(x,j,1)<0,\qquad x=r^2.
$$

The previous lower bound $-80$ on each pure second derivative requires a check with the new parameters. Now $k>0.969,\ k'<0.093$ and $T=d^3x/k$ satisfies $0.36\le T<0.58,\ |T'|<0.056,\ |T''|<0.011$ with derivatives in $w$. Substituting these bounds into the earlier paired-radical estimates keeps second derivative magnitudes of $U,V,Z$ below $0.13$, first derivative bounds for $b,c$ at $0.25,0.40$ and second derivative bounds at $0.05,1$. Negative curvature in $x$ is at most $54d^6/(4\cdot0.34^{3/2}\cdot0.969^2)<80$.

For interval length $l$ and endpoint upper bounds $a,b$, take the maximum of the following expression for $0\le t\le1$.

$$
(1-t)a+tb+40l^2t(1-t).
$$

First bound all $w$ at given $x$, then apply the same rule along $x$. The latter step works because the endpoint bounds hold for every fixed $w$. Let $r_L,r_U$ be the lower and upper crossing bounds listed before section 1. Results follow.

| $j$ | $x$ | Distinct abscissas | Evaluations | Upper bound on $F_j$ below |
|---|---|---|---|---|
| $1/3$ | $[0.36,r_U^2]$ | 43 | 2899 | $-4.03\times10^{-17}$ |
| $0$ | $[r_L^2,0.56]$ | 11 | 1063 | $-4.03\times10^{-17}$ |

**5. Exact match.** The first four sections give independent bounds using short decimals. To make them meet, use the same parameters on both sides. Put $x_*=r_*^2$ and use $B$ of section 2 to define

$
f(d,w,k)=H(d^3 x_*,w,k)-dB,\qquad
\Phi=(f,f_w,f_k).
$

The additional program [match.py](../files/kelvin-axis-sharp/match.py) proves that $\Phi=0$ has a unique solution $(d_0,w_0,k_0)$ in the closed infinity-norm box of radius $10^{-20}$ about the center $z_0$ below.

$
z_0=(1.000081086600131380777457,\ 0.181802888884777823838570,\ 0.985935145144067761436078).
$

Specifically, the program takes the enclosure of $r_*$ above section 1 as interval input and computes directional derivatives through second order using product, reciprocal and square-root rules. For a mixed second derivative it subtracts both pure derivatives from the second derivative along the sum of two directions and divides by two. With the fixed rational approximate inverse Jacobian $N$ given in the code it verifies over the box

$
\|N\Phi(z_0)\|_\infty<1.3\times10^{-22},\qquad
\|I-N\Phi'(z)\|_\infty<9\times10^{-16}.
$

Thus $z\mapsto z-N\Phi(z)$ contracts the box into itself. The second inequality also ensures invertibility of $N$, so the fixed point is the required zero.

**Matching lower bound.** Use the exact $d_0,w_0,k_0$ in sections 1 through 3. At $t=0$, swapping the first two coordinates reverses $m$ and preserves $u,n$, so $M$ is diagonal. From $f_k=0$ we obtain $M_{11}=M_{22}/k_0^2$, making $A_0P$ scalar. Hence at $s=1,A=A_0$ both the dot product and trace inequalities are equalities. Now $f=0$ gives $D(0)=0$. The change $t\mapsto-t$ again just interchanges the first two coordinates and reverses one transverse basis vector, so $D$ is even.

With the solution box the code verifies $D''>0.46$ for $0\le t\le10^{-6}$. On the remainder up to $1/3$ the error bound of section 3 gives $D>0$ on 1221 subintervals. Thus $D\ge0$ with equality only at $t=0$. A cap below $d_0$ times the initial length forces $s<1$ on crossing, making the last step of section 2 strict and exceeding the area cap.

**Matching upper bound.** Use $d=d_0$ and $\alpha=(1-k_0)/(1-3w_0)$ in the path of section 4. At $x=x_*,w=w_0$ we have $F_j=0,\ \partial_wF_j=0$ since the endpoints tie and $f_w=f_k=0$. On the small rectangle below the interval derivatives satisfy

$
\begin{aligned}
&0.506916\le x\le0.506918,\qquad 0.18175\le w\le0.18185,\\
&\partial_x F_{1/3}>0.017,\quad \partial_x F_0<-0.105,\quad
\partial_w^2 F_j(x_*,w)<-0.127 .
\end{aligned}
$

Thus on the vertical line through the switch, strict concavity makes the path difference reach zero only at $w_0$. Going left with $j=1/3$ or right with $j=0$ strictly reduces the difference.

Outside the rectangle use the chord method of section 4. On each side first cover the full strip beyond the small rectangle’s horizontal range, then the two strips above and below within that range, with slightly overlapping boundaries at $r_U^2,r_L^2$. The solution box places each of $d,\alpha$ within $10^{-16}$ of its section 4 decimal. Between those parameters, $|\partial_dF_j|<300,\ |\partial_\alpha F_j|<60$ follow by termwise differentiation using original radicands at least $0.34$, $k>0.969$ and total weight below $54$. Adding $10^{-12}$ to each sampled upper bound covers substitution error. All six strip bounds lie below $-10^{-10}$.

This path attains the lower bound at the switch. For each other fixed ratio within coexistence the rotation stage has strict slack, so compactness allows a slight reduction of $d$. Monotonicity and convexity still control the endpoint stages. Outside coexistence no recovery is needed. Consequently

$
d(r_*)=d_0=\max_{0<r<1}d(r),\qquad d(r)<d_0\ \text{for }r\ne r_*.
$

**Reproduction.** I ran the original attachments [floor.py](../files/kelvin-axis-sharp/floor.py) and [ceiling.py](../files/kelvin-axis-sharp/ceiling.py) with Python 3.13.11 from the repository root. The former uses fixed-point intervals at 36 decimal places. The latter uses the earlier [split.py](../files/kelvin-axis-split/split.py) and its dependency [intervals.py](../files/kelvin-axis-barrier/intervals.py) with rationals and square roots rounded outward to 22 decimal places. I also ran the exact matching script in section 5. All use only the standard library.

~~~sh
python -B problems/kelvin-foam/files/kelvin-axis-sharp/floor.py
python -B problems/kelvin-foam/files/kelvin-axis-sharp/ceiling.py
python -B problems/kelvin-foam/files/kelvin-axis-sharp/match.py
~~~

## Uncertainties

Uniqueness of the path is open. Uniqueness of the stationary solution was proved only inside the stated small box. The programs form part of the argument and have not been formally verified. The precision describes the specified geometry and does not predict fabrication precision.

## Open problems

How does the minimum recovery change as the allowed transverse variations narrow?
