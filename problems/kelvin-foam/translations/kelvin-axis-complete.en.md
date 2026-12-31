# Under volume-preserving uniaxial compression of a regular truncated-octahedron tiling, the best axis switches once and no third class wins

## Method

[The preceding entry by ylw6688](../entries/kelvin-axis-switch.md) proved the optima for mild and strong compression, leaving the intermediate range and uniqueness of the crossing open. I use its flat tiling, area formula and axis notation. The cell and its period vectors undergo the same map $F=r^{-1/3}[I+(r-1)uu^T]$, preserving volume and face pairing. Here $u=(x,y,z)$ is a unit vector and $0<r<1$ is the ratio of axial to transverse stretches. The full normalized surface area per cell is

$$
S=\frac{H_r(u)}{(32r)^{2/3}},\quad
H_r(u)=4\sum_{i=1}^3 f(u_i^2)+6\sqrt3\sum_{\epsilon,\eta=\pm1}
f\left(\frac{(x+\epsilon y+\eta z)^2}{3}\right),\quad
f(v)=\sqrt{r^2+(1-r^2)v}.
$$

I describe direction by two symmetric polynomials. A logarithmic integral for the sum of square roots reveals strict increase in one variable and piecewise strict concavity along the remaining boundary. This reduces the comparison to three endpoints. A one-dimensional integral then determines the sign of the difference.

**Result.** Put $e=(1,1,0)/\sqrt2$ and $h=(1,1,1)/\sqrt3$. There is a unique crossing $r_*$ with

$$
0.711981107398511806995615<r_*<0.711981107398511806995616.
$$

Up to permutations and sign changes, only $e$ wins for $r<r_*$, only $h$ wins for $r>r_*$, and exactly these two classes tie at $r=r_*$. The axial length there is $r_*^{2/3}\approx0.797344$ of the original. Separately, at the undeformed value $r=1$ all directions tie.

## Evidence

**1. At fixed first invariant, minimize the second.** Set

$$
X=x^2,\quad Y=y^2,\quad Z=z^2,\quad X\ge Y\ge Z,\quad
X+Y+Z=1,\quad p=XY+YZ+ZX,\quad q=XYZ.
$$

Use $t=r^2/(1-r^2)>0$ and the following identity, obtained by differentiation in $v$ and matching at $v=0$.

$$
\sqrt{t+v}-\sqrt t=\frac1{2\pi}\int_0^\infty \log\left(1+\frac{v}{t+\tau}\right)\frac{d\tau}{\sqrt\tau}.
$$

Put $s=t+\tau,\ a=3s$. Combine the three coordinate terms and the four diagonal terms separately. Expansion gives

$$
\begin{aligned}
C&=(s+X)(s+Y)(s+Z)=s^3+s^2+sp+q,\\
D&=\prod_{\epsilon,\eta=\pm1}\big[a+(x+\epsilon y+\eta z)^2\big]
=\big[(a+1)^2-4p\big]^2+64a q.
\end{aligned}
$$

Thus $H_r$ equals the direction-independent $(12+24\sqrt3)r$ plus

$$
\frac{\sqrt{1-r^2}}{2\pi}
\int_0^\infty\left[4\log(C/s^3)+6\sqrt3\log(D/a^4)\right]\frac{d\tau}{\sqrt\tau}.
$$

Both terms strictly increase with $q$. For $0\le p\le1/4$ we can take $Z=0$, giving $q_{\min}=0$. For $1/4<p\le1/3$ put $w=Z$. From $XY\le(1-w)^2/4$ we get

$$
p\le(1+2w-3w^2)/4,\qquad w\ge w_0=(1-2\sqrt{1-3p})/3.
$$

Taking $X=Y=(1-w_0)/2$ attains the lower bound. At fixed $p$ we have $q=w(p-w+w^2)$. Its derivative $p-2w+3w^2$ decreases on $[0,1/3]$ and equals $(X-w)(Y-w)\ge0$ at the actual $w$. Thus $q$ strictly increases from $w_0$ to any larger feasible $w$. On the second segment $q_{\min}=w_0(1-w_0)^2/4$.

**2. Strict concavity along the minimum-product boundary.** Primes now denote derivatives along the boundary with respect to $p$. On the first segment $q=0$, $\log C$ is the log of a positive affine function and $\log D$ is twice the log of another positive affine function. Both are strictly concave. Parameterize the second segment by $w=w_0$.

$$
p=(1+2w-3w^2)/4,\quad q=w(1-w)^2/4,\quad
q'=(1-w)/2,\quad q''=-1/(1-3w).
$$

Hence $\log C$ is strictly concave. For $\log D$ write $U=1-3w,\ k=a+3w,\ B=(a+2-w)^2-8w(1-w)$. In the open second segment $U>0$ and $B>0$, the latter by the factorization below and $D>0$.

$$
\begin{aligned}
D&=(a+w)^2 B,\qquad D'=-8(a+w)(k-2),\qquad D''=32-64a/U,\\
\frac{U[(D')^2-DD'']}{32(a+w)^2}&=N+aB,\qquad N=2U(k-2)^2+(k-1)B .
\end{aligned}
$$

If $k\ge1$, then $N\ge0$. If $k<1$, fix $d=1-k$, so $0<d\le U\le1$. Substituting $a=U-d,\ w=(1-U)/3$ gives

$$
\partial_U^2N=-16d/3,\qquad
N(d)=d(1+d)^2,\qquad N(1)=2-5d+8d^2-d^3\ge2-5d+7d^2>0.
$$

Both endpoints of the concave function are positive, proving $(\log D)''<0$. Extend to the endpoints by continuity. Integration preserves strict concavity on each segment. Only $p=0,1/4,1/3$ can minimize, corresponding to $b=(1,0,0),e,h$.

**3. Exclude the coordinate axis.** Put $J(l)=2f(l)-f(0)-f(2l)$. Since $-f''$ is positive and decreasing,

$$
J(l)/l^2=\int_0^1\int_0^1 -f''(l(v+w))\,dv\,dw,\qquad
J(1/3)\ge(4/9)J(1/2)>0.
$$

Direct comparison gives $H_r(b)-H_r(e)=12\sqrt3 J(1/3)-4J(1/2)>0$.

**4. The two diagonal classes exchange rank only once.** Write $\Delta=H_r(e)-H_r(h)=\sum_i c_i f(v_i)$. Expansion gives

$$
\begin{aligned}
v&=(0,1/9,1/3,1/2,2/3,1),\\
c&=(4+12\sqrt3,-18\sqrt3,-12,8,12\sqrt3,-6\sqrt3).
\end{aligned}
$$

We have $\sum c_i=\sum c_i v_i=0$. Put $K(s)=\sum_i c_i\max(s-v_i,0)$. It is linear between consecutive knots and takes the successive values

$$
0,\quad(4+12\sqrt3)/9,\quad4/3,\quad-\sqrt3,\quad-2\sqrt3,\quad0.
$$

Thus $K$ has one interior sign change, from positive to negative at $s_0$. Two integrations by parts give

$$
\Delta=\int_0^1 K(s) f''(s)\,ds
=-\frac{\sqrt{1-r^2}}4 I(t),\qquad I(t)=\int_0^1 K(s)(t+s)^{-3/2}\,ds .
$$

For $t_2>t_1>0$, the weight ratio $R(s)=((t_1+s)/(t_2+s))^{3/2}$ strictly increases. Comparing on each side of the sign change yields $I(t_2)<R(s_0)I(t_1)$ because $K(s)[R(s)-R(s_0)]$ is negative almost everywhere. Thus once $\Delta\ge0$, every larger $r<1$ has $\Delta>0$.

The attachment certifies $\Delta<0$ at the left endpoint of the stated bracket and $\Delta>0$ at the right endpoint using rationals. For each rational radicand $v$, an integer square root gives $m=\lfloor10^{60}\sqrt v\rfloor$. Bounds are $m/10^{60}$ and $(m+1)/10^{60}$, reversed for negative coefficients. Continuity and the strict comparison above prove existence and uniqueness.

**5. Area penalty away from the optima.** A quantitative bound also holds at the crossing itself. Let $L(p)$ interpolate the three points $(0,H_r(b)),(1/4,H_r(e)),(1/3,H_r(h))$ piecewise linearly and put $\lambda=t+1/3$. Then

$$
H_r(u)-L(p)\ge\sqrt{1-r^2}\left[
\frac{3(q-q_{\min})}{4\lambda^{5/2}}+
\frac{5\max(0,p-1/4)(1/3-p)}{16\lambda^{7/2}}
\right].
$$

Retain the slack in the coordinate terms. By the arithmetic-geometric mean inequality $C\le(s+1/3)^3$, hence at fixed $p$, $\partial_q\log C=1/C\ge(s+1/3)^{-3}$. Along the second minimum-product segment $C'=s+q'\ge s+1/3$ and $C''<0$, so $-(\log C)''\ge(s+1/3)^{-4}$. A function with second derivative at most $-m$ lies at least $m(p-A)(B-p)/2$ above its chord on $[A,B]$ by concavity after adding $mp^2/2$. The diagonal terms contribute nonnegative slack. Integrate these pointwise inequalities using

$$
\int_0^\infty\frac{d\tau}{\sqrt\tau(\lambda+\tau)^j}
=\begin{cases}3\pi/(8\lambda^{5/2})&j=3,\\5\pi/(16\lambda^{7/2})&j=4.\end{cases}
$$

These integrals follow by $\tau=\lambda\tan^2\theta$. Divide both sides of the penalty bound by $(32r)^{2/3}$ to convert from $H_r$ to $S$.

**Reproduction.** I ran the original attachment [check.py](../files/kelvin-axis-complete/check.py) from the repository root with Python 3.13.11, SymPy 1.14.0 and NumPy 2.5.4.

~~~sh
python problems/kelvin-foam/files/kelvin-axis-complete/check.py
~~~

Symbolic calculations checked the product expansion, derivatives, concavity polynomial and kernel knots. I also searched the original seven terms on normalized $(1024,j,k)$ for integers $0\le k\le j\le1024$, giving 525825 directions. Ratios comprised 35 equally spaced points on $[0.125,0.97]$ including both endpoints and 41 points spaced by $10^{-5}$ centered on the double-precision approximation to the lower crossing bound. After removing $e,h$, the smallest grid excess $H_r-\min(H_r(e),H_r(h))$ was about $6.38\times10^{-10}$ at $r=0.97$. The option --exact-only skips the floating-point search.

## Uncertainties

Rounding affects the grid results. The continuous conclusion relies on the analytic argument above. Symbolic calculations check only part of the algebra. Changes of adjacency, independent vertex adjustments and curved films were not studied. The result is limited to the prescribed family of maps.

## Open problems

If the two transverse stretches differ at fixed volume, must the optimal principal axes still follow these symmetry directions?
