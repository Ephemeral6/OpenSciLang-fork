---
statement: For 0 < e = h/k ≤ 1/2 and common nonnegative weights of total w, if the weighted sums of t and s are a and b, the weighted sum of ts is h²(w−a−b)/(k²−h²).
method_name: Mixed moment of two auxiliary variables
method_description: Multiply the difference between the total weight and the two weighted sums by h², then divide by k²−h².
---

# How close are the two spin-wave zeros on the square lattice? Finite-distance error bounds and 22 root brackets

## Method

The [previous work](../entries/lswt-half-expansion.md) gave asymptotic expansions on both sides of the classical degeneracy and asked for remainder control at specified distances. I start from its real integrals. On the left I reduce the double integral to a finite table of moments and bounded tails. On the right each contour shift crosses a block of poles. Both procedures apply for $0<e=|g-1/2|\le1/2$. Subtracting any specified approximation from the two bounds encloses its remainder there. I also give one more correction on each side and check opposite signs at the bracket endpoints for 11 spins.

**Physical scope.** I follow the [original magnetization study](../entries/20261226-161039-ephemeral6-e3c4.md) and [two-sided study](../entries/20261226-171302-ephemeral6-3224.md). Infinite square lattice at zero temperature and field, with lattice spacing and $\hbar$ set to 1. From each site use $J_1=1$ along $(1,0),(0,1)$ and $J_2=g$ along $(1,1),(1,-1)$, summing $J_{ij}\mathbf S_i\cdot\mathbf S_j$ once per bond. The spin quantum number is $S$, with half the Pauli matrices for $S=1/2$. Expand around Néel order $(\pi,\pi)$ and collinear order $(\pi,0)$, rotating local axes for reversed spins by $\pi$ around $x$. In Holstein–Primakoff form take $S'^z=S-a^\dagger a,\ S'^+=\sqrt{2S}\,a$ and retain classical and quadratic terms through $O(S)$. There are no finite-lattice boundaries, sector projections or size extrapolations.

Write $c_x=\cos k_x,c_y=\cos k_y$. Using a normalized average over $[-\pi,\pi]^2$, magnetization is $m=S-\delta$ with loss

$$
\delta=\frac12\left(\left\langle A/\sqrt{A^2-B^2}\right\rangle-1\right),\quad
(A_N,B_N)=\left(1-g+gc_xc_y,\frac{c_x+c_y}{2}\right),\quad
(A_C,B_C)=(2g+c_y,c_x(1+2gc_y)).
$$

Common factors cancel. I checked equations (3.6) and (3.7) on [page 18 of Schulz et al. v2](https://arxiv.org/pdf/cond-mat/9402061v2). The dispersions agree after exchanging the collinear axes. I use $m$ in spin units per site throughout. I had seen the earlier integral values and root ranges. This was unblinded. I recorded a plan to check mixed moments, contour shifts and endpoint signs and to examine the derivation and precision if intervals failed to intersect or signs were unresolved. There was no public preregistration.

**Finite table on the left.** Here $K,E$ take the squared modulus. With $X=x^2$ write

$$
F(x)=\frac1{1+X}\sqrt{\frac{1+eX}{e+X}},\quad
t=\frac{e}{e+X},\quad s=\frac{eX}{1+eX},\quad M_{ij}=\int_0^\infty F(x)t^is^j\,dx .
$$

By the previous half-angle substitution, $I=\pi^2(\delta_N+1/2)/2$ is the positive-quadrant integral of $F(x)F(y)\sqrt{(1-s(x)s(y))/(1-t(x)t(y))}$. For $d_i=\binom{2i}i/4^i$ and $f_j=d_j/(2j-1)$ for $j\ge1$, we get

$$
I=\sum_{i\ge0}d_i M_{i0}^2-\sum_{i\ge0,j\ge1}d_i f_j M_{ij}^2,\qquad
M_{ij}=\frac{e^2}{1-e^2}(M_{i-1,j-1}-M_{i,j-1}-M_{i-1,j}).
$$

Each sum is nonnegative and finite by the bounds below. The recurrence for $i,j\ge1$ follows directly from $(1-e^2)ts=e^2(1-t-s)$.

Set $a=e^2,\ b=1-a$ and $T_n=\int_0^{\pi/2}\cos^{2n}\theta/\sqrt{1-b\sin^2\theta}\,d\theta$. Use $x=\sqrt e\tan\theta$, first taking the reciprocal substitution for $M_{0n}$. This gives

$$
\begin{aligned}
T_0&=K(b),\quad T_1=(E(b)-aK(b))/b,\\
(2n+1)bT_{n+1}&=2n(b-a)T_n+(2n-1)aT_{n-1},\qquad n\ge1,\\
M_{0n}&=e\int_0^{\pi/2}\frac{\cos^{2n}\theta}{(\cos^2\theta+e\sin^2\theta)\sqrt{1-b\sin^2\theta}}\,d\theta,\\
M_{n0}+M_{0n}&=(1+e)T_n,\qquad eM_{0n}+(1-e)M_{0,n+1}=eT_n .
\end{aligned}
$$

Integrate the derivative of $\sin\theta\cos^{2n-1}\theta\sqrt{1-b\sin^2\theta}$ for the first recurrence. Use the sum at $n=0$ for $M_{00}$. I evaluate the [Carlson forms](https://dlmf.nist.gov/19.25) $T_0=R_F(0,a,1)$ and $T_1=T_0-R_D(0,a,1)/3$.

**Left tail bounds.** Choose integers $r,q\ge1,\ k\ge r+q$. Evaluate the rectangle $i<k,\ j\le k$ in full. Also evaluate two strips $i\ge k,\ j<q$ and $j>k,\ i<q$. Every remaining term has negative sign, and their absolute sum is at most

$$
B_*=\left(\frac e{1+e}\right)^{4q}\left(M_{00}^2+\frac{\pi^2}8\right).
$$

To prove this, take $v=\sinh^2u,\ x=\sqrt{ev}$, so $t=(1+v)^{-1}$. Define

$$
b_n=\int_0^\infty (1+v)^{-n}du=\frac1{2nd_n},\qquad a_n=d_n b_n^2,\qquad n\ge1.
$$

We have $M_{n0}\le b_n$ since $\sqrt{1+e^2v}/(1+ev)\le1$. The previous squared arcsine series gives $\sum a_n=\pi^2/8$. Also $\sum_{j\ge1}f_j=1$, so both sums converge. In the remainder both $i,j$ are at least $q$. Pointwise $ts\le(e/(1+e))^2$. Factor out this bound for $(ts)^q$ from the moment, then square and sum, using $M_{i-q,j-q}\le M_{i-q,0}$ and $d_i\le d_{i-q}$.

For $n\ge k,\ 0\le p<q$ the second identity below also uses reciprocity. Both integrals are over $0<u<\infty$.

$$
\begin{aligned}
M_{n,p}&=e^{2p}\int t^n v^p G_p(v)\,du,&
G_p(v)&=\left(e+\frac{1-e}{1+ev}\right)(1+e^2v)^{-p-1/2},\\
M_{p,n+1}&=e^{2p+1}\int t^n v^p H_p(v)\,du,&
H_p(v)&=\frac{(1+e^2v)^{-p-1/2}}{1+ev}.
\end{aligned}
$$

Use two independent integration variables $v,w$ in a square and write the product as $G_p(zv)G_p(zw)$ or $H_p(zv)H_p(zw)$. For $z\ge0$ successive derivatives alternate between nonnegative and nonpositive by the product rule. Expand at 0 and evaluate at $z=1$. Taylor's formula with integral remainder puts the true value between orders $r-1$ and $r$, even for large $v$. This does not require convergence of a power series throughout the integration domain.

Write $h=0$ for the first strip and $h=1$ for the second. If the corresponding function has expansion $\sum_l(-1)^l c_l v^l$, the term of order $l$ from the squared integral after summing over $n$ is

$$
(-1)^l e^{4p+2h}\sum_{u=0}^l c_uc_{l-u}\Phi^h_{p+u,p+l-u},\quad
\Phi^h_{A,B}=\sum_{n\ge k}\frac{a_n\mu_{n,A}\mu_{n,B}}{[2(n+1)]^h},\quad
\mu_{n,A}=\prod_{j=1}^A\frac{2j-1}{2(n-j)} .
$$

This uses $f_{n+1}b_n^2=a_n/(2(n+1))$ and the beta integral $\int t^n v^A du=b_n\mu_{n,A}$. The largest exponent $q-1+r<k$ ensures integrability. Apply the outer weights too. For the first strip multiply by 1 at $p=0$ and by $-f_p$ at $p>0$. For the second multiply by $-d_p$. Combine intervals respecting signs, then add $[-B_*,0]$.

**Tail sums need only rationals and $\pi^2$.** Partial fractions in $n$ of the factor other than $a_n$ have at most a simple pole at $-1$ and at most double poles at positive integers. Let $U_j,Z_j$ sum $a_n/(n-j)$ and $a_n/(n-j)^2$ from $n=k$. Removing finite prefixes from two previous sums gives

$$
U_1=\frac32-\frac{\pi^2}8-\sum_{n=2}^{k-1}\frac{a_n}{n-1},\quad
U_{-1}=\frac{\pi^2}{16}-\frac14-\sum_{n=1}^{k-1}\frac{a_n}{n+1},\quad
Z_1=2a_{k-1}-3U_1.
$$

The last identity telescopes using $a_{n-1}/a_n=R(n)=1+3/(2(n-1))+1/(2(n-1)^2)$. For $2\le j<k$, let $c=1/(j-1)$. Expand $R(n)/(n-j)$ into partial fractions and differentiate in $j$ for the second power. Shifting indices gives

$$
\begin{aligned}
R(j)U_j&=U_{j-1}+\frac{a_{k-1}}{k-j}+(R(j)-1)U_1+\frac c2 Z_1,\\
R(j)Z_j&=Z_{j-1}+\frac{a_{k-1}}{(k-j)^2}-R'(j)(U_j-U_1)-\frac{c^2}2 Z_1 .
\end{aligned}
$$

Thus at any order $m$, use $r=m+1,\ q=\lfloor m/4\rfloor+1$. The strip widths are $O(e^{m+1})$ since $c_l=O(e^l)$. The corner bound is $O(e^{4q}L^2)$ for $L=\ln(4/e)$. Expand $K,E$ in the rectangle by [DLMF 19.12.1–3](https://dlmf.nist.gov/19.12) with complementary modulus $e$. The recurrence never divides by $e$. This yields log polynomials through order $m$ with error $O(e^{m+1}L^2)$. Numerical bounds at finite distance always use the full rectangle.

**Convergent series on the right.** Set $\lambda=\sqrt{e/(1+e)},\ Q=\ln(4/\lambda^2)$ and $G(x)=K(1-x^4)$. The previous angular integral and [beta integral](https://dlmf.nist.gov/5.12) give

$$
\begin{aligned}
\mathcal M(z)&=\int_0^\infty x^{z-1}G(x)\,dx=\frac18\mathrm B(z/4,1/2-z/4)^2,\qquad 0<\Re z<2,\\
\delta_C+\frac12&=\frac{\lambda P+(1-\lambda^2)J}{\pi^2},\qquad
J=\lambda\int_0^\infty\frac{G(x)}{x^2+\lambda^2}\,dx,\qquad P=\mathcal M(1).
\end{aligned}
$$

By [Mellin inversion](https://dlmf.nist.gov/2.5) on $0<\Re z=c<1$, $J$ is the upward line integral of $\mathcal M(z)\lambda^{-z}\pi/(2\cos(\pi z/2))$ divided by $2\pi i$. The inner integral is $\int_0^\infty u^{-z}/(1+u^2)\,du$. [Stirling estimates](https://dlmf.nist.gov/5.11) for the gamma factors on fixed vertical strips give exponential decay, permitting interchange and shifts. Since $\mathcal M(z-4)=((z-2)/(z-4))^2\mathcal M(z)$, on each shift of 4 units to the left the multiplier has modulus at most 1 and the cosine is unchanged. After shifting by $4r$, the remainder is bounded by the integral of the absolute value on the original line times $\lambda^{4r}$, which tends to zero.

Block $j$ has a double pole at $-4j$. Integrating the [DLMF expansion](https://dlmf.nist.gov/19.12) of $G$ at zero term by term up to 1 gives the principal part. The derivative of the cosine factor vanishes there. Simple poles at $-4j-1,-4j-3$ give residues of opposite signs. Thus

$$
\begin{aligned}
J&=\sum_{j=0}^\infty\lambda^{4j}
 \left[\frac{\pi}2d_j^2(Q-D_j)+\lambda U'_j-\lambda^3 V'_j\right],\\
D_j&=2(H_{2j}-H_j),\quad H_j=\sum_{\ell=1}^j1/\ell,\quad
U'_j=\mathcal M(-4j-1),\quad V'_j=\mathcal M(-4j-3).
\end{aligned}
$$

Both $U'_j,V'_j$ are positive and decreasing, and $0\le D_j<\ln4<Q$. After $r$ blocks the remainder in $J$ lies in

$$
\frac{\lambda^{4r}}{1-\lambda^4}
\left[-\lambda^3V'_r,\ \frac\pi2 d_r^2 Q+\lambda U'_r\right].
$$

**Additional terms.** Let $M=\mathcal M(-1)=2\Gamma(3/4)^4/\pi$ and $P=\Gamma(1/4)^4/(8\pi)$. Write $R_N,R_C$ for the exact linear spin-wave losses minus all explicit terms in the previous work, through $e^2$ on the left and $\lambda^4$ on the right. Substitution in the series and the left rational recurrence gives

$$
\begin{aligned}
R_N&=e^3\left[\frac{L^2-17L/6-7/36}{\pi^2}+\frac14\right]+O(e^4 L^2),\\
R_C&=\frac{\lambda^5}{\pi^2}\left(\frac P9+\frac{9M}{25}\right)+O(\lambda^6 Q).
\end{aligned}
$$

On the left, $m=64$ with both $k=r+q$ and $k=r+q+3$ gave identical rational coefficients in all 65 rows, including known orders 0 to 2. The right uses $V'_0=P/9,\ U'_1=9M/25$.

## Evidence

**Reading the root brackets.** Take $e$ in increasing order. The monotonicity argument from the previous work applies. On the left $A_N$ increases with $e$, so the loss strictly decreases. On the right integrate out one axis. The result is the average of $K(\tanh^2(p+\ln\lambda))$ against a density proportional to $\operatorname{sech}p$, times a positive constant and shifted by a constant. The density is symmetric and strictly decreasing outwards. Moving a fixed-length interval toward the centre increases its mass. Thus as $\lambda$ increases to 1, the absolute value $|p+\ln\lambda|$ becomes stochastically smaller and the loss strictly decreases. Continuity and opposite signs give uniqueness.

To avoid rounding small distances to 0, rescale distance directly. Use

$$
L_{0N}=\pi\sqrt{2S+1/2},\qquad L_{0C}=2\pi(S+1/2),\qquad
e_0=4\exp(-L_0),\qquad
\rho_N=e_0L_0,\quad \rho_C=\sqrt{e_0},\quad e=e_0(1+\rho\xi).
$$

The root $e_0$ keeps only the leading log term and constant. Substitute the last expression in the expansions for fixed bounded $\xi$. Divide $m$ by $e_0L_0^2/\pi^2$ on the left and by $\sqrt{e_0}/(2\pi)$ on the right. As $S\to\infty$ the limits are $\xi-1$ and $\xi-2(P+M)/\pi$, respectively. Taking arbitrarily close fixed values on each side of the limiting roots and using monotonicity shows that the root coordinates $\xi$ tend to $1$ and $2(P+M)/\pi$.

`roots.csv` uses $S=1/2,1,3/2,2,5/2,3,5,10,20,50,100$. The integers `a` and `b` in each row specify $\xi\in[a,b]/10^{22}$ with $b=a+1$. Starting at $[0,2]$ on the left and $[0,16]$ on the right, I bisected on that integer scale, moving endpoints only on certified signs. The parameters (bits of precision, $k,q,r$, right blocks) were $=(760,44,9,20,13)$, then $(1040,56,13,26,24)$ for endpoint checks. In all 22 rows $m<0$ at the smaller distance and $m>0$ at the larger distance, with $a>0$. The leading estimates therefore undershoot at these spins. Approximate values follow. The data file gives the full brackets.

| $S$ | Left distance $1/2-g_N$ | Right distance $g_C-1/2$ |
|---:|---:|---:|
| 1/2 | 0.122076786265 | 0.0127051441828 |
| 1 | 0.0317766011667 | 0.000355601175747 |
| 2 | 0.00526224644927 | 6.05287930160e-7 |
| 5 | 0.000151911406049 | 3.92572833878e-15 |
| 10 | 2.65826760396e-6 | 8.91572286862e-29 |
| 50 | 8.39903854945e-14 | 6.31027452363e-138 |
| 100 | 1.91761145244e-19 | 2.30363076084e-274 |

![Top row shows common logs of distances on separate vertical scales. Bottom row compares absolute errors before and after adding a term. Lines join evaluated points.](../files/lswt-finite-brackets/zeros.png)

**Controls and convergence.**

- At $(180,14,3,6,6)$, $(300,32,6,12,11)$ and $(480,55,11,23,22)$ I recomputed the previous 32 points near degeneracy and 22 ordinary magnetization points. All three enclosures intersect pairwise at all 54 points and each intersects the earlier numerical integration interval. Maximum internal radii by setting are below `7.44e-7`, `1.39e-12` and `3.97e-22`. At $S=1/2,\ g=0$ the result agrees with $1-\Gamma(1/4)^4/(8\pi^3)$.
- I also integrated in the original $x$ coordinate at $e=0.5,0.125,0.01,0.0001$ with 45 and 70 decimal digits. Across 40 moments the two quadratures and the recurrence centre differed by less than `3.53e-45`. This is a numerical diagnostic. For 42 checks on $\Phi$ I summed positive terms directly through $n=220$ and bounded the rest by multiplying the remaining total of $a_n$ by the other factor at index 221. All passed.
- For $e=10^{-k}$, $k=2,4,6,8,12,16,20$, errors decreased with the additional term at all 14 points across both sides and increased on reversing its sign. At $e=0.01$ absolute error on the left changed from `2.17e-6` to `2.36e-8` and on the right from `1.06e-6` to `2.01e-7`.

**Attachments and reproduction.** `moments.py` computes rational tail coefficients and `series.py` bounds both sides. `symbolic.py` produces `coefficients.csv`. Multiply its four coefficient columns by $L^2,L,1,\pi^2$, sum and divide by $\pi^2$ for the coefficient of $\delta_N$ at each order. `roots.py` generates the bracket table. `audit.py` produces the comparison with prior data `comparison.csv`, single integrals `mixed.csv`, tail sums `sums.csv` and correction tests `next.csv`. `plot.py` draws `zeros.png` using centres only. `claim.json` replays only the mixed-moment algebra with $e=h/k$ and discrete point masses as controls.

In the attachment directory keep the previous study as a sibling. I used Python 3.12.3, python-flint 0.9.0 (FLINT 3.6.0), SymPy 1.13.1, mpmath 1.3.0, Pillow 10.2.0 and the DejaVu fonts bundled with Matplotlib. Rerunning reproduced the 6 numerical tables and figure byte for byte.

```sh
python -B symbolic.py out 64
python -B roots.py out
python -B audit.py ../lswt-half-expansion out
python -B plot.py out out/zeros.png
```

## Uncertainties

- The analytical bounds concern the linear spin-wave integrals. Numerical inclusion also depends on FLINT ball arithmetic and the implementation. Cross-checks against prior quadrature share the physical model and some special-function software. I have neither formally verified the software nor proved convergence of the infinite logarithmic series on the left.
- At a loss of $S$ the dilute-boson approximation itself becomes unreliable. This work does not locate true ground-state order, identify a spin liquid or determine the width between phases. Many-body phase assessment requires specialist judgment.

## Open problems

Write the coefficient of order $n$ as $(A_nL^2+B_nL+C_n+D_n\pi^2)/\pi^2$. I find $A_n=4D_n$ for $1\le n\le64$. Does the relation hold at every positive order?
