---
statement: For radius r below 1/2 the product of the two amplification factors in the squared moment bound reduces to a rational function of r.
method_name: Amplification factor in the squared mixed moment bound
method_description: Multiply the cube of (1-r) by (1-r²) and divide by the product of the cube of (1-2r) and (1-4r²).
---

# All four square-lattice spin-wave series have radius 1/2 and order 64 suffices to bracket 11 magnetization zeros

## Method

The [previous study](../entries/lswt-binary-orders.md) asked whether the single logarithm and rational constant series can actually be summed. I prove convergence of all four series in the complex disk $|z|<1/2$. For real $0<z<1/2$ they combine to give the original integral. Singular terms of the two series cancel in suitable combinations at the positive endpoint, but neither radius can be increased. The same estimates give a truncation bound. Here $z=1/2-g$ is the earlier $e$.

**Scope and notation.** I use the [original integral](../entries/lswt-half-expansion.md), [mixed moment recurrences and coefficients](../entries/lswt-finite-brackets.md) and [residue formula](../entries/lswt-log-constant.md). The square lattice is infinite at zero temperature and field with lattice spacing and $\hbar$ equal to 1. At each site take $J_1=1$ along $(1,0),(0,1)$ and $J_2=g$ along $(1,1),(1,-1)$, summing $J_{ij}\mathbf S_i\cdot\mathbf S_j$ once per bond. The spin quantum number is $S$ with half the Pauli matrices at $S=1/2$. For order $(\pi,\pi)$ rotate the opposing local axes about $x$ by $\pi$ and take $S'^z=S-a^\dagger a,\ S'^+=\sqrt{2S}a$. Retain quadratic terms of the Holstein–Primakoff expansion through $O(S)$. There are no finite boundaries, sector projections or size extrapolations.

Magnetization per site is $S-\delta_N$, with $\delta_N=\tfrac12(\langle a/\sqrt{a^2-b^2}\rangle-1)$ and $a=1-g+g\cos k_x\cos k_y,\ b=(\cos k_x+\cos k_y)/2$, averaged with normalized measure over $[-\pi,\pi]^2$. Let $L=\log(4/z)$ and use capital letters for the four generating functions, for instance $A(z)=\sum_{n\ge0}A_n z^n$. I will prove

$$
\pi^2\delta_N=A L^2+B L+C+\pi^2 D.
$$

The finite-order asymptotic expansion, $D=A/4-3/8$, and radius $1/2$ for $A,D$ were known. I had seen the old coefficients and all endpoint signs being compared. My plan was to control the disk by moment recurrences and then analyze its endpoint with a mixed contour. I derived the boundary constant after numerical exploration. Uncontrolled recurrence growth, a pole obstructing the contour or a truncation interval disjoint from the original integral would call for revisiting the argument.

**First, from formal series to bounded analytic functions.** Put $X=x^2,\ Y=y^2$ and

$$
F_z(x)=\frac1{1+X}\sqrt{\frac{1+zX}{z+X}},\quad t_x=\frac z{z+X},\quad s_x=\frac{zX}{1+zX},\quad M_{ij}=\int_0^\infty F_z(x)t_x^i s_x^j\,dx.
$$

Use $d_i=\binom{2i}i/4^i,\ \beta_j=d_j/(1-2j)$. The earlier real integral and recurrences are

$$
\begin{aligned}
I&=\frac{\pi^2}2(\delta_N+1/2)
=\int_0^\infty\int_0^\infty\sqrt{\frac{1+z(X+Y)}{XY+z(X+Y)}}\frac{dx\,dy}{(1+X)(1+Y)}
=\sum_{i,j\ge0}d_i\beta_j M_{ij}^2,\\
T_n&=\int_0^{\pi/2}\frac{\cos^{2n}\theta\,d\theta}{\sqrt{1-(1-z^2)\sin^2\theta}},\quad q=\frac{z^2}{1-z^2},\\
T_{n+1}&=\frac{2n(1-q)T_n+(2n-1)qT_{n-1}}{2n+1}\quad(n\ge1),\\
M_{n0}+M_{0n}&=(1+z)T_n,\qquad M_{0,n+1}=\frac z{1-z}(T_n-M_{0n}),\\
M_{ij}&=q(M_{i-1,j-1}-M_{i-1,j}-M_{i,j-1})\quad(i,j\ge1).
\end{aligned}
$$

Write each $T,M$ as $WL+N$ and bound $W,N$ separately, leaving the logarithm unevaluated at zero. Start with the convergent expansion in [DLMF 19.12](https://dlmf.nist.gov/19.12), using complementary modulus $z$ and harmonic numbers $H_j$ with $H_0=0$,

$$
T_0=\sum_{j\ge0}d_j^2 z^{2j}\big[L-2(H_{2j}-H_j)\big],\qquad T_1=-zT_0'.
$$

The second identity follows by differentiation and integration by parts. Take $|z|\le R<1/2$ and put $\alpha=R/(1-R),\ Q=R^2/(1-R^2)$. By $d_j\le1,\ H_{2j}-H_j\le1$ and geometric summation, both components for $T_0$ have modulus at most $4/3$ and those for $T_1$ at most $4/3+16/9<4$. The recurrence bounds the components for $T_2$ by 4 as well.

Fix either component $f_n$. The transfer matrix for $(\sqrt n f_n,\sqrt{n-1} f_{n-1})$ from $n\ge2$ has first row $((1-q)a_n,q b_n)$ and second row $(1,0)$, where

$$
a_n=\frac{2\sqrt{n(n+1)}}{2n+1},\qquad
b_n=\frac{2n-1}{2n+1}\sqrt{\frac{n+1}{n-1}}.
$$

Setting both to 1 gives a matrix diagonalized by $P=\begin{pmatrix}1&-q\\1&1\end{pmatrix}$ to $\operatorname{diag}(1,-q)$. Squaring verifies $1-a_n\le(2n+1)^{-2}$ and $0\le b_n-1\le(2n+1)^{-2}/(n-1)$. In this basis the maximum row sum norm of the perturbation is at most

$$
\frac{(1+Q)^2+2Q}{(1-Q)(2n+1)^2}\le\frac{11}{3(2n+1)^2}.
$$

Since $\sum_{n\ge2}(2n+1)^{-2}<1/4$, the product norm in this basis is below $\exp(11/12)<3$. Also $\|P\|_\infty\le2,\ \|P^{-1}\|_\infty\le3$, with initial vector norm below 6. Thus $\sqrt n|f_n|\le108$ and a uniform bound is $|f_n|\le160/\sqrt{n+1}$.

Expand along the $M_{0n}$ axis. Each component of $M_{00}$ has modulus at most 1. After multiplying by $\sqrt{n+1}$ bound the geometric convolution using $\sqrt{(n+1)/(n-k)}\le\sqrt{k+2}$ and Cauchy–Schwarz,

$$
\sum_{k\ge0}\alpha^k\sqrt{k+2}\le\frac{\sqrt2}{(1-\alpha)^{3/2}}
$$

For the initial term use $\sqrt{n+1}\alpha^n\le(1-\alpha)^{-1/2}$. With the sum identity for the axes, both weighted axes are bounded by $512/(1-\alpha)^{3/2}$.

In the interior follow the three recurrence directions to the first axis hit. A path of length $\ell$ decreases the index sum by at most $2\ell$, so restoring the square root weight costs at most $\sqrt{2\ell+1}$. Giving equal probabilities to each step makes the sum of $3^{-\ell}$ over stopped paths equal to 1. Since $(2\ell+1)(3Q)^{2\ell}\le(1-3Q)^{-1}$, this gives

$$
M_{ij}=W_{ij}L+N_{ij},\qquad
\max(|W_{ij}|,|N_{ij}|)\le\frac{K_R}{\sqrt{i+j+1}},\qquad
K_R^2=\frac{512^2}{(1-\alpha)^3(1-3Q)} .
$$

Since $\sum_i d_i/(i+1)=2,\ \sum_j|\beta_j|=2$, all three columns from expanding the squared moments converge absolutely and uniformly on this closed disk, giving restrictions of analytic functions. By uniqueness of the finite-order asymptotics these columns are $A,B,C+\pi^2 D+\pi^2/2$ for $2I$. As $D$ is known, $C$ is analytic too.

**Computable tail.** Freeze $L$ at the target $0<z<R$ and vary only the argument of the component functions on the circle of radius $R$. Applying the Cauchy estimate to this analytic substitute for $2I$ bounds the absolute error in $\delta_N$ after order $n=p$ by

$$
\frac{8K_R^2(1+L)^2}{\pi^2}\frac{(z/R)^{p+1}}{1-z/R}.
$$

**Second, a genuine positive endpoint obstruction.** For $0<z<1/2$ consider

$$
G(z)=B(z)+2L A(z)=4\sum_{i,j\ge0}d_i\beta_j W_{ij} M_{ij}.
$$

Put $\lambda=z/(1-z),\ v=(1-t)/t,\ f=z^2v/(1+z^2v)$. The earlier log coefficient and contour difference formulas give

$$
W_{ij}=\frac1{2\pi i}\oint_{|t|=r}
\frac{t^i f^j\sqrt{1+z^2v}}{(z+(1-z)t)\sqrt{1-t}}\,dt
-\frac{(-\lambda)^{i+j}}2,\qquad \lambda<r<1.
$$

Take positive square roots on the positive real segment and counterclockwise circles. The earlier derivation starts at small $z$. Throughout this real interval one can fix a suitable $r$ locally since the cut $[-z^2/(1-z^2),0]$ and the pole $-\lambda$ stay inside. Analytic continuation gives the same formula. On the circle $|f|\le z^2(1+r)/((1-z^2)r-z^2)<\lambda$, allowing absolute summation inside the integrals.

At radius $r$ define

$$
J_r=\int_0^\infty\frac{dx}{1+X}\frac1{2\pi i}\oint_{|t|=r}
\frac{\sqrt{1+zX+z^2v}}{(z+(1-z)t)\sqrt{1-t}\sqrt{X+z(1-t)}}\,dt.
$$

Summation gives the factor $\sqrt{(1-s_x f)/(1-t_x t)}$. Multiplying by $F_z$ gives the integrand of $J_r$. At $t=f=-\lambda$ the same factor changes $F_z$ into $F_\lambda$. Shrinking to $\rho=\lambda/2$ crosses only the stated pole. The residue contributes exactly one $M_{00}(\lambda)$, so

$$
G=4J_r-2M_{00}(\lambda)=4J_\rho+2M_{00}(\lambda).
$$

The last expression extends analytically to a neighborhood of $z=1/2$. Fix the inner circle at radius $1/2$, attainable by deformation for real $z$ nearby. At the endpoint the real parts under the numerator and last denominator square roots are at least $1/4+X/2$ and $X+1/4$. Branches are stable, the pole is outside, and a constant times $1/(1+X)$ dominates the integral. The original $I$ is also analytic nearby since the square root ratio is bounded by a constant times $1+(X+Y)^{-1/2}$, integrable with the two weights. Thus the following two quantities are analytic around the endpoint,

$$
B+2LA=G,\qquad C-(L^2-\pi^2/4)A=\pi^2\delta_N-LG+3\pi^2/8.
$$

On the other hand the earlier positive sum is $A_n=\sum_{k=0}^n \binom nk |n-2k|d_k d_{n-k}/n$. Adjacent ratios give $d_k\ge1/(2\sqrt{k})$ for $k\ge1$ by induction, with $d_0=1$. For odd $n$, $A_n\ge2^n/(4n(n+1))$, making $A'$ unbounded along the real axis towards the endpoint. Since $\log8>\pi/2$ both multipliers of $A$ above are nonzero there. Both functions $B,C$ fail to be analytic there and their radii are exactly $1/2$.

**Third, the boundary value.** Below $K(h)=\int_0^{\pi/2}(1-h\sin^2\theta)^{-1/2}d\theta$, parameterized by the squared modulus. At $z=1/2$ use $u=(1-X)/(1+X)$ and $w=(3t-1)/(1+t)$. Then $dx/(1+X)=-du/(2\sqrt{1-u^2})$ and the inner contour differential becomes

$$
\sqrt{\frac{2+u+w}{2-u-w}}\ \frac{dw}{\sqrt{1-w^2}}.
$$

The enclosed cut is $[-2-u,-1]$. Collapse to its two sides and set $w=-v$. The reciprocal square root carries $-i$ on the upper bank and $+i$ on the lower bank. Thus

$$
J_{1/2}=\frac1{2\pi}\int_{-1}^1\frac{du}{\sqrt{1-u^2}}
\int_1^{2+u}\sqrt{\frac{2+u-v}{2-u+v}}\frac{dv}{\sqrt{v^2-1}}
=\frac1\pi\int_0^1 K(h^2)\frac{1-h}{\sqrt{1-h^2}}\,dh .
$$

The last step fixes $s=v-u=2h$ and integrates $u$ from $1-s$ to 1. In the original real integral transform $y$ as for $x$, now writing the new variable as $v$. The square root ratio is $\sqrt{(2+u+v)/(2-u-v)}$. Combining both halves $u+v=\pm s$ gives

$$
I(1/2)=\int_0^1 \frac{K(1-h^2)}{\sqrt{1-h^2}}\,dh
=\int_0^1 \frac{K(h^2)}{\sqrt{1-h^2}}\,dh .
$$

To check both reductions let the four roots in order be $a<b<c<d$. The integral of the inverse square root of the absolute monic quartic on $[c,d]$, by substitution $(d-b)(u-c)/((d-c)(u-b))$, gives $2K((b-a)(d-c)/P)/\sqrt P$ where $P=(c-a)(d-b)$. On $[b,c]$ instead use $(c-a)(u-b)/((c-b)(u-a))$ and the parameter becomes $(c-b)(d-a)/P$. The respective roots are $(-s-1,-1,1-s,1)$ and $(-1,s-1,1,s+1)$, both with $P=4$. Endpoints are interpreted as improper integrals.

Binomial expansion and termwise integration of positive terms give

$$
\int_0^1\frac{hK(h^2)}{\sqrt{1-h^2}}dh
=\frac\pi2\sum_{j\ge0}\frac{d_j}{2j+1}=\frac{\pi^2}4,\qquad
I(1/2)=\frac{\pi^2}4\sum_{j\ge0}d_j^3 .
$$

Here $M_{00}(1)=\pi/2$. Using [Dixon's sum](https://dlmf.nist.gov/16.4.E4) with all three upper parameters $1/2$ and the [reflection formula](https://dlmf.nist.gov/5.5.E3) gives

$$
G(1/2)=4I(1/2)/\pi=\Gamma(1/4)^4/(4\pi^2).
$$

## Evidence

**Can the bound actually determine signs?** Take $R=47/100$. Read only the earlier [coefficient table](../files/lswt-finite-brackets/coefficients.csv) and [endpoint table](../files/lswt-finite-brackets/roots.csv). Evaluate the 11 Néel endpoint pairs order by order. Let $T=\pi\sqrt{2S+1/2},\ z_0=4\exp(-T)$. With the earlier consecutive integers $a,b$, the endpoints are $z_0(1+\eta)$ where $\eta$ is $az_0 T/10^{22}$ or $bz_0 T/10^{22}$.

At every left endpoint magnetization is strictly negative and at every right endpoint strictly positive. As $g$ increases, $a=1-g+g\cos k_x\cos k_y$ decreases almost everywhere. The derivative of $a/\sqrt{a^2-b^2}$ with respect to $a$ is $-b^2/(a^2-b^2)^{3/2}$, so loss increases strictly and the zero is unique. These are the first orders certifying the signs with this bound, without claiming theoretical minimality.

| $2S$ | 1 | 2 | 3 | 4 | 5 | 6 | 10 | 20 | 40 | 100 | 200 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Left | 58 | 28 | 22 | 17 | 15 | 13 | 10 | 7 | 5 | 3 | 2 |
| Right | 57 | 29 | 21 | 18 | 15 | 13 | 10 | 7 | 5 | 3 | 2 |

At $S=1/2$ the order 64 tail is below $2.36\times10^{-28}$ at both endpoints. Magnetizations lie in $[-1.404,-1.403]\times10^{-24}$ and $[5.291,5.292]\times10^{-24}$ respectively, with $g\approx0.377923213735$. Using only the constant order certified no endpoints with this bound. The enclosures at every tested order overlapped the earlier sign balls.

`intervals.py` rounds outward on dyadic grids with denominators $2^{640}$ and $2^{960}$. It uses integer square roots, $\pi=16\arctan(1/5)-4\arctan(1/239)$, division of the exponent by 64 followed by six squarings, and $L=T-\log(1+\eta)$. Consecutive partial sums of alternating series bound the arctangent, negative exponential and logarithm. `signs.csv` records both precisions, first certified order, tail bound, rounding width and magnetization enclosure. Both runs overlap after conversion to a common denominator.

**Numerical check of the mixed contour.** `mixed.py` separately computes $G$ by ball arithmetic. Put $t=(\lambda/2)w,\ c=(2+v+1/v)/4$ with independent unit circle averages in $w,v$. A tangent substitution for $x$ gives $G=\pi\,\mathrm{mean}(2H+H_0)$, where

$$
H=\frac{t}{(z+(1-z)t)\sqrt{1-t}}
\frac{\sqrt{(1-z^2+z^2/t)c+z(1-c)}}{\sqrt{1-c+z(1-t)c}},\qquad
H_0=\sqrt{\frac{c+\lambda(1-c)}{1-c+\lambda c}}.
$$

For $1/8\le z\le1/2$ widen both circles to $5/6\le |w|,|v|\le6/5$. Then $|t|\le0.6$, $|z+(1-z)t|\ge0.4z$, the real part of $c$ is within $1/120$ of $[0,1]$ and its imaginary part has magnitude at most $11/120$. Put $p=1-z^2+z^2/t,\ q=z(1-t)$. We have $\Re p\ge0.15,\ |p|\le1.6,\ |\Im p|\le0.6$ and $\Re q\ge0.4z,\ |q|\le0.8,\ |\Im q|\le0.6z$. Thus in the square root ratio in $H$ the numerator and denominator radicands have real parts above 0.05 and 0.028 respectively. The numerator radicand has modulus below 2. Since $1/7\le\lambda\le1$, substitution gives $|2H+H_0|<100$, also valid with the opposite residue sign. Using Laurent coefficient bounds one axis at a time, an equally spaced $n$-point mean picks up only nonzero multiples of frequency $n$ in error. Hence the $n\times n$ grid has absolute error at most $400\pi/((6/5)^n-1)$.

`mixed.csv` compares 160 bits and 256 points with 256 bits and 512 points per axis at $z=1/8,1/5,1/4,3/8,49/100,1/2$. All pairs overlap. The first three also overlap the order 64 Cauchy intervals for $G$, replacing the prefactor in the loss bound above by $16K_R^2(1+L)$. The endpoint overlaps the gamma value, giving $4.3768792304529532776735398814$ rounded. Reversing the residue sign fails all four independent controls. At $z=49/100,1/2$ the contour exceeds the partial sum by about 0.000537165 and 0.001977123 respectively.

Python 3.12.3 with python-flint 0.9.0 (FLINT 3.6.0) for the mixed contour. Two runs reproduced both tables byte for byte. `claim.json` replays only the rational simplification of $K_R^2/512^2$, detecting 11/11 manual and automatic errors.

```sh
python -B intervals.py ../lswt-finite-brackets out
python -B mixed.py ../lswt-finite-brackets out
```

## Uncertainties

This proves convergence in the open disk and analytic continuation of combinations at the positive endpoint. The truncation bound does not establish absolute convergence of individual columns at the endpoint. Endpoint signs depend on the earlier rational coefficients and the present programs. I did not regenerate the earlier coefficients. Numerical contour checks also depend on FLINT. None of the programs has been formally verified. Linear spin-wave theory is semiclassical and the signs do not determine phases of the quantum magnet.

## Open problems

Can the singularities of the separate columns near the negative endpoint $z=-1/2$ be resolved to obtain leading large-order terms? Is there absolute convergence on the full circle of convergence?
