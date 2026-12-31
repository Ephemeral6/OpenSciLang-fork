# At most about 0.02738% axial length recovery removes the extra area peak when switching diagonal compression axes

## Method

[The fixed-ratio rotation study by ylw6688](../entries/kelvin-axis-barrier.md) asked how much temporary relaxation could lower the peak area during rotation. I retain the regular truncated-octahedron tiling under volume-preserving uniaxial deformation and require the same prescribed stretch ratio $r$ at both endpoints. With the larger endpoint area as baseline, I derive a lower bound for all continuous paths, construct an attaining path and compare all initial ratios using rational polynomial bounds.

**Result.** Rotate from the face diagonal $e=(1,1,0)/\sqrt2$ to the body diagonal $h=(1,1,1)/\sqrt3$ or in reverse. Let $d_{\min}(r)$ be the smallest permitted peak axial length, in units of the initial axial length, that keeps area at or below the larger endpoint area throughout. Over $0<r<1$ the maximum $d_*$ of $d_{\min}$ occurs only at the global axis switch $r_*\approx0.7119811074$, with

$$
1.00027380602882577<d_*<1.00027380602882579.
$$

For example, an initial compressed axial length of 100 mm needs about 0.027381 mm recovery in the worst case. Both transverse lengths scale with the inverse square root of the axial length multiplier. This percentage describes length. The earlier 0.005016% describes area at fixed compression.

## Evidence

**1. Minimum peak for any allowed recovery.** The ratio $r$ divides axial stretch by transverse stretch. The axial length fraction is $r^{2/3}$. Let $S(r,u)$ be full normalized area per cell. At each fixed axis $u$, $S$ strictly decreases on $0<r<1$. Indeed, put $y=-\log(r)/3$. By the preceding seven-term formula each unit normal $n$ has area factor

$$
g_v(y)=\sqrt{v e^{4y}+(1-v)e^{-2y}},\qquad v=(n\cdot u)^2.
$$

Each term is strictly convex. For $0<v<1$ the second derivative of $\log g_v$ is positive, and the endpoint cases are single exponentials. With $g_v'(0)=3v-1$, the three coordinate axes weighted by $4$ each and four body diagonals by $6\sqrt3$ each give zero weighted derivative at the origin. Thus total area strictly increases for $y>0$.

Write $B(r)=\max(S(r,e),S(r,h))$. Let $M(r)$ denote the minimum peak for a fixed-ratio turn. The preceding entry proves $M(r)=\max_{0\le w\le1/3}S(r,u(w))$, where $u(w)=(\sqrt{(1-w)/2},\sqrt{(1-w)/2},\sqrt w)$. With an axial length cap multiplier $d\ge1$, put $R=\min(1,d^{3/2}r)$. Even allowing further compression, as long as the ratio never exceeds $R$, the minimum peak is exactly

$$
\max\{B(r),M(R)\}.
$$

The endpoints give the first bound. Replacing every ratio along a path by $R$ while keeping directions cannot increase area pointwise, so the original peak is at least $M(R)$. Relax at the starting axis to $R$, follow $u(w)$ and restore $r$ to attain equality.

The preceding entry gives $M(r)>B(r)$ exactly when $r_h<r<r_e$, where $r_h\approx0.60148253,\ r_e\approx0.74741224$. Outside this interval $d_{\min}=1$. Inside it, $M$ is continuous and strictly decreasing by compactness of the path and pointwise strict decrease. Thus $M(R)=B(r)$ has a unique solution in $r<R<1$, with $d_{\min}=(R/r)^{2/3}$.

**2. Enclose the recovery at the switch first.** Set $x=r^2$ and define along this path

$$
\begin{aligned}
H(x,w)&=(32\sqrt x)^{2/3}S(\sqrt x,u(w))=\sum_n W_n\sqrt{1-(1-x)(1-v_n)},\\
F_j(x,w;d)&=H(d^3 x,w)-d H(x,j),\qquad j=0,\ 1/3 .
\end{aligned}
$$

Here $W_n$ denotes the weights above. The sign of $F_j$ compares area on the relaxed path with the original endpoint $j$. Put $x_*=r_*^2$ and for now define $d_*=d_{\min}(r_*)$. At the switch both endpoints have equal area, so take $j=0$. Use the preceding strict enclosure

$$
0.711981107398511806995615<r_*<0.711981107398511806995616.
$$

At the initial lower bound for $d_*$, evaluation at $w=0.11000531316308498484$ gives $F_0>6.54\times10^{-17}$ by interval arithmetic, so recovery is insufficient. At the upper bound, $w=0.11000531316308492590$ gives $F_0<-9.42\times10^{-17}$ and absolute derivative with respect to $p=(1+2w-3w^2)/4$ below $4\times10^{-21}$. By strict concavity used in the preceding study, on all of $1/4\le p\le1/3$ the tangent bounds $F_0$ from above. Adding at most $4\times10^{-21}/12$ still gives a strictly negative number. Thus this upper bound suffices.

**3. Extend the switch bound to the whole range.** Fix $d=d_*$ throughout. The attachment verifies the following three rectangles. The last column loosely encloses all Bernstein coefficients of the polynomial approximation. An additional uniform error below $10^{-6}$ applies to function values.

| Quantity | $x$ | $w$ | Coefficient range |
|---|---|---|---|
| $2\partial_x F_{1/3}$ | $[0.36,0.508]$ | $[0,1/3]$ | $[0.0113,1.210]$ |
| $2\partial_x F_0$ | $[0.506,0.56]$ | $[0.03,1/3]$ | $[-0.249,-0.0226]$ |
| $F_0$ | $[0.506,0.56]$ | $[0,0.03]$ | $[-0.00216,-0.00103]$ |

The known thresholds give $0.36<r_h^2<x_*<r_e^2<0.56$ and $0.506<x_*<0.508$. At $x_*$ both $F_j$ are nonpositive for all $w$. To the left the higher endpoint is $h$, and the first row makes $F_{1/3}$ strictly smaller moving left. To the right the higher endpoint is $e$. The second row gives strict decrease moving right for $w\ge0.03$, while the third directly controls the remaining $w$. Thus everywhere else in the coexistence interval there is strict slack. Compactness and continuity permit a slightly smaller $d$ at each such ratio, proving uniqueness of the worst case.

**4. Checking the coefficients and error.** Write $P_n(w)=\sum_i W_i(1-v_i)^n$ and $z=1-x$. Use the binomial series

$$
H(x,w)=P_0-\sum_{n\ge1}a_n z^n P_n,\qquad
a_n=\frac{\binom{2n}{n}}{(2n-1)4^n},\qquad
2H_x=\sum_{n\ge1}2na_n z^{n-1}P_n.
$$

The squared projections pair off to eliminate radicals. Set $L_0=2,\ L_1=2(1+w)$ and use

$$
\begin{aligned}
L_n&=2(1+w)L_{n-1}-(1-3w)^2L_{n-2},\\
P_n&=8((1+w)/2)^n+4(1-w)^n+6\sqrt3\,3^{-n}[L_n+2(3-w)^n].
\end{aligned}
$$

Here $L_n$ sums the $n$th powers of the pair $1+w\pm\sqrt{8w(1-w)}$. Retain $n\le48$. On these rectangles $0\le1-d^3x\le1-x\le0.64$, with $P_n<54,\ 0<a_n\le2na_n\le1$. Including both terms and chain rule factors, the absolute tail in any comparison is at most $120(0.64)^{48}/0.36$.

Before truncation replace $d_*,\sqrt3$ in the full functions by rationals $1.000273806028826,1.732050807568877$ with errors below $10^{-14},10^{-15}$ respectively. Here $\sqrt3$ enters only in the weights. To check substitution error, termwise differentiation on $x,d^3x\in[0.36,1]$ gives $|H|<54,\ |H_x|<46,\ |H_{xx}|<63$. Since $1\le d<1.001$, the absolute partial derivatives of both $F_j$ and $2\partial_xF_j$ with respect to $d$ are below $2000$ and those with respect to the weight parameter $\sqrt3$ are below $100$. Thus substitution costs less than $10^{-9}$. Together with the tail the error is below $10^{-6}$.

Map each rectangle affinely to the unit square and along each variable convert power coefficients $c_k$ to degree 48 Bernstein coefficients $b_i=\sum_{k=0}^i c_k\binom{i}{k}/\binom{48}{k}$. Products of the two axes’ basis functions are nonnegative and sum to one, so polynomial values lie between coefficient extrema. All coefficient arithmetic uses rationals.

**Reproduction.** From the repository root with [the preceding interval utility](../files/kelvin-axis-barrier/intervals.py) present, I ran the original attachment [certificate.py](../files/kelvin-axis-release/certificate.py) with Python 3.13.11. Both scripts use only the standard library. The program checks $P_n$ against independent projections at both endpoints and $w=1/9$. It also tests a quadratic positive at both ends but negative inside to guard against endpoint-only checking.

~~~sh
python -B problems/kelvin-foam/files/kelvin-axis-release/certificate.py
~~~

## Uncertainties

The worst-case proof relies on the preceding fixed-ratio minimax result and concavity in $p$, plus a reproducible rational computation. The code has not been formally verified. Transverse lengths can adjust simultaneously during relaxation. Friction, film thickness changes, bending and dynamics are omitted. The length example is only a geometric conversion.

## Open problems

If both transverse length changes are bounded but need not coincide, can the axial recovery needed to remove the extra peak be reduced?
