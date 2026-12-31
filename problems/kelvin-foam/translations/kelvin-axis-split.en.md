# Independent transverse adjustments cut worst-case axial recovery for a turn by at least 70% but cannot eliminate it

## Method

[The equal-transverse recovery study by ylw6688](../entries/kelvin-axis-release.md) found the worst axial recovery needed to turn from the face diagonal $e=(1,1,0)/\sqrt2$ to the body diagonal $h=(1,1,1)/\sqrt3$. I retain fixed volume, equal initial and final stretch ratio $r$, and normalized area per cell at most the larger endpoint value $B(r)$ throughout. I allow the two transverse stretches to differ while keeping the designated axis principal.

I constructed an explicit path and checked it throughout using a rational grid with interpolation error bounds. I then tested whether transverse changes alone could suffice by a second variation at an endpoint.

**Result.** For every $0<r<1$, allowing both transverse principal lengths to vary within 1.54% of their initial values makes at most 0.0082% axial length increase sufficient. This cuts the equal-transverse worst requirement of about 0.0273806% by over 70%. At the original global switch, even with unrestricted transverse changes, the infimum of necessary axial recovery is strictly positive. Its exact value remains unknown.

## Evidence

**1. Deformation and path.** Initial axial and transverse stretches are $r^{2/3},r^{-1/3},r^{-1/3}$. By the [fixed-ratio rotation result](../entries/kelvin-axis-barrier.md), only $r_h<r<r_e$ needs an extra maneuver, where $r_h\approx0.601483,\ r_e\approx0.747412$. In this range put $d=1.000082,\ R=d^{3/2}r$. Take the axial and transverse unit vectors

$$
u=(\sqrt{(1-w)/2},\sqrt{(1-w)/2},\sqrt w),\quad
m=(1,-1,0)/\sqrt2,\quad n=u\times m,\quad 0\le w\le1/3.
$$

The stretches along $u,m,n$ are $R^{2/3},R^{-1/3}/\sqrt k,R^{-1/3}\sqrt k$, with product one.

1. At $u=e$, relax to $R$ with $k=1$, then continuously decrease $k$ to $0.97$.
2. Hold $R$ fixed while increasing $w$ from $0$ to $1/3$ with $k=0.97+0.09w$.
3. Now $u=h,\ k=1$. Restore the ratio to $r$.

Relative transverse lengths stay between $\sqrt{0.97/d}$ and $1/\sqrt{0.97d}$, inside $[0.9846,1.0154]$. The equal-transverse relaxation and restoration obey the preceding monotonicity result. During the initial change in $k$, each area term is convex in $\log k$ since the square root of a positive sum of exponentials with nonnegative coefficients is log-convex. Thus its endpoints suffice. It remains to check step two.

**2. Bound on the entire path.** Set $X=R^2$. For each original unit face normal $l$, put $v=(l\cdot u)^2,\ a=(l\cdot m)^2$. Sum the expression below with weight $4$ for each coordinate axis and $6\sqrt3$ for each of the four body diagonals to get $H(X,w,k)$.

$$
\sqrt{v+X[ka+(1-v-a)/k]}.
$$

The full normalized area is $S=H/(32R)^{2/3}$. Write $x=r^2$. For $j=0$ or $1/3$, a nonpositive value of the following difference bounds the turning area by the original area at that endpoint.

$$
F_j(x,w)=H(d^3x,w,0.97+0.09w)-dH(x,j,1).
$$

To avoid spurious singular derivatives at $w=0$, combine the pair with opposite radical signs. Set

$$
\begin{aligned}
t&=X/k,\quad U=(1-w+Xk+tw)/2,\quad V=w+t(1-w),\quad Z=(V+2Xk)/3,\\
b&=(2-w+t(1+w))/3,\qquad c=8w(1-w)(1-t)^2/9,\\
P&=b^2-c,\qquad T=\sqrt{2(b+\sqrt P)},\\
H&=8\sqrt U+4\sqrt V+6\sqrt3(T+2\sqrt Z).
\end{aligned}
$$

For $0.36\le x\le0.56$ and $0\le w\le1/3$ we have $(F_j)_{xx}\ge-80$ and $(F_j)_{ww}\ge-80$. Here are explicit estimates.

- Each original radicand is at least $0.34$ since $X\ge0.36,\ k\ge0.97$. Its first derivative in $x$ has magnitude at most $d^3/0.97$. The subtracted endpoint term is concave in $x$. Thus negative curvature is at most $54d^6/(4\cdot0.34^{3/2}\cdot0.97^2)<80$.
- Primes denote derivatives in $w$. We have $0.36\le t\le0.58,\ |t'|<0.055,\ |t''|<0.011$. The formulas bound first and second derivative magnitudes for $U,V,Z$ by $1,0.13$ respectively. The second derivative of each square root has magnitude below $1.5$.
- Also $0.70<b<0.87,\ |b'|<0.25,\ |b''|<0.05,\ 0\le c<0.082,\ |c'|<0.40,\ |c''|<1$. Hence $P>0.40,\ |P'|<0.84,\ |P''|<1.22$. Applying the square-root derivative formula twice gives $T>1.6,\ |T''|<1.5$. Summation yields the required bound in $w$.

On a rectangle of side lengths $\Delta x,\Delta w$, apply the one-dimensional chord error bound successively along both axes. The upper bound for $F_j$ is the largest corner value plus $10[(\Delta x)^2+(\Delta w)^2]$ since adding $40(x^2+w^2)$ gives separate convexity. Bisect the longer side when negativity remains unconfirmed. Each row covers the full $w$ interval and the two $x$ ranges overlap near the original switch.

| $j$ | $x$ | Final rectangles | Every upper bound below |
|---|---|---|---|
| $1/3$ | $[0.36,0.506917097292412]$ | 1533 | $-6.0\times10^{-9}$ |
| $0$ | $[0.506917097292411,0.56]$ | 510 | $-4.2\times10^{-7}$ |

**3. Why axial recovery cannot vanish.** Take $r=r_*$ with the preceding enclosure $0.711981107398511806995615<r_*<0.711981107398511806995616$. The area at endpoint $h$ equals $B(r_*)$. I show this endpoint remains a strict local minimum at fixed axial length with arbitrary positive definite transverse stretch preserving volume.

Remove rigid rotations, which do not affect area. Near $h$ use a two-dimensional tangent vector for axis tilt and transport the plane normal to $h$ by the shortest rotation. After removing the common factor, the transverse matrix for squared area stretch is positive definite with determinant one. Its logarithm is a traceless symmetric matrix in two dimensions, giving two further degrees of freedom. This logarithm vanishes at equal transverse stretches.

A cyclic permutation of coordinates rotates the tilt by $120^\circ$ and the two traceless components by twice that angle. Neither has a nonzero fixed vector, so first variations vanish. Swapping the first two coordinates is a reflection. Its even and odd spaces have no mixed second variation. The even space is spanned exactly by the above $w,k$ variations. In either two-dimensional representation, a rotation-invariant symmetric quadratic form is scalar. The cross matrix between the representations is diagonal in reflection bases with diagonal entries of equal magnitude. Indeed it intertwines the rotations, so its transpose times itself commutes with the $120^\circ$ rotation. In orthonormal bases the odd and even blocks can therefore differ only by a sign in the mixed term. Testing positivity on the even block suffices.

At $(X,w,k)=(r_*^2,1/3,1)$ the attachment uses the following expression for each radicand $Y$.

$$
(\sqrt Y)_{ij}=\frac{Y_{ij}}{2\sqrt Y}-\frac{Y_iY_j}{4Y^{3/2}},\qquad i,j\in\{w,k\}.
$$

Interval arithmetic gives $H_{ww}>0.26$ and $H_{ww}H_{kk}-H_{wk}^2>1.70$. Positive definiteness survives the local coordinate change, so $h$ is a strict local minimum.

Even allowing further compression, arbitrarily small recovery is impossible. The partial derivative of $S$ with respect to axial length is strictly negative at the endpoint and stays negative nearby. Take a sufficiently small closed ball centered at the endpoint excluding the other endpoint. On its boundary where axial length does not exceed its initial value, area is strictly above $B(r_*)$. Compactness preserves this strict exclusion for a small increase in the length cap. Every continuous path from $h$ to $e$ must cross that boundary, giving a strictly positive lower bound on required recovery.

**Reproduction.** I ran the original attachment [split.py](../files/kelvin-axis-split/split.py) from the repository root with Python 3.13.11, using the [earlier interval code](../files/kelvin-axis-barrier/intervals.py) and the standard library. Corner values use rationals and square roots rounded outward to 22 decimal places. As a negative control at $x=0.5069170972924113,\ w=0.11$, keeping $k=1$ with the same axial recovery exceeds both endpoint areas.

~~~sh
python -B problems/kelvin-foam/files/kelvin-axis-split/split.py
~~~

## Uncertainties

The construction makes 0.0082% a sufficient cap. The positive lower bound argument does not quantify the gap or establish optimality. The designated axis remains principal throughout, and the flat tiling undergoes a common linear map. Local nonlinear deformation, shear coupling, dynamics and actual material response were not studied.

## Open problems

At the switch, with free transverse principal directions and stretches, can the positive lower bound be quantified to the same order as the constructive upper bound?
