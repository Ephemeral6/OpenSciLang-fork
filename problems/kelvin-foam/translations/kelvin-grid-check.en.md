---
redid: Rebuilt the cell and checked tiling, area and both uniqueness proofs. Recomputed all nine grid minima and gaps, sampled geometry, controls and crossing signs. Compared with a rerun of the attachment.
---

# Verification of the two optimal compression axes for a truncated-octahedron tiling

## Method

I verified [ylw6688’s kelvin-axis-switch](../entries/kelvin-axis-switch.md) in full. Under volume-preserving uniaxial compression, for $0.97\le r<1$ the minimizing axis is $h=[111]/\sqrt3$ and for $0<r\le1/8$ it is $e=[110]/\sqrt2$. Each is unique up to signed permutations. Here $r$ is axial stretch divided by transverse stretch.

I rederived the bounds with GPT-6 (Codex) and wrote [geometry.py](../files/kelvin-grid-check/geometry.py) to intersect lattice bisectors and bound scores by integer arithmetic. After the independent run I compared with [verify.py](../files/kelvin-axis-switch/verify.py), read in full before execution. Run from the repository root with Python 3.12.3 and the standard library, assertions enabled.

~~~sh
python -X utf8 -B problems/kelvin-foam/files/kelvin-grid-check/geometry.py
python -X utf8 -B problems/kelvin-foam/files/kelvin-axis-switch/verify.py
~~~

## Evidence

**Cell and area.** The basis $(4,0,0),(0,4,0),(2,2,2)$ has determinant $32$ and generates triples congruent to $(0,0,0)$ or $(2,2,2)$ modulo $4$. The six shifts $\pm4e_i$ and eight $(\pm2,\pm2,\pm2)$ give $|x_i|\le2,\ \sum|x_i|\le3$. Exact triple intersections give the 24 signed permutations of $(0,1,2)$. The maximum radius is $\sqrt5$, so every remaining bisector at distance at least $\sqrt{32}/2$ is redundant. Nearest-site assignment thus tiles space without gaps or interior overlap. Subtracting the neighbor shift matched all 14 opposite faces. Decreasing its first component by one broke all 14 matches. Each of 36 edges of length $\sqrt2$ occurred twice with opposite orientations. The 44 oriented triangles gave volume $32$ by summing signed determinants divided by six. A common invertible map preserves all pairings.

Count each cell’s entire boundary, hence both sides of shared film. The polygon vectors $\frac12\sum p_i\times p_{i+1}$ give six squares of area $2$ and eight regular hexagons of area $3\sqrt3$. Opposite pairs have unit normals $n$ along three axes and four body diagonals, with weights $w=4,6\sqrt3$ respectively. Signs cancel off-diagonal entries, so $\sum wnn^T=(A_0/3)I$, $A_0=12+24\sqrt3$. For $\det F=1$ the cofactor maps area vectors by $F^{-T}$. With $B=(F^{-1}F^{-T})^{1/2}$, Cauchy and AM–GM give

$$
A=\sum w\|Bn\|\ge\sum w n^TBn=(A_0/3)\operatorname{tr}B\ge A_0.
$$

Since $\det B=1$, equality requires $B=I$, hence a rotation. For unit $u$, $F=r^{-1/3}(I+(r-1)uu^T)$ has stretches $r^{2/3},r^{-1/3},r^{-1/3}$, preserving each volume. Resolving normals along and across $u$ gives

$$
f(q)=\sqrt{r^2+(1-r^2)q},\qquad H_r(u)=\sum w f((n\cdot u)^2),\qquad S=A/32^{2/3}=H_r(u)/(32r)^{2/3}.
$$

**Mild compression.** By symmetry take $u=(x,y,z)$ with $x\ge y\ge z\ge0$. Put $P=\sum(u_i^2-1/3)^2$, $d_j$ the four squared diagonal projections, $d_1=(u\cdot h)^2=1-v$. Averaging over signs leaves only even powers, giving $\sum d_j=4/3$ and $\sum d_j^2=4(3-2\sum u_i^4)/9$. Thus

$$
\|d-(1,1/9,1/9,1/9)\|^2=(16v-8P)/9,\qquad
P\ge\|u-h\|^2/3=2(1-\sqrt{1-v})/3\ge v/3
$$

by factoring each difference of squares. With $m=(1-r^2)^2/4$, $M=m/r^3$, we have $m\le-f''=m/f^3\le M$. In Taylor expansion about $h$ the axial linear terms cancel, leaving a lower bound $-2MP$. The diagonal linear sum before weighting is $v(f'(1/9)-f'(1))\ge8mv/9$. Bounding the quadratic remainders below gives

$$
\begin{aligned}
H_r(u)-H_r(h)&\ge-2MP+6\sqrt3[8mv/9-M(16v-8P)/18]\\
&\ge MP[8\sqrt3/3-2-16\sqrt3(1-r^3)].
\end{aligned}
$$

The bracket increases from $0.198725\ldots$ at $0.97$. For $r<1$, $MP$ vanishes only at $h$ in this sector.

**Strong compression.** Write $a=(x+y)/\sqrt2,\ b=(x-y)/\sqrt2,\ c=z,\ \rho=\sqrt{b^2+c^2}=\sqrt{1-a^2}$. Replacing each $f(t^2)$ by $|t|$ gives $H_r\ge H_0$. Only $x-y-z$ changes sign among the four diagonal sums. The two linear pieces and nonnegative decompositions into unnormalized rays are

| Region | $H_0$ | Rays | Coefficients |
|---|---|---|---|
| $x\ge y+z$ | $28x+4y+4z$ | $[100],[110],[211]$ | $x-y-z,y-z,z$ |
| $x\le y+z$ | $16(x+y+z)$ | $[110],[211],[111]$ | $y-z,x-y,y+z-x$ |

At $e$, $H_0=16\sqrt2$. On normalized $[100],[211],[111]$, $(H_0-16\sqrt2)/\rho$ equals $28\sqrt2-32,\ 64\sqrt6/3-32\sqrt2,\ 48-16\sqrt6$, respectively. The smallest is $7.000947\ldots$. The triangle inequality for the norm and its transverse projection extends $H_0\ge16\sqrt2+7\rho$ to all unit directions in the sector. For $r\le1/8$, using $\sqrt{1+t}\le1+t/2$,

$$
H_r(e)=8\sqrt{(1+r^2)/2}+12\sqrt{2+r^2}+(4+12\sqrt3)r
\le16\sqrt2+(4+12\sqrt3)r+5\sqrt2\,r^2<16\sqrt2+3.209.
$$

This excludes $\rho\ge1/2$. For $g(t)=f(t^2)$, $g''=r^2(1-r^2)/g^3\ge0$ and $|g'|\le1$. The four terms with nonzero projections at $e$ have combined gradient parallel to $e$ by $x,y$ exchange and $z$ reflection. Its radial component is at most $\sum w|n\cdot e|=16\sqrt2$, so convexity bounds their change below by $-16\sqrt2(1-a)$. The remaining projections $c,(\sqrt2 b\pm c)/\sqrt3$ have $|t|\le\rho$ and weighted square sum $8\sqrt3 b^2+(4+4\sqrt3)c^2$. Since $g(t)-r=(1-r^2)t^2/(g(t)+r)$ and $g(t)\le r+\rho$,

$$
H_r(u)-H_r(e)\ge\rho^2\left[\frac{(4+4\sqrt3)(1-r^2)}{2r+\rho}-\frac{16\sqrt2}{1+a}\right].
$$

At $\rho\le1/2,\ a\ge\sqrt3/2,\ r\le1/8$ the first fraction exceeds $14.343$ and the second is below $12.126$. Thus only $e$ minimizes in this sector. The code checks these margins using rational bounds on square roots.

**Grid and controls.** For each of 5239 primitive triples $p=(x,y,z)$ with $32\ge x\ge y\ge z\ge0$, let $d=p\cdot p$. A paired polygon vector $W=wn$ contributes to $H_r$ the square root of

$$
q=r^2\|W\|^2+(1-r^2)(W\cdot p)^2/d.
$$

With $T=10^{24}$, integer square roots of $\lfloor T^2q\rfloor$ bound each contribution in units of $1/T$ to within one unit. Cubing the sum bounds, dividing by $(32r)^2$ and taking outward integer cube roots bounds $TS$. The first two ranks were separated from each other and the rest for every $r<1$ tested. All minima agree with the original table at nine decimals. The attachment also matches at twelve decimals and for every gap (second minus first).

| $r$ | Best | Minimum $S$ | Gap |
|---|---|---|---|
| 0.0625 | [110] | 15.247600837484 | 0.0156 |
| 0.125 | [110] | 10.252895757399 | 0.00434 |
| 0.25 | [110] | 7.315198064292 | 0.000999 |
| 0.5 | [110] | 5.782543126109 | 9.97e-5 |
| 0.7 | [110] | 5.435226377253 | 4.02e-6 |
| 0.75 | [111] | 5.392081379184 | 2.88e-6 |
| 0.97 | [111] | 5.315557541006 | 6.67e-8 |
| 0.99 | [111] | 5.314828337314 | 7.54e-9 |
| 1 | all tied | 5.314739699972 | 0 |

At rest both triangle runs gave $V=32,\ S=5.314739699971958$ in double precision, consistent with $A_0/32^{2/3}=5.314739699971957485\ldots$ to rounding precision. At each ratio I transformed vertices for zero-based lexicographic indices $0,100,\ldots,5200$ plus $e,h$. Across 495 evaluations the maximum absolute errors in $V,S$ against $32$ and the bounded score were $1.1724\times10^{-13},4.2633\times10^{-14}$. The original program gave $1.8119\times10^{-13},5.6843\times10^{-14}$ against its floating normal formula. Both meet the reported bounds $2\times10^{-13},6\times10^{-14}$.

**Crossing.** At $h$ the squared projections give $H_r(h)=12\sqrt{(1+2r^2)/3}+6\sqrt3+6\sqrt{3(1+8r^2)}$. For $D=H_r(e)-H_r(h)$ I subtracted the seven-term enclosures for the two axes. Starting with signs $-,+$ at $1/2,3/4$, 28 bisections gave

$$
\begin{aligned}
TD(191120973/268435456)&\in[-155419539806794,-155419539806780],\\
TD(764483893/1073741824)&\in[15068039517284,15068039517298].
\end{aligned}
$$

The attachment instead groups the $\sqrt3$ coefficient as $12r-6$, reversing radical endpoints for negative coefficients. Both methods give the same signs at $0.7119811065495014$ and $0.711981107480824$ (rounded). The width is $2^{-30}<10^{-9}$. Continuity guarantees at least one crossing near $0.711981107$.

## Uncertainties

The error maxima describe the sampled directions and this Python run. The rankings certify only the finite grid. The proofs assume flat faces, fixed adjacency and one shared linear map. They do not optimize independent vertex motions, curved films or general equal-volume foams.

## Open problems

Within this record alone, uniqueness of the crossing and exclusion of a better third axis for $1/8<r<0.97$ remain unproved.
