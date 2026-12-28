# No index-6 lattice Voronoi tiling of the plane admits a unit-distance-free 6-coloring (proved)

## Method

In the parent record [hex-tiling-6color](../entries/hex-tiling-6color.md), a finite numerical scan over general 2D lattice Voronoi index-6 colorings found a near-miss $\rho \approx 0.99207650$ for HNF `(3,1,2)`. Using exact symbolic algebra in SymPy and 50-digit `mpmath`, this record gives a rigorous elementary proof across the entire reduced fundamental domain $\mathcal{F}=\{x+iy:0\le x\le 1/2,\,x^2+y^2\ge 1,\,y>0\}$ for **all 12 index-6 sublattices**: $\rho(x,y) = d_{\min}/D < 1$ holds strictly everywhere on $\mathcal{F}$, so no periodic 2D lattice Voronoi index-6 6-coloring exists regardless of lattice shape, scaling, or boundary assignment.

1. **Exact Voronoi vertices and diameter.** Up to scaling, rotation, and basis reduction, every 2D lattice is $\Lambda = \mathbb{Z}e_1+\mathbb{Z}e_2$ with $e_1=(1,0)$ and $e_2=(x,y)\in\mathcal{F}$. For $0<x<1/2$, the closed Voronoi cell $V_0$ of the origin is a centrally symmetric hexagon (limiting to a rectangle or symmetric hexagon on $x=0,1/2$) with 6 vertices $\pm V_A,\pm V_B,\pm V_C$:
   $$V_A=\left(\tfrac{1}{2},\,\frac{x^2-x+y^2}{2y}\right),\quad V_B=\left(x-\tfrac{1}{2},\,\frac{-x^2+x+y^2}{2y}\right),\quad V_C=\left(-\tfrac{1}{2},\,\frac{x^2-x+y^2}{2y}\right).$$
   SymPy confirms that all 6 vertices satisfy their perpendicular-bisector equations and lie on the circle $|v|=D/2$, with exact squared diameter
   $$D(x,y)^2 = \frac{(x^2+y^2)((x-1)^2+y^2)}{y^2}.$$
   Moreover, $\frac{\partial (D^2)}{\partial(y^2)} = 1 - \frac{x^2(1-x)^2}{y^4}$. On $\mathcal{F}$, $0\le x(1-x)\le 1/4$ and $y^2\ge 3/4$, so $\frac{x^2(1-x)^2}{y^4}\le 1/9 < 1$. Hence $D^2$ increases strictly with $y^2$ and reduces on the unit circle $x^2+y^2=1$ to $D^2 = \frac{2}{1+x}\ge \frac{4}{3}$ (attained at $A_2$: $(1/2,\sqrt{3}/2)$).

2. **Unified vertex-witness upper bound.** For any nonzero vector $w=(m,n)$ in a sublattice $L$, since $V_0$ and $V_0+w$ are closed convex polygons, any vertex pair $p,q\in V_0$ gives $d_{\min}(V_0,V_0+w)^2 \le |p-(q+w)|^2$, and therefore
   $$\rho(x,y)^2 \le \frac{|p-(q+w)|^2}{D(x,y)^2}.$$
   For each of the 12 HNFs $(a,b,d)$ (basis $(a,0)$ and $(b,d)$, $ad=6, 0\le b<a$), we verify sublattice membership of $w$ and simplify this rational bound symbolically.

3. **Positive control and exact peaks.** The index-7 sublattice $L_7$ of $A_2$ ($w=(2,1)$) serves as the positive control ($\rho=\sqrt{7}/2>1$). Exact algebraic peaks are computed to 50 digits for the 5 highest families.

Reproduction command (from the attachment directory, Python 3.12, SymPy, mpmath, NumPy):
```sh
python -u voronoi_6color_complete_proof.py
```

## Evidence

Full output is in `output.txt`, and the script is `voronoi_6color_complete_proof.py` (written for this record, CC BY 4.0).

**Positive control ($L_7$):** At $A_2$, $d^2=7/3$ and $D^2=4/3$, giving $\rho=\sqrt{7}/2\approx 1.3228756555 > 1$.

**Main theorem (all 12 index-6 sublattices satisfy $\rho(x,y) < 1$ strictly on all of $\mathcal{F}$, proved):**

| HNF $(a,b,d)$ | Witness vector $w$ | Vertex pair $p\leftrightarrow q+w$ | Exact bound $\rho^2 \le$ | Global conclusion ($\forall (x,y)\in\mathcal{F}$) |
|---|---|---|---|---|
| `(1,0,6),(6,0,1),(6,5,1)` | `(1,0),(0,1),(-1,1)` | Voronoi neighbors share boundary | $0$ | $\rho = 0$ identically |
| `(6,1,1)` | `(1,1)` | $V_A\leftrightarrow -V_A+w$ | $\frac{x^2}{x^2+y^2}$ | $\le 1/4 \implies \rho \le 1/2$ |
| `(6,4,1)` | `(2,-1)` | $-V_C\leftrightarrow V_C+w$ | $\frac{(x-1)^2}{(x-1)^2+y^2}$ | $\le \frac{1-x}{2} \le 1/2 \implies \rho \le 1/\sqrt{2}$ |
| `(2,0,3),(2,1,3)` | `(2,0)` | $V_A\leftrightarrow V_C+w$ | $\frac{1}{D^2}$ | $\le 3/4 \implies \rho \le \sqrt{3}/2$ |
| `(3,0,2),(6,3,1)` | `(0,2)` | $V_A\leftrightarrow -V_B+w$ | $\frac{y^2}{(x-1)^2+y^2}$ | strictly $<1$ (as $(x-1)^2\ge 1/4>0$) |
| `(3,2,2)` | `(-1,2)` | $V_B\leftrightarrow -V_C+w$ | $\frac{y^2}{(x-1)^2+y^2}$ | strictly $<1$ (as $(x-1)^2\ge 1/4>0$) |
| `(6,2,1)` | `(-2,2)`; `(2,1)` at $x=0$ | $V_C\leftrightarrow -V_B+w$; $V_A\leftrightarrow -V_A+w$ | $\frac{y^2}{x^2+y^2}$; $\frac{1}{y^2+1}$ | strictly $<1$ for $x>0$; $\le 1/2$ at $x=0$ |
| `(3,1,2)` | `(-2,2)`; `(3,0),(1,2)` at $x=0$ | $V_C\leftrightarrow -V_B+w$; $V_A\leftrightarrow V_C+w, V_A\leftrightarrow -V_A+w$ | $\frac{y^2}{x^2+y^2}$; $\min(\frac{4}{y^2+1},\frac{y^2}{y^2+1})$ | strictly $<1$ for $x>0$; $\le 4/5$ at $x=0$ |

Note: For `(3,1,2)`, just three elementary lines rule out $\rho \ge 1$ over all of $\mathcal{F}$.

**Exact algebraic peaks for the 5 highest families (50-digit `mpmath`, matching the parent numerical scan):**

| HNF | Exact algebraic equation / coordinates | Exact peak $\rho_*$ (first 20 digits) |
|---|---|---|
| `(3,1,2)` | $4x^3-13x^2-10x+3=0,\; y^2=3+2x-x^2$; $x_*\approx 0.233962636876,\; y_*\approx 1.847481192948$ | `0.99207649616142231039` ($1-\rho_*\approx 0.0079235038$) |
| `(6,2,1)` | $6x^2+3x-1=0,\; x^2+y^2=1$; $x_*=(\sqrt{33}-3)/12\approx 0.228713553878$ | `0.97349376488625640341` ($=y_*$) |
| `(3,0,2)` | $(1/2,\;\sqrt{15}/2)$ | `0.96824583655185422129` ($=\sqrt{15}/4$) |
| `(6,3,1)` | $x_*=1/2,\; 16y^4-32y^2-1=0$; $y_*=\sqrt{1+\sqrt{17}/4}\approx 1.425053124064$ | `0.94360383806034170281` ($=y_*/\sqrt{y_*^2+1/4}$) |
| `(3,2,2)` | $(0,\;2)$ | `0.89442719099991587856` ($=2/\sqrt{5}$) |

A sanity check on 200,000 random points in $\mathcal{F}$ gives $\max \min(R_1,R_2,R_3) = 0.983939205684 \le \rho_*^2 = 0.984215774236$ for `(3,1,2)`. (The strict inequality $\rho<1$ on all of $\mathcal{F}$ is proved analytically above without sampling.)

**Attachments** (in `problems/plane-coloring/files/voronoi-6color-exact/`):
- `voronoi_6color_complete_proof.py`: SymPy exact symbolic proof and 50-digit `mpmath` peak computation.
- `output.txt`: full standard output log.

## Uncertainties

- This proof strictly excludes $\rho \ge 1$ for **all** index-6 2D lattice Voronoi tilings (regardless of lattice shape, scaling, or boundary rules). It does not address non-lattice periodic 6-colorings, general measurable/non-measurable colorings, or periodic 6-colorings with larger index ($>6$).
- Exact algebraic peaks are given for the 5 highest families; for `(3,1,2)`, the proved global statement is $\rho(x,y) < 1$ strictly (the sharper bound $\min(R_1,R_2,R_3) \le \rho_*^2$ was only sanity-checked on 200,000 random samples and still warrants a pure analytic chamber proof).
- Boundary cases $x=0$ and $x=1/2$ use the limiting vertex expressions (still valid for rectangles and symmetric hexagons), and the proof has not been formalized in Lean.

## Open problems

- Complete a purely analytic chamber proof of the uniform optimality $\sup_{\mathcal{F}}\rho(x,y) = \rho_*$ for `(3,1,2)`.
- Extend the vertex-witness method to non-Voronoi periodic tilings (e.g., parallelograms, semi-regular tilings, or higher-index periodic 6-colorings such as index 12 or 18).
