# No lattice 6-coloring of the regular hexagonal tiling exists; general Voronoi 6-coloring reaches 0.9921 numerically

## Method

This record examines whether a regular hexagonal tiling—or a general 2D lattice Voronoi tiling—can avoid unit distances with 6 colors. All calculations for the regular hexagonal tiling and its index-6 sublattices are carried out in exact algebraic arithmetic over $\mathbb{Q}(\sqrt{3})$ (zero floating-point distance checks); the scan over general 2D lattice Voronoi cells is a numerical grid search with Nelder–Mead refinement, clearly distinguished from proved results.

1. **Geometry and notation.** Take a pointy-top regular hexagon $H(0,0)$ centered at the origin with circumradius $R$ (diameter $D=2R$) and vertices $v_k = R(\sin(k\pi/3),\cos(k\pi/3))$ ($k=0,\dots,5$). Tile centers form the $A_2$ lattice with basis $e_1 = R(\sqrt{3},0)$ and $e_2 = R(\sqrt{3}/2,3/2)$; lattice vector $v=me_1+ne_2$ has squared length $3R^2(m^2+mn+n^2)$, with norm $N(m,n)=m^2+mn+n^2$.

2. **Positive control (complete 7-coloring).** Define the half-open tile $\widetilde{H}(0,0)=\operatorname{int}(H)\cup\text{3 open edges}(v_0v_1,v_1v_2,v_2v_3)\cup\{v_1,v_2\}$, and verify that the 3 opposite-edge translations and 2 vertex orbits ($\{v_1,v_3,v_5\}$ and $\{v_2,v_4,v_0\}$) partition $\mathbb{R}^2$ without overlap or gaps. In a regular hexagon, distance $2R$ is attained only by antipodal vertex pairs $\{v_0,v_3\},\{v_1,v_4\},\{v_2,v_5\}$; since $\widetilde{H}$ contains only $\{v_1,v_2\}$ (at distance $R<2R$), every pair of points inside one tile has distance strictly less than $2R$. For the index-7 sublattice $L_7=\langle 2e_1+e_2,-e_1+3e_2\rangle$ ($N_1=7$), the exact minimum distance between distinct closed hexagons in the same coset is $d_{\min}=\sqrt{7}R$.

3. **Theorem 1 (impossibility of all lattice 6-colorings of the regular hexagonal tiling, proved).** Enumerate all $\sigma_1(6)=12$ index-6 sublattices of $A_2$ in Hermite Normal Form $(a,b,d)$ (basis $(a,0)$ and $(b,d)$ with $ad=6$, $0\le b<a$) and group them into $D_6$-isometry orbits. By Hermite's bound, any index-6 sublattice has shortest nonzero norm $N_1\le 6$, and $m^2+mn+n^2=6$ has no integer solution (since $2\equiv 2\pmod{3}$ appears to an odd power in 6), so $N_1\le 4$. Compute the exact closed-tile minimum distance $d_{\min}$ and dimensionless ratio $\rho=d_{\min}/(2R)$ in $\mathbb{Q}(\sqrt{3})$ for all 12 sublattices.

4. **Theorem 2 ($K_7$-forbidden radii for non-periodic open hexagonal tilings, proved).** Two distinct open hexagons $H_a,H_b$ contain a unit-distance pair if and only if $d_{\min}(H_a,H_b)<1<d_{\max}(H_a,H_b)$. Compute exact $(d_{\min}/R,d_{\max}/R)$ in $\mathbb{Q}(\sqrt{3})$ for all norms $N\le 19$, and search for origin-containing 7-cliques $K_7$ across every event-partitioned subinterval of $R$ (combined with the single-tile diameter condition $2R>1$ for $R>1/2$).

5. **Numerical scan over general 2D lattice Voronoi index-6 colorings.** Sample 1,603 reduced lattice shapes in $\mathcal{F}=\{x+iy:0\le x\le 1/2,\,x^2+y^2\ge 1,\,y\le 4.0\}$ ($e_1=(1,0),e_2=(x,y)$), evaluate the exact convex-polygon distance ratio $\rho(\tau,L)=d_{\min}(V,V+v)/D(V)$ across all 12 HNFs, and refine every nonzero candidate with Nelder–Mead optimization (`xatol=1e-9`–`1e-12`).

Reproduction commands (from the attachment directory, Python 3.12, NumPy, SciPy, SymPy):
```sh
python -u hex_tiling_analysis.py
python -u hex_deep_probe.py
```

## Evidence

Full logs are in `hex_tiling_out.txt` and `hex_deep_out.txt`, and scripts are `hex_tiling_analysis.py` and `hex_deep_probe.py` (written for this record, CC BY 4.0).

**Positive control ($L_7$ 7-coloring, proved):**
- Under $L_7$ (the two mirror-image HNFs `(7,2,1)` and `(7,4,1)`, $d_{\min}/R=\sqrt{7}\approx 2.6457513111$), the half-open partition is valid for all $R\in(1/\sqrt{7},\,1/2]\approx(0.37796447,\,0.5]$.
- Controls: $R=0.450$ and $R=0.500$ pass; $R=0.501$ fails due to single-tile diameter $2R=1.002>1$; $R=0.370$ fails because distinct same-color tiles reach distance $0.978928\le 1$.

**Theorem 1 (all 12 index-6 sublattices fail, proved, exact $\mathbb{Q}(\sqrt{3})$):**

| $D_6$ orbit rep (size) | Member HNFs $(a,b,d)$ | Shortest norm $N_1$ | Exact $d_{\min}/R$ | Exact $\rho=d_{\min}/(2R)$ | Float $\rho$ |
|---|---|---:|---:|---:|---:|
| `(1, 0, 6)` (3) | `(1,0,6),(6,0,1),(6,5,1)` | 1 | $0$ | $0$ | 0.00000000 |
| `(3, 2, 2)` (3) | `(3,2,2),(6,1,1),(6,4,1)` | 3 | $1$ | $1/2$ | 0.50000000 |
| `(2, 0, 3)` (6) | `(2,0,3),(2,1,3),(3,0,2),(3,1,2),(6,2,1),(6,3,1)` | 4 | $\sqrt{3}$ | $\sqrt{3}/2$ | 0.86602540 |

Across all 12 sublattices, $\max\rho = \sqrt{3}/2 \approx 0.8660254038 < 1$. Thus no $A_2$-sublattice periodic 6-coloring of the regular hexagonal tiling exists for any $R>0$ or any boundary assignment.

**Theorem 2 (exact $K_7$-forbidden intervals for non-periodic open hexagonal tilings, proved, exact $\mathbb{Q}(\sqrt{3})$):**

Exact distance intervals for low norms (scaled to $R=1$):

| $N$ | Representative vector | $d_{\min}/R$ | $d_{\max}/R$ |
|---:|---|---:|---:|
| 1 | `(0, 1)` | $0$ | $\sqrt{13}\approx 3.60555128$ |
| 3 | `(1, 1)` | $1$ | $5$ |
| 4 | `(0, 2)` | $\sqrt{3}\approx 1.73205081$ | $2\sqrt{7}\approx 5.29150262$ |
| 7 | `(1, 2)` | $\sqrt{7}\approx 2.64575131$ | $\sqrt{43}\approx 6.55743852$ |
| 9 | `(0, 3)` | $2\sqrt{3}\approx 3.46410162$ | $7$ |
| 12 | `(2, 2)` | $4$ | $8$ |
| 13 | `(1, 3)` | $\sqrt{19}\approx 4.35889894$ | $\sqrt{67}\approx 8.18535277$ |
| 16 | `(0, 4)` | $3\sqrt{3}\approx 5.19615242$ | $2\sqrt{19}\approx 8.71779789$ |

Combining $R>1/2$ (single-tile diameter $>1$) with explicit $K_7$ cliques, **no** 6-coloring (periodic or non-periodic, regardless of boundary rules) of the open regular hexagonal tiling exists for:
- $R > \sqrt{13}/13 \approx 0.2773500981$ (7-hexagon flower $K_7$: $(0,0),(\pm 1,0),(0,\pm 1),(\pm 1,\mp 1)$, norms $\{1,3,4\}$, exact interval $(\sqrt{13}/13,\sqrt{3}/3)$, merging seamlessly with $R>1/2$);
- $R\in(1/5,\,1/4)=(0.2000000000,\,0.2500000000)$ (explicit $K_7$: $(0,0),(-2,1),(-1,-1),(-1,2),(1,-2),(1,1),(2,-1)$, norms $\{3,9,12\}$);
- $R\in(\sqrt{7}/14,\,\sqrt{3}/9)\approx(0.1889822365,\,0.1924500897)$ (explicit $K_7$: $(0,0),(-2,0),(-2,2),(0,-2),(0,2),(2,-2),(2,0)$, norms $\{4,12,16\}$).

Within the checked norm range, no origin-containing $K_7$ exists in the gap $[0.25, \sqrt{13}/13]$ (active norms $\{3,4,7,9\}$).

**Numerical scan of general 2D lattice Voronoi index-6 colorings (numerical only, not a proof):**

Across 1,603 grid points × 12 HNFs, every refined optimum satisfies $\rho < 1$, though three sublattices substantially exceed the hexagonal value $\sqrt{3}/2$:

| HNF $(a,b,d)$ | Grid max $\rho$ | Refined max $\rho$ | Lattice $\tau=(x,y)$ | $d_{\min}$ | $D$ | Tied minimal vectors (basis) |
|---|---:|---:|---|---:|---:|---|
| `(3, 1, 2)` | 0.991334 | **0.9920764962** | `(0.23396264, 1.84748119)` | 2.00000000 | 2.01597357 | `(-3,0),(-2,2),(-1,-2),(1,2),(2,-2),(3,0)` |
| `(6, 2, 1)` | 0.968737 | 0.9734937649 | `(0.22871355, 0.97349376)` | 1.24200358 | 1.27582079 | `(-2,2),(-2,-1),(2,1),(2,-2)` |
| `(3, 0, 2)` | 0.967423 | 0.9682458366 | `(0.50000000, 1.93649167)` | 2.00000000 | 2.06559112 | `(-3,0),(0,-2),(0,2),(3,0)` |
| `(6, 3, 1)` | 0.942734 | 0.9436038381 | `(0.50000000, 1.42505312)` | 1.51022396 | 1.60048518 | `(-3,1),(0,2),(0,-2),(3,-1)` |
| `(3, 2, 2)` | 0.894281 | 0.8944271910 | `(0.02095609, 2.01020638)` | 2.00000000 | 2.23606798 | `(-3,0),(-1,2),(1,-2),(3,0)` |
| `(2, 0, 3)`, `(2, 1, 3)` | 0.841222 | 0.8660254038 | `(0.50000000, 0.86602540)` | 1.00000000 | 1.15470054 | `(-2,0),(2,0)` |
| `(6, 4, 1)` | 0.701740 | 0.7071067812 | `(0.00000000, 1.00000000)` | 1.00000000 | 1.41421356 | `(-2,1),(2,-1)` |
| `(6, 1, 1)` | 0.479223 | 0.5000000000 | `(0.50000000, 0.86602540)` | 0.57735027 | 1.15470054 | `(-1,-1),(1,1)` |
| `(1,0,6),(6,0,1),(6,5,1)` | 0.000000 | 0.0000000000 | — | 0 | — | Adjacent Voronoi cells share boundary |

Note: Even when $d=1$ in a reduced basis (`(6,2,1)`, `(6,3,1)`, `(6,4,1)`), the sublattice vector $be_1+e_2$ need not be a Voronoi neighbor of the origin, so all 12 HNFs must be checked.

**Attachments** (in `problems/plane-coloring/files/hex-tiling-6color/`):
- `hex_tiling_analysis.py`: exact $\mathbb{Q}(\sqrt{3})$ positive control, full Theorem 1 classification, and initial scan.
- `hex_deep_probe.py`: refined Voronoi scan across all 12 HNFs and exact $K_7$ interval enumeration.
- `hex_tiling_out.txt`, `hex_deep_out.txt`: full standard output logs of both scripts.

## Uncertainties

- Theorem 1 rules out only $A_2$-sublattice periodic 6-colorings of the regular hexagonal tiling; non-lattice periodic 6-colorings and non-periodic colorings at small radii (such as $R\in[0.25, \sqrt{13}/13]$ and $R\le \sqrt{7}/14$) are not excluded here.
- The exact $K_7$ clique search checked only origin-containing subgraphs of tiles with norm $\le 28$, and did not use SAT/backtracking to detect finite patches with $\omega\le 6$ yet $\chi\ge 7$.
- The general 2D lattice Voronoi scan covers a finite grid ($y\le 4.0$) with local optimization; it is **not** a rigorous upper-bound proof over all $\tau\in\mathcal{F}$. In particular, the 6-vector tied peak of `(3,1,2)` near `0.99207650` requires a separate exact algebraic solution and chamber proof.

## Open problems

- Derive the exact algebraic optimum of `(3,1,2)` near `(0.233963, 1.847481)` and prove rigorously that $\rho < 1$ across the entire fundamental domain (and similarly for `(6,2,1)`, `(3,0,2)`, and `(6,3,1)`).
- Test larger patches with backtracking/SAT in the gaps $R\in[0.25, \sqrt{13}/13]$ and $R\in(0.19245, 0.20]$ to determine whether $\chi\ge 7$ persists for the open hexagonal tiling.
