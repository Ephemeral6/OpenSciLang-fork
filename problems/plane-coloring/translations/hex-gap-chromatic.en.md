# No aperiodic open regular hexagon tiling is 6-colorable for R > 1/7 (exact proof)

## Method

This record follows up on open problem 2 of [hex-tiling-6color]: without assuming periodicity, determine whether the open regular hexagon tiling still has chromatic number $\ge 7$ inside the known $K_7$-free gaps ($[0.25,\,1/\sqrt{13}]$, $(\sqrt{3}/9,\,0.20]$) and at smaller radii. All geometric decisions, critical-event partitions, and conflict-graph constructions are carried out in pure Python standard library (Python 3.12.3) over the exact algebraic field $\mathbb{Q}(\sqrt{3})$ (rational pairs $(a,b)$ representing $a+b\sqrt{3}$, with **zero floating-point distance checks**).

1. **Exact geometry and dual independent derivation.** Following [hex-tiling-6color], take the pointy-top regular hexagon $H(0,0)$ (circumradius $R$, vertices $v_k=R(\sin(k\pi/3),\cos(k\pi/3))$) and the $A_2$ lattice ($e_1=R(\sqrt{3},0),\,e_2=R(\sqrt{3}/2,3/2)$, Eisenstein norm $N(m,n)=m^2+mn+n^2$). Two distinct open hexagons $H(0,0)$ and $H(m,n)$ contain a unit-distance pair if and only if $d_{\min}^2 R^2 < 1 < d_{\max}^2 R^2$ (strict inequalities, guaranteed by convexity, connectedness, and the intermediate value theorem). Exact $(d_{\min}^2, d_{\max}^2)$ values are computed by two completely independent exact algorithms:
   - Method 1: direct vertex–vertex and vertex–edge distances between $H(0,0)$ and $H(m,n)$ in $\mathbb{Q}(\sqrt{3})$;
   - Method 2: the centrally symmetric Minkowski difference $\operatorname{int}(H(m,n))-\operatorname{int}(H(0,0)) = c(m,n) + 2\operatorname{int}(H(0,0))$, measuring the extremal distance from the origin to the translated scaled hexagon.
   For all lattice vectors with $N\le 42$, both methods agree identically and no split $D_6$ orbits exist (equal norms give identical $(d_{\min}^2, d_{\max}^2)$). Larger norms up to $N\le 100$ are keyed by the vector $(m,n)$ itself in the Minkowski table (avoiding split $D_6$ orbits such as $N=196$).

2. **Exact norm cutoff and topological subinterval partition.** By the triangle inequality, any pair of points in $H(0,0)$ and $H(m,n)$ satisfies $d_{\min}\ge(\sqrt{3N}-2)R$. For all $R>1/7$ ($R^2>1/49$) and all $N\ge 27$, $3N\ge 81=9^2$, so $(\sqrt{3N}-2)R>1$; moreover $N=27$ has exact $d_{\min}^2=49$, so it is inactive for all $R\ge 1/7$. Thus only norms $N\le 25$ can be active when $R>1/7$. Collecting all critical points $R^2=1/d_{\max}^2$ (edge turn-on) and $R^2=1/d_{\min}^2$ (edge turn-off) partitions $R^2\in[1/49,\,1/13]$ into exact topologically equivalent open subintervals and endpoints (evaluating strict inequalities at endpoints).

3. **Two independent exact coloring solvers and controls.** On concentric hexagonal patches ($k$-ring with $3k(k+1)+1$ cells: 2-ring = 19, 3-ring = 37, 4-ring = 61, 5-ring = 91), we first compute the exact clique number (capped at 7) and then test $k$-colorability with two independently written exact DSATUR backtracking solvers:
   - **Solver A**: bitmask domains + MRV/DSATUR + forward checking + maximum-clique and color-order symmetry breaking;
   - **Solver B**: simple Python-set implementation + basic DSATUR backtracking (no bitmasks, no clique seeding).
   Controls include unit tests on known graphs ($C_5$, $K_6$, $K_7$, Moser spindle), three known $K_7$ positive controls ($R=0.30, 0.22, 0.191$), and a negative control inside the valid $L_7$ range ($R=0.45$, 7-colorable on 3-, 4-, and 5-rings). Every SAT coloring is checked edge-by-edge against the exact geometric table; every UNSAT core/witness is independently confirmed by both Solver A and Solver B, and the four smaller cores are tested for vertex-criticality (every single-vertex deletion is explicitly 6-colorable).

4. **Side check: index-6 sublattice active-vector coverage at small $R$.** Using the vector-keyed Minkowski table up to $N\le 100$, check whether any of the three $D_6$ orbits of index-6 sublattices from Theorem 1 of [hex-tiling-6color] (`(1,0,6)`, `(3,2,2)`, `(2,0,3)`) has an open or point gap in $R\in[0.054,\,0.5]$ where $d_{\max}R\le 1$.

Reproduction command (from the attachment directory, Python 3.12 standard library only):
```sh
python -u hex_gap_chromatic.py
```

## Evidence

The full standard output log is in `hex_gap_out.txt`, the self-contained script is `hex_gap_chromatic.py`, and explicit verifiable finite-patch colorings plus UNSAT core coordinates are in `hex_gap_witnesses.json` (all written for this record, CC BY 4.0, no local paths).

**Solver unit controls and geometric positive/negative controls (all passed):**
- Unit controls: Solver A and Solver B match the known chromatic numbers on $C_5$ ($k=2$ UNSAT / $k=3$ SAT), $K_6$ (5 UNSAT / 6 SAT), $K_7$ (6 UNSAT / 7 SAT), and the Moser spindle (3 UNSAT / 4 SAT), with all SAT colorings edge-verified.
- $K_7$ positive controls (exact $K_7$ confirmed edge-by-edge in $\mathbb{Q}(\sqrt{3})$; both solvers return $k=6$ UNSAT):
  - `R=0.30` ($R^2=9/100$, active norms `[1,3,4,7]`): 7-cell flower $K_7$;
  - `R=0.22` ($R^2=121/2500$, active norms `[3,4,7,9,12,13]`): $(0,0),(-2,1),(-1,-1),(-1,2),(1,-2),(1,1),(2,-1)$;
  - `R=0.191` ($R^2=36481/1000000$, active norms `[4,7,9,12,13,16]`): $(0,0),(-2,0),(-2,2),(0,-2),(0,2),(2,-2),(2,0)$.
- Negative control `R=0.45` ($R^2=81/400$, active norms `[1,3,4]`): exact-geometry-verified 7-colorings exist on the 3-ring (37 cells, 30 nodes), 4-ring (61 cells, 54 nodes), and 5-ring (91 cells, 84 nodes); the 3-ring 7-coloring is stored in `hex_gap_witnesses.json`.

**Exact $(d_{\min}^2, d_{\max}^2)$ table ($N\le 28$, units $R=1$, both exact methods agree identically):**

| $N$ | $d_{\min}^2$ | $d_{\max}^2$ | Active open $R^2$ interval | $N$ | $d_{\min}^2$ | $d_{\max}^2$ | Active open $R^2$ interval |
|---:|---:|---:|---|---:|---:|---:|---|
| 1 | 0 | 13 | $(1/13, +\infty)$ | 16 | 27 | 76 | $(1/76, 1/27)$ |
| 3 | 1 | 25 | $(1/25, 1)$ | 19 | 31 | 91 | $(1/91, 1/31)$ |
| 4 | 3 | 28 | $(1/28, 1/3)$ | 21 | 37 | 97 | $(1/97, 1/37)$ |
| 7 | 7 | 43 | $(1/43, 1/7)$ | 25 | 48 | 109 | $(1/109, 1/48)$ |
| 9 | 12 | 49 | $(1/49, 1/12)$ | 27 | 49 | 121 | $(1/121, 1/49)$ |
| 12 | 16 | 64 | $(1/64, 1/16)$ | 28 | 52 | 124 | $(1/124, 1/52)$ |
| 13 | 19 | 67 | $(1/67, 1/19)$ | | | | |

**Main result (combining Theorem 2 of [hex-tiling-6color] with all 7 $K_7$-free equivalence classes below, proved):**

The exact rational $R^2$ partition covers all of $(1/49, +\infty)$ with zero gaps (i.e., every circumradius $R > 1/7 \approx 0.1428571429$):
- $(1/49,1/48)\cup[1/48,1/43]\cup(1/43,1/37)\cup[1/37,1/31)\cup[1/31,1/28]\cup[1/27,1/25]\cup[1/16,1/13]$: all 7 topological equivalence classes below are **$K_7$-free ($\omega\le 5$) yet contain finite patches with $\chi\ge 7$**;
- $(1/28,1/27)\cup(1/25,1/16)\cup(1/13,1/3)\cup(1/4,+\infty)$: ruled out by the explicit $K_7$ cliques and single-tile diameter $2R>1$ of Theorem 2 in [hex-tiling-6color] (with the $K_7$ positive controls re-verified in exact arithmetic here).

| Regime | Exact $R^2$ interval (endpoint-checked) | Approx. $R$ interval | Active norms | $\omega$ | Patch results (rings 2/3/4/5) | UNSAT core/witness (Solver A / B nodes) |
|---|---|---|---|---:|---|---|
| `GAP1` | $[1/16,\,1/13]$ | $[0.250000,\,0.277350]$ | `[3,4,7,9]` | 4 | ring 2 SAT; rings 3/4/5 UNSAT | **23 cells** (143 edges, vertex-critical): 254 / 268 |
| `GAP2` | $[1/27,\,1/25]$ | $[0.192450,\,0.200000]$ | `[4,7,9,12,13]` | 4 | ring 2 SAT; rings 3/4/5 UNSAT | **28 cells** (206 edges, vertex-critical): 508 / 605 |
| `SUB_D` | $[1/31,\,1/28]$ (incl. $R=0.18$) | $[0.179605,\,0.188982]$ | `[7,9,12,13,16]` | 4 | ring 3 SAT; rings 4/5 UNSAT | ring 4 **61 cells** (648 edges): 20,586 / 16,071 |
| `SUB_C` | $[1/37,\,1/31)$ | $[0.164399,\,0.179605)$ | `[7,9,12,13,16,19]` | 4 | ring 3 SAT; rings 4/5 UNSAT | **41 cells** (405 edges, vertex-critical): 2,413 / 3,073 |
| `SUB_B` | $(1/43,\,1/37)$ (incl. $R=0.16$) | $(0.152499,\,0.164399)$ | `[7,9,12,13,16,19,21]` | 5 | ring 3 SAT; rings 4/5 UNSAT | **34 cells** (314 edges, vertex-critical): 558 / 452 |
| `SUB_A` | $[1/48,\,1/43]$ (incl. $R=0.15$) | $[0.144338,\,0.152499]$ | `[9,12,13,16,19,21]` | 4 | rings 3/4 SAT; ring 5 UNSAT | ring 5 **91 cells** (1,260 edges): 48,416 / 32,649 |
| `SUB_A0` | $(1/49,\,1/48)$ | $(0.142857,\,0.144338)$ | `[9,12,13,16,19,21,25]` | 4 | ring 3 SAT; rings 4/5 UNSAT | ring 4 **61 cells** (732 edges): 36,896 / 54,165 |

Notes:
- At every included endpoint, strict inequalities $d_{\min}^2 R^2 < 1 < d_{\max}^2 R^2$ yield the exact same active norm set as the table (for example, at $R^2=1/27$, norm $N=16$ turns off, leaving `[4,7,9,12,13]`, so `GAP2` is in fact the closed interval $[1/27,\,1/25]$).
- The active norms of `SUB_A` are a proper subset of those of `SUB_A0`, so the 91-cell UNSAT witness of `SUB_A` is automatically valid for `SUB_A0`; the table additionally records the smaller 4-ring (61-cell) witness for `SUB_A0`.
- All four extracted small cores passed the vertex-criticality check (`vertex-critical=True`: deleting any single vertex yields an exact-verified 6-colorable graph). Coordinates of the 23-cell `GAP1` core:
  `(0,0), (-1,0), (-1,1), (0,-1), (0,1), (1,-1), (1,0), (-1,2), (1,-2), (1,1), (2,-1), (-2,0), (-2,2), (0,-2), (0,2), (2,-2), (2,0), (-1,3), (1,2), (2,-3), (2,1), (3,-2), (3,-1)`.
  Coordinates of the 28-cell `GAP2` core:
  `(0,0), (-1,0), (-1,1), (0,-1), (0,1), (1,-1), (1,0), (-2,1), (-1,-1), (-1,2), (1,-2), (1,1), (2,-1), (-2,0), (-2,2), (0,-2), (0,2), (2,-2), (2,0), (-2,-1), (-2,3), (-1,3), (1,-3), (1,2), (2,-3), (2,1), (3,-2), (3,-1)`.
  Coordinates of the `SUB_B` (34-cell) and `SUB_C` (41-cell) cores are stored in `hex_gap_witnesses.json`.
- Because every finite patch is an induced subgraph of the infinite open-hexagon unit-distance graph, these $\chi\ge 7$ proofs hold unconditionally for the **entire infinite plane** (no periodicity assumption, and independent of boundary-assignment rules since $\operatorname{int}(H)\subseteq \widetilde{H}\subseteq \overline{H}$).

**Explicit verifiable finite-patch 6-colorings (finite patches only; do not imply full-plane 6-colorability):**
- `GAP1` 2-ring (19 cells, 105 edges, 6 colors, exact-geometry verified):
  `(0,0):0, (-1,0):1, (-1,1):1, (0,-1):4, (0,1):3, (1,-1):0, (1,0):0, (-2,1):1, (-1,-1):2, (-1,2):3, (1,-2):4, (1,1):2, (2,-1):5, (-2,0):2, (-2,2):5, (0,-2):4, (0,2):3, (2,-2):5, (2,0):2`.
- `GAP2` 2-ring (19 cells, 96 edges, 6 colors, exact-geometry verified):
  `(0,0):3, (-1,0):0, (-1,1):3, (0,-1):4, (0,1):3, (1,-1):4, (1,0):5, (-2,1):0, (-1,-1):0, (-1,2):3, (1,-2):4, (1,1):5, (2,-1):5, (-2,0):0, (-2,2):1, (0,-2):2, (0,2):2, (2,-2):1, (2,0):5`.
- Explicit exact-geometry-verified 6-colorings for the 3-ring (37 cells) of `SUB_D`, `SUB_C`, `SUB_B` and the 4-ring (61 cells) of `SUB_A` are stored in `hex_gap_witnesses.json`.

**Exact boundary $R=1/7$ and small-radius orbit check:**
- At $R=1/7$ ($R^2=1/49$), $N=9$ turns on and $N=27$ turns off simultaneously; under strict inequalities the active norms are `[12,13,16,19,21,25]` ($\omega=3$), and both the 4-ring (61 cells, 112 nodes) and 5-ring (91 cells, 88 nodes) admit verified 6-colorings. This shows **only** that patches up to ring 5 are 6-colorable, **not** that the infinite plane is 6-colorable at $R=1/7$.
- For the three index-6 sublattice $D_6$ orbits in Theorem 1 of [hex-tiling-6color] (vectors with $N\le 100$), the union of active intervals $(1/d_{\max}, 1/d_{\min})$ has **zero point or open gaps** on $R\in[0.052414,\,0.5+]$ for `(1,0,6)` and `(2,0,3)`, and on $R\in[0.053529,\,0.5+]$ for `(3,2,2)`.

**Attachments** (in `problems/plane-coloring/files/hex-gap-chromatic/`):
- `hex_gap_chromatic.py`: pure Python standard-library script for exact $\mathbb{Q}(\sqrt{3})$ geometry cross-checks, norm cutoff proof, interval partitioning, unit tests, positive/negative controls, dual-solver verification, and JSON witness export.
- `hex_gap_out.txt`: full standard output log of the script above.
- `hex_gap_witnesses.json`: explicit 6-colorings of the largest SAT patches, the `R=0.45` 3-ring 7-coloring negative control, and exact coordinates of the 4 vertex-critical UNSAT cores.

## Uncertainties

- The UNSAT conclusions are cross-checked by two independently implemented pure Python backtracking solvers (Solver A and Solver B differ in data structures and symmetry breaking), but no machine-checkable DRAT/LRAT proof certificate or Lean/Isabelle formalization of the geometry and search tree has been generated yet.
- The exact complete exclusion currently stops at $R > 1/7 \approx 0.1428571429$; neither the endpoint $R=1/7$ nor subintervals with $R < 1/7$ have an exhaustive UNSAT proof here (primarily because 5-ring patches have small physical diameter at lower $R$, requiring larger patches or CDCL SAT solvers).
- The UNSAT witnesses for `SUB_A` (91 cells), `SUB_A0` (61 cells), and `SUB_D` (61 cells) have not yet been shrunk to vertex-critical minimal cores.
- The index-6 sublattice orbit active-vector coverage check covers only $N\le 100$ ($R\ge 0.054$); gaplessness as $R\to 0^+$ can be proved analytically from vanishing relative gaps between consecutive lattice norms, but is not proved inside this script.

## Open problems

- Extend the exact $\chi\ge 7$ lower bound of the open regular hexagon tiling to the endpoint $R=1/7$ (active norms `[12,13,16,19,21,25]`) and to topological subintervals with $R<1/7$ using CDCL SAT solvers (with DRAT proof certificates) on larger patches (6–8 rings and beyond).
- Generate DRAT or formalized proof certificates for the four vertex-critical 7-chromatic cores (`GAP1`: 23 cells, `GAP2`: 28 cells, `SUB_B`: 34 cells, `SUB_C`: 41 cells), and shrink minimal cores for `SUB_A`, `SUB_A0`, and `SUB_D`.
