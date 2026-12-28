# No aperiodic open regular hexagon tiling is 6-colorable for R > 1/sqrt(97) (exact proof)

## Method

This record follows up on open problem 1 of [hex-gap-chromatic]: over the exact algebraic field $\mathbb{Q}(\sqrt{3})$ (zero floating-point distance checks), examine the exact boundary $R=1/7$ and all topologically equivalent subintervals in $R\in[0.10,\,1/7]$ ($R^2\in[1/100,\,1/49]$) to push down the exact lower bound on radii where no open regular hexagon tiling is 6-colorable.

1. **Exact geometry and norm cutoff.** Following [hex-tiling-6color] and [hex-gap-chromatic], take the pointy-top regular hexagon $H(0,0)$ (circumradius $R$) and Eisenstein norm $N(m,n)=m^2+mn+n^2$. Two completely independent exact algorithms (direct $\mathbb{Q}(\sqrt{3})$ vertex–vertex/vertex–edge distance and the centrally symmetric Minkowski difference $c+2H_0$) agree identically across all lattice vectors with $N\le 48$, with no split $D_6$ orbits (the first split orbit occurs at $N=49$). By the triangle inequality, for all $R>1/\sqrt{97}$ and all $N\ge 48$, $3N\ge 144=12^2$, so
   $$(\sqrt{3N}-2)R > \frac{10}{\sqrt{97}} = \sqrt{\frac{100}{97}} > 1$$
   Hence only norms $N\le 43$ can be active for $R>1/\sqrt{97}$, and all are strictly isotropic. To verify pairwise differences inside larger disks, a vector-keyed Minkowski table is additionally computed up to $N\le 200$.

2. **Circular-disk patches and minimal-antichain dominance.** Compared to hexagonal rings, Euclidean circular disks $\{(m,n): N(m,n)\le N_{\max}\}$ contain fewer corner vertices and trigger $\chi\ge 7$ at smaller vertex counts. By subgraph monotonicity, once a base active norm set $A$ is uncolorable on a disk, every topological equivalence class $A'\supseteq A$ is automatically uncolorable. From the exact event partition, just **4 minimal $\omega=3$ base sets** (`E1, E4, E5, E6`) cover all of $R^2\in(1/97,\,1/49]$ with zero gaps; 2 smaller $\omega=4$ witnesses (`E2, E3`) are verified in addition.

3. **Three independent solvers and controls (Python 3.12.3, NumPy 1.26.4, Numba 0.61.2).**
   - **Solver A**: Numba-compiled CSR DSATUR + forward checking + naked-single unit propagation + max-clique and color-order symmetry breaking;
   - **Solver B**: independently written Numba dense-matrix neighbor-color-count DSATUR (**no unit propagation**, no popcount lookup table, reversed vertex-index tie-breaking);
   - **Solver C**: pure Python bitmask DSATUR (no Numba; run on all unit controls and the smaller witnesses `E2, E3`).
   All three solvers match the known chromatic numbers on all 8 unit controls ($C_5, K_6, K_7$, Moser spindle). Every largest SAT disk coloring and every UNSAT witness graph is checked edge-by-edge against exact $\mathbb{Q}(\sqrt{3})$ geometry, and exact clique numbers $\omega$ (capped at 6) are computed directly on each full witness graph.

Reproduction command (from the attachment directory, requires Python 3.12, NumPy, and Numba):
```sh
python -u hex_below_seventh.py
```

## Evidence

The full stdout log is in `hex_below_out.txt`, the self-contained script is `hex_below_seventh.py`, and explicit 6-colorings of all largest SAT disks plus witness metadata are in `hex_below_witnesses.json` (all written for this record, CC BY 4.0, no local paths).

**1. Triple-solver unit controls (all passed):**
$C_5$ ($k=2$ UNSAT / $k=3$ SAT), $K_6$ (5 / 6), $K_7$ (6 / 7), and the Moser spindle (3 / 4) match theoretical chromatic numbers across Solvers A, B, and C, with all SAT colorings edge-verified.

**2. Exact $(d_{\min}^2, d_{\max}^2)$ table ($N\in[25,48]$, units $R=1$, both exact methods agree identically, no split orbits):**

| $N$ | $d_{\min}^2$ | $d_{\max}^2$ | Active open $R^2$ interval | $N$ | $d_{\min}^2$ | $d_{\max}^2$ | Active open $R^2$ interval |
|---:|---:|---:|---|---:|---:|---:|---|
| 25 | 48 | 109 | $(1/109, 1/48)$ | 37 | 73 | 157 | $(1/157, 1/73)$ |
| 27 | 49 | 121 | $(1/121, 1/49)$ | 39 | 79 | 163 | $(1/163, 1/79)$ |
| 28 | 52 | 124 | $(1/124, 1/52)$ | 43 | 91 | 175 | $(1/175, 1/91)$ |
| 31 | 61 | 133 | $(1/133, 1/61)$ | 48 | 100 | 196 | $(1/196, 1/100)$ |
| 36 | 75 | 148 | $(1/148, 1/75)$ | | | | |

**3. Main result (combined with $(1/49,+\infty)$ from [hex-gap-chromatic], proved):**

**No open regular hexagon tiling (periodic or non-periodic, regardless of boundary-assignment rules) is 6-colorable for any circumradius $R > 1/\sqrt{97} \approx 0.10153462$ (i.e., $R^2 > 1/97$).**

The range $R^2\in(1/97,\,1/49]$ is covered without gaps by the minimal antichain `E1, E4, E5, E6` (every subinterval and critical endpoint is asserted in code to satisfy $A\subseteq\mathrm{active}(R^2)$); `E2, E3` are bonus smaller $\omega=4$ witnesses:

| ID | Dominated exact $R^2$ range | Base active norms | Largest SAT disk (verified 6-color) | UNSAT witness disk (exact $\omega$) | Solver A nodes / time | Solver B nodes / time | Solver C (pure Py) |
|---|---|---|---|---|---:|---:|---|
| **`E1`** | $(1/64,\,1/49]$ (incl. $R=1/7$) | `[12,13,16,19,21,25]` | $N\le 25$ (91 cells, 1,194 edges) | $N\le 27$ (**97 cells**, 1,308 edges, **$\omega=3$**) | 170,047 / 1.164s | 2,083,404 / 1.936s | (see Note 1) |
| `E2` | $(1/64,\,1/52)$ (bonus) | `[12,13,16,19,21,25,27,28]` | $N\le 21$ (85 cells, 1,344 edges) | $N\le 25$ (**91 cells**, 1,494 edges, $\omega=4$) | 10,301 / 0.225s | 69,146 / 0.162s | 76,112 / 4.889s |
| `E3` | $(1/67,\,1/64]$ (bonus) | `[13,16,19,21,25,27,28,31]` | $N\le 25$ (91 cells, 1,521 edges) | $N\le 27$ (**97 cells**, 1,677 edges, $\omega=4$) | 4,837 / 0.023s | 31,715 / 0.024s | 34,315 / 2.169s |
| **`E4`** | $(1/76,\,1/61)$ | `[16,19,21,25,27,28,31]` | $N\le 31$ (121 cells, 1,911 edges) | $N\le 36$ (**127 cells**, 2,055 edges, **$\omega=3$**) | 2,081,827 / 20.191s | 15,948,109 / 20.996s | — |
| **`E5`** | $(1/91,\,1/76]$ | `[19,21,25,27,28,31,36,37]` | $N\le 36$ (127 cells, 2,265 edges) | $N\le 37$ (**139 cells**, 2,595 edges, **$\omega=3$**) | 1,539,152 / 14.864s | 12,268,874 / 19.374s | — |
| **`E6`** | $(1/97,\,1/91]$ | `[21,25,27,28,31,36,37,39]` | $N\le 39$ (151 cells, 2,787 edges) | $N\le 43$ (**163 cells**, 3,129 edges, **$\omega=3$**) | 4,653,888 / 84.189s | 56,882,696 / 99.480s | — |

Note 1: In an earlier run of the same implementation (before tightening the `E2` boundary assertion), pure-Python Solver C also confirmed `E1` UNSAT (`1,711,451` nodes, `131.607s`). To keep total replay runtime concise, the attached log `hex_below_out.txt` enables Solver C for `E2, E3` and runs both independent Solvers A and B on all 6 witnesses.

Notably, all 4 witnesses in the minimal antichain (`E1, E4, E5, E6`) are verified by exact clique search to be **$K_4$-free ($\omega=3$) yet $\chi\ge 7$** finite unit-distance graphs of the open regular hexagon tiling.

Coverage check across all 10 open intervals and 10 critical points of $R^2\in(1/97,\,1/49]$:
- `E1` covers: `1/49`, `(1/52,1/49)`, `1/52`, `(1/61,1/52)`, `1/61`, `(1/64,1/61)`;
- `E4` covers: `(1/64,1/61)`, `1/64`, `(1/67,1/64)`, `1/67`, `(1/73,1/67)`, `1/73`, `(1/75,1/73)`, `1/75`, `(1/76,1/75)`;
- `E5` covers: `1/76`, `(1/79,1/76)`, `1/79`, `(1/91,1/79)`;
- `E6` covers: `1/91`, `(1/97,1/91)`.
Their union is exactly $(1/97,\,1/49]$, merging seamlessly with $(1/49,+\infty)$ from [hex-gap-chromatic] to cover all of $(1/97,+\infty)$.

**4. Unresolved lower boundary `E7`: $R^2\in[1/100,\,1/97]$ ($R\in[0.100000,\,0.101535]$):**
- Active norms: `[25,27,28,31,36,37,39,43]` (including both endpoints $R=0.10$ and $R=1/\sqrt{97}$).
- Disk $N\le 48$ (169 cells, 3,123 edges, exact $\omega=3$) admits an exact-geometry-verified 6-coloring (80 nodes, stored in `hex_below_witnesses.json`); this shows **only** that this finite disk is 6-colorable, **not** that the infinite plane is 6-colorable.
- In exploratory testing, disk $N\le 49$ (187 cells, 3,633 edges) hit a 5M-node limit without resolving SAT/UNSAT.

**Attachments** (in `problems/plane-coloring/files/hex-below-seventh/`):
- `hex_below_seventh.py`: exact $\mathbb{Q}(\sqrt{3})$ distance cross-checks, norm cutoff proof, topological partition, triple-solver unit controls, minimal-antichain verification, and JSON export.
- `hex_below_out.txt`: full standard output log of the script above.
- `hex_below_witnesses.json`: explicit verifiable 6-colorings of all largest SAT disks across the 6 witnesses plus `E7` disk $N\le 48$, and UNSAT witness metadata.

## Uncertainties

- The UNSAT conclusions are cross-checked by two independently written Numba solvers (Solvers A and B differ in data structures, use of unit propagation, and vertex tie-breaking), and the smaller witnesses `E1, E2, E3` are also confirmed by pure-Python Solver C; however, no machine-checkable DRAT/LRAT proof certificate or Lean/Isabelle formalization has been generated yet.
- Witnesses `E4, E5, E6` (127 / 139 / 163 cells) have not yet been shrunk to vertex-critical minimal cores or re-checked with a CDCL SAT solver.
- The lower boundary `E7` ($R\in[0.10,\,1/\sqrt{97}]$, in particular disk $N\le 49$ with 187 cells) and radii $R<0.10$ (note that split $D_6$ orbits begin at $N=49$, so follow-up scripts **must** check exact distances by lattice vector $(m,n)$ rather than norm $N$ alone) remain unresolved.

## Open problems

- Use CDCL SAT solvers (with DRAT/LRAT proof certificates) on `E7` ($R\in[0.10,\,1/\sqrt{97}]$) at disk $N\le 49$ (187 cells) and larger patches to push the exact exclusion bound below $1/\sqrt{97}$, handling split $D_6$ orbits strictly by vector $(m,n)$ for $N\ge 49$.
- Shrink `E1, E4, E5, E6` into smaller vertex-critical $\omega=3$ uncolorable cores and export independently checkable DRAT/LRAT proof certificates.
