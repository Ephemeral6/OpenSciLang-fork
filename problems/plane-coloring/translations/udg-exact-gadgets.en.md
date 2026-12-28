# Exact Q(sqrt(3), sqrt(11)) chromatic numbers and 4-color constraints for five unit-distance gadgets

## Method

This record addresses the "start with four points" and "find stronger constraints" tasks of [plane-coloring](plane-coloring.md), constructing and exhaustively verifying five classic and glued unit-distance gadgets in the exact algebraic field $\mathbb{Q}(\sqrt{3},\sqrt{11})$: the four-point diamond $D_4$ (with edge-deletion control $C_4$), the Moser spindle $M_7$, the Golomb graph $G_{10}$, the three-diamond fan $F_{10}$, and the reflected double Moser spindle $G_{12}$.

All steps use `SymPy` symbolic coordinates and exact algebraic simplification (`sp.simplify((p[0]-q[0])**2 + (p[1]-q[1])**2)`):
1. **Distinctness and unit-edge generation:** Every vertex pair in each graph is tested for $d^2 \neq 0$, and unit edges are decided strictly by exact symbolic equality $d^2 = 1$ (zero floating-point distance comparisons).
2. **Exhaustive coloring and constraint checks:** An exact backtracking solver `exact_colorings` with the minimum-remaining-values (MRV) heuristic exhausts proper $k$-colorings under symmetry breaking (fixing `col[0]=0`, and `col[1]=1` when $(0,1)$ is an edge, unless overridden by `fixed`), separating explicit valid colorings from exhaustive impossibility proofs.
3. **Environment and command:** Python 3.12.3, SymPy; run in the attachment directory:

```sh
python -u udg_exact_gadgets.py
```

Total runtime was 2.22 s, and all assertions passed.

## Evidence

Complete standard output is in attachment `udg_gadgets_out.txt`, and the self-contained script is `udg_exact_gadgets.py` (both written for this record, CC BY 4.0).

1. **Four-point diamond $D_4$ and edge-deletion control $C_4$ (in $\mathbb{Q}(\sqrt{3})$, proved):**
   - Vertices: $(0,0),\ (1,0),\ (1/2,\sqrt{3}/2),\ (1/2,-\sqrt{3}/2)$.
   - Exact unit edges (5): `[(0,1),(0,2),(0,3),(1,2),(1,3)]`; the sole non-edge $(2,3)$ has squared distance $3$ (distance $\sqrt{3}$).
   - Exhaustive results: 2-colorings $=0$; 3-colorings with `v0=0,v1=1` $=1$ (sample `[0,1,2,2]`); 3-colorings with `col[2]!=col[3]` $=0$. Thus $\chi(D_4)=3$ and every 3-coloring forces `col[2]==col[3]`.
   - **Edge-deletion control $C_4 = D_4 \setminus \{(0,1)\}$:** 4 unit edges `[(0,2),(0,3),(1,2),(1,3)]`, 2-colorings $=1$ (sample `[0,0,1,1]`); 3-colorings exist with both `col[2]!=col[3]` (sample `[0,0,1,2]`) and `col[2]==col[3]` (sample `[0,0,1,1]`), so the monochromatic constraint vanishes.

2. **Moser spindle $M_7$ (in $\mathbb{Q}(\sqrt{3},\sqrt{11})$, proved):**
   - Construction: start from base diamond `[(0,0), (√3/2,1/2), (√3/2,-1/2), (√3,0)]` and rotate its three non-origin vertices around the origin by $\theta$ with $\cos\theta=5/6,\ \sin\theta=\sqrt{11}/6$, making the distance between outer tips $(3,6)$ exactly $1$.
   - Size and edges: $n=7$, 11 exact unit edges: `[(0,1),(0,2),(0,4),(0,5),(1,2),(1,3),(2,3),(3,6),(4,5),(4,6),(5,6)]`.
   - Chromatic number: exhaustive 3-colorings $=0$; explicit 4-coloring sample `[0,1,2,0,1,2,3]`, so $\chi(M_7)=4$.
   - Marked-pair 4-color constraint: for the two non-edge pairs $(0,3)$ and $(0,6)$ (both at distance $\sqrt{3}$), across all 4 boolean patterns of (`col[0]==col[3]`, `col[0]==col[6]`):
     - `(True, True)`: 0 (impossible, since $(3,6)$ is a unit edge);
     - `(True, False)`: exists, sample `[0,1,2,0,1,2,3]`;
     - `(False, True)`: exists, sample `[0,1,2,3,1,2,0]`;
     - `(False, False)`: exists, sample `[0,1,2,3,1,3,2]`.
   - Exact counts (fixing `col[0]=0`, grouped by `(col[3], col[6])`): 12 colorings for each of the 6 pairs containing `0` (72 total) and 4 colorings for each of the 6 pairs avoiding `0` (24 total), summing to 96.

3. **Golomb graph $G_{10}$ (in $\mathbb{Q}(\sqrt{3},\sqrt{11})$, proved):**
   - Construction: wheel $W_7$ formed by center $O=(0,0)$ and regular hexagon $H_0,\dots,H_5$ on the unit circle (indices 1–6), plus an inner unit equilateral triangle $A_0,A_1,A_2$ (indices 7–9) with $A_0=(1/6,\sqrt{11}/6)$ and $A_1,A_2$ obtained by $120^\circ$ rotations, so each $(H_{2k}, A_k)$ has exact length $1$.
   - Size and edges: $n=10$, 18 exact unit edges: `[(0,1),(0,2),(0,3),(0,4),(0,5),(0,6),(1,2),(1,6),(1,7),(2,3),(3,4),(3,8),(4,5),(5,6),(5,9),(7,8),(7,9),(8,9)]`.
   - Chromatic number: exhaustive 3-colorings $=0$; explicit 4-coloring sample `[0,1,2,1,2,1,2,0,2,3]`, so $\chi(G_{10})=4$.
   - Exact 4-color constraint (fixing `O=0, H0=H2=H4=1`): avoiding color `0` on `{A0,A1,A2}` yields count `0` (impossible), whereas hitting color `0` exists (`[0,1,2,1,2,1,2,0,2,3]`). Contrapositively, in any 4-coloring, if $O$'s color avoids $\{A_0,A_1,A_2\}$, then the even triple $\{H_0,H_2,H_4\}$ must use at least 2 colors. It was also verified that a strictly 2-colored outer hexagon `(1,2,1,2,1,2)` extends to a valid 4-coloring.

4. **Three-diamond fan $F_{10}$ (in $\mathbb{Q}(\sqrt{3},\sqrt{11})$, proved):**
   - Construction: sharing origin $O$, place diamond $D_0$ together with its copies rotated by $+\theta$ and $-\theta$ around the origin ($\cos\theta=5/6,\ \sin\theta=\sqrt{11}/6$).
   - Size and edges: $n=10$, 17 exact unit edges; the outer tips $(6,9)$ lie at exact distance $\sqrt{33}/3 \approx 1.91485422$.
   - Exact 4-color patterns (fixing `col[0]=0`, testing `(3==0, 6==0, 9==0)`): 5 of 8 boolean patterns are allowed—`(0,0,0), (0,0,1), (0,1,0), (0,1,1), (1,0,0)`—and 3 are excluded—`(1,0,1), (1,1,0), (1,1,1)` (reflecting the unit edges $(3,6)$ and $(3,9)$).

5. **Reflected double Moser spindle $G_{12}$ sharing an outer edge (in $\mathbb{Q}(\sqrt{3},\sqrt{11})$, proved):**
   - Construction: reflect the remaining 5 vertices of $M_7$ symbolically across the line through outer edge $(3,6)$.
   - Size and edges: $n=12$, 21 exact unit edges; the two marked apexes $(0,7)$ lie at exact distance $\sqrt{11} \approx 3.31662479$.
   - Exhaustive results: 3-colorings $=0$; 4-colorings exist with both `col[0]==col[7]` (sample `[0,1,2,0,2,3,1,0,1,2,2,3]`) and `col[0]!=col[7]` (sample `[0,1,2,0,2,3,1,3,1,2,0,2]`), so reflecting a double spindle across a single outer edge cannot force the two apexes to share or differ in color under 4-colorings.

**Attachments** (`problems/plane-coloring/files/udg-exact-gadgets/`):
- `udg_exact_gadgets.py`: exact symbolic coordinate construction, distinctness check, unit-edge decision, and MRV exhaustive backtracking proof script.
- `udg_gadgets_out.txt`: full standard output log of the script above.

## Uncertainties

- All five graphs satisfy $\chi \le 4$ and **do not establish** a new lower bound ruling out 4- or 5-colorings of the full plane; they serve as a verifiable exact building-block library and positive/negative controls (for instance, $G_{12}$ rules out single-edge-reflected double spindles as 4-color equality/inequality gates).
- Exhaustive unsatisfiability results were not exported as standalone SAT unsatisfiability certificates (DRAT/LRAT) and rely on a custom Python backtracker plus SymPy; although simple and reproducible in 2.2 s, independent verification with another solver is recommended.
- For `G12`, total 4-coloring counts were not enumerated; only `limit=1` existence witnesses were produced for `0==7` and `0!=7`.

## Open problems

- Using `M7`, `G10`, and `F10` in $\mathbb{Q}(\sqrt{3},\sqrt{11})$ or higher extensions, find a minimal exact unit-distance gadget that forces two non-adjacent marked vertices to share (or differ in) color across all 4-colorings (analogous to $D_4$ for 3-colorings).
- Generate and cross-check independent DRAT/LRAT unsatisfiability certificates for larger non-5-colorable candidate graphs.
