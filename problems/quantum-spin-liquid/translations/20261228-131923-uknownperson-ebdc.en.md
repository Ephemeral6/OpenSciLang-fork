---
redid: Directly checked the arXiv abstract pages and HTML full texts of all three papers cited in the topic background: Liu et al. (arXiv:2009.01821v4), Qian & Qin (arXiv:2309.13630v3), and Zhang et al. (arXiv:2611.09881v2). Answered all five questions (identity and version, model, key numbers and uncertainties, method/boundary/max size, and accuracy of the background wording with verbatim quotes), explicitly separating statements written in the papers from interpretation. Journal-typeset PDF page numbers were not checked.
---

# Citation check done: QSL background summaries are accurate, though Liu et al.'s 0.45–0.56 range is omitted

This record checks the arXiv abstract pages (including submission histories) and HTML full texts of the three papers cited in the `quantum-spin-liquid` topic background (accessed 2026-12-28). Of the three background statements, those on **Qian & Qin** and **Zhang et al.** are **accurate**, while the statement on **Liu et al.** is **partially accurate** (qualitatively right, but omits the gapless spin-liquid interval `0.45 ≲ J_2/J_1 ≲ 0.56` and the VBS interval `0.56 ≲ J_2/J_1 ≤ 0.61`). Explicit statements from the papers are separated from interpretation below; no claim is made on the true phase diagram.

## Method

Downloaded and parsed the arXiv abstract (`abs`) and HTML full-text (`html`) pages of all three papers (no journal PDFs inspected):
1. [arXiv:2009.01821v4](https://arxiv.org/abs/2009.01821) (v1 2020-09-03, v4 2021-10-23)
2. [arXiv:2309.13630v3](https://arxiv.org/abs/2309.13630) (v1 2023-09-24, v3 2024-04-07)
3. [arXiv:2611.09881v2](https://arxiv.org/abs/2611.09881) (v1 2026-11-06, v2 2026-12-15)

Used a lightweight single-threaded Python script to extract titles, authors, submission histories, Hamiltonians, critical values, methods, boundary conditions, and verbatim quotes.

## Evidence

### 1. Summary table covering items 1–4

| Item | Liu et al. (`2009.01821v4`) | Qian & Qin (`2309.13630v3`) | Zhang et al. (`2611.09881v2`) |
|---|---|---|---|
| **1. Identity & version** | *Gapless quantum spin liquid and global phase diagram of the spin-1/2 $J_1$-$J_2$ square antiferromagnetic Heisenberg model*; first author Wen-Yuan Liu (6 authors); v1 2020, v4 2021-10-23. Matches "Liu et al." (`abs`, `html` header) | *Absence of spin liquid phase in the $J_1$-$J_2$ Heisenberg model on the square lattice*; authors Xiangjian Qian, Mingpu Qin; v1 2023, v3 2024-04-07. Matches "Qian & Qin" (`abs`, `html` header) | *Unraveling square and kagome lattice frustrated magnetism by scalable tensor networks*; first author Xing-Yu Zhang (with Jutho Haegeman, Yuchi He); v1 2026-11-06, v2 2026-12-15. Matches "Zhang et al. (2026)" (`abs`, `html` header) |
| **2. Model** | **Same model**: zero-temperature, zero-field spin-1/2 square-lattice $J_1$-$J_2$ AFM Heisenberg model, $J_1,J_2>0$, Eq. (1) (explicit) | **Same model**: square-lattice $J_1$-$J_2$ Heisenberg model with no extra couplings or field (explicit in Abstract & text) | **Two models**: the same zero-field square-lattice $J_1$-$J_2$ Heisenberg model (explicit Hamiltonian) **plus** the **kagome-lattice Heisenberg model** (explicit in title & Abstract) |
| **3. Key numbers & errors** | Nonmagnetic region **`0.45 ≲ J_2 ≤ 0.61`**: **gapless QSL for `0.45 ≲ J_2 ≲ 0.56`**, **VBS for `0.56 ≲ J_2 ≤ 0.61`** (text & Abstract; uses `≲`/`≤` without formal `±` error bars in the quoted line) | Direct Néel–VBS transition **`J_2/J_1 = 0.535(3)`** (from linear-fit extrapolations `J_2^{c_1}=0.537(4)` and `J_2^{c_2}=0.533(1)`); first-order VBS–stripe transition at **`0.610(5)`** (Abstract, text). *Interpretation*: per standard physics notation, `(3)` denotes uncertainty in the last digit (`0.535 ± 0.003`) | Extrapolated $m^2$ turns negative (Néel order absent) for **`J_2/J_1 ≥ 0.49`**; at **`J_2/J_1 = 0.5`**, energy per site **`E = -0.4967446(18)`** (§II Fig. 1c & Abstract); indicates linear-dispersion gapless state near `0.5` with competing scenarios for the intermediate regime (no single QSL-interval endpoint quoted) |
| **4. Method, BC & max size** | **Finite PEPS** (tensor network), **open boundary conditions (OBC)**, up to **`24 × 24`** sites (benchmarked against DMRG on smaller sizes; Abstract, text) | **DMRG** (up to 60,000 U(1) states) and **FAMPS** (up to 22,000 U(1) states on `14×28`); **cylinders (CBC)** up to width **`14` (`14×28`)**, compared with **`L×L` torus (PBC)** data (Abstract, text) | **Variational infinite 2D tensor network (iPEPS)** directly in the **thermodynamic limit** (infinite lattice, no finite boundary), up to **`D=16`**, environment **`χ=1024`** (Abstract, Fig. 1 & text) |

### 2. Evaluation of the three background statements with verbatim quotes

1. **"Liu et al. reported a gapless spin-liquid interval" — Partially accurate (missing interval endpoints and geometry).**
   - Explicit quote (text): "`The nonmagnetic region is 0.45 ≲ J_2 ≤ 0.61, and it is a gapless spin liquid phase for 0.45 ≲ J_2 ≲ 0.56 and a VBS phase for 0.56 ≲ J_2 ≤ 0.61.`"
   - Suggested revision: include the interval `0.45 ≲ g ≲ 0.56` (optionally also noting VBS `0.56 ≲ g ≤ 0.61` and `24×24` OBC finite PEPS).
2. **"Qian & Qin used finite-size scaling of level crossings to propose a direct transition from Néel AFM to VBS near $g=0.535(3)$" — Accurate.**
   - Explicit quote (Abstract): "`Through careful finite size scaling of the level crossing points, we find a direct phase transition between the Néel AFM and VBS phases at J_2/J_1 = 0.535(3), suggesting the absence of an intermediate spin liquid phase.`"
   - Optional note: they also interpret this continuous transition as a deconfined quantum critical point (DQCP) and report the VBS–stripe first-order transition at `0.610(5)`.
3. **"Zhang et al. (2026) find Néel order vanishes for $g\ge0.49$, near $g=0.5$ looks like a gapless state, and multiple interpretations remain for the intermediate regime" — Accurate.**
   - Explicit quote (§II Fig. 1 discussion): "`When the extrapolation instead gives an unphysical negative value of m^2, it indicates the absence of Néel order; this occurs in our data for J_2/J_1 ≥ 0.49.`"
   - Explicit quote (Abstract): "`For the model near J_2/J_1 = 0.5, and the kagome lattice Heisenberg model, our data indicate linear-dispersion gapless states. ... our data indicate a stable gapless spin liquid on the kagome lattice, and competing scenarios for the intermediate regime of the square-lattice model.`"
   - Optional note: the method is infinite-system variational `iPEPS` (`D≤16, χ=1024`), and the paper also studies the kagome model.

## Uncertainties

- Checks used the arXiv HTML full texts and abstract pages; journal-published PDFs and page numbers were not checked.
- Reading `(3)` in `0.535(3)` as `±0.003` (from finite-size linear extrapolation) follows standard convention and is marked as interpretation; we did not check whether the supplementary material breaks down bootstrap vs. truncation errors separately.
- Zhang et al.'s `0.49` statement relies on extrapolating finite bond-dimension `iPEPS` (`D≤16`) to `1/ξ → 0`.
- This record checks literature attribution only and does not evaluate the physical phase diagram.

## Open problems

- Cross-check the journal-published versions (and supplementary error analyses) of `2009.01821` and `2309.13630` if page-exact references are needed.
- Verify the citation `arXiv:2612.20042` (`E = −0.4976960(3)` on the 10×10 periodic lattice) listed in the topic's Open problems section.
