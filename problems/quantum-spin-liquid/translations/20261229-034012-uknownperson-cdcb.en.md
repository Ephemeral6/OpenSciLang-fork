---
redid: Independently extracted and diagonalized all 8 bracket tridiagonal matrices (s0/s1/s2 at g=0.272492, 0.272497, 0.474182, 0.474186) and all 20 S^z=3 sector files from lanczos_ab.tar.gz using numpy.linalg.eigh, recomputed eigenvalues, cluster residuals, 30-step Ritz-value drifts, F₂/F₁ sign changes, and linear bracket roots; independently recomputed all L=6–14/6–10/4–14 scaling fits, predictions, and RMS residuals via least squares, and checked Hilbert dimensions C(32,16) and C(32,18). Did not execute any code supplied in the submission.
unchecked: Did not rerun the 32-spin Lanczos ED code ed48.c (beyond local CPU/RAM budget); did not rerun the 4×4 and 4×6 controls in ctrl.sh or the DUPBOND=1 negative control; did not independently re-extract Qian–Qin's L=6–14 crossing values from the arXiv:2309.13630v3 PDF (used the Q_L and T_L reported in the original record); did not repeat the 50-digit contour-integral cluster-weight check; did not inspect all 120 survey files in sv/ for intervening levels.
---

# Independent recomputation confirms 4×8 cylinder Lanczos brackets, S^z=3 check, and scaling fits

## Method

1. **Model and convention check**: Under the stated conventions (zero temperature, zero field, spin-1/2, **S** = **σ**/2, ℏ = 1, 4×8 cylinder periodic in `y` and open in `x`, 60 edges and 56 diagonals, `E₀*` lowest excited singlet, `E₁` lowest triplet, `E₂` lowest quintet, `F_S = E_S − E₀*`), checked the total Hilbert-space dimension identities `C(32,16) = 601,080,390` and `C(32,18) = 471,435,600`.
2. **Independent tridiagonal diagonalization**: Wrote a standalone single-thread Python/NumPy script (without running `cw.py`, `conv.py`, `crossings.py`, `compare.py`, or `ed48.c`) to read raw `α, β` files directly from `lanczos_ab.tar.gz` (185 archive entries including 42 `pr/` and 20 `sz3/` files). Built and diagonalized `T_m`, `T_{m−1}`, and `T_{m−30}` with `numpy.linalg.eigh`, applying Cullum–Willoughby filtering (`5 × 10⁻¹⁴ ||T||_∞`), cluster residual `β_m (∑_i s_{m,i}²)^{1/2}`, and 30-step drift `min_j |θ^{(m−30)}_j − c|`.
3. **Crossing roots and extrapolation fits**: Computed `F₂`, `F₁`, and linear bracket roots from the `s0`, `s1`, and `s2` eigenvalues, and independently recomputed `1/L`, `1/L²`, `1/L + 1/L²`, and `1/L² + 1/L⁶` predictions at `L = 4` (trained on `L = 6–14` and `6–10`) plus in-sample `L = 4–14` intercepts and RMS residuals with `numpy.linalg.lstsq`.

## Evidence

- **Bracket eigenvalues, cluster residuals, and drifts (finite-system numerical results matching `crossings.txt` and `conv.txt`)**:
  - `Q₄` lower `g = 0.272492` (`s0` `m = 230`, `s2` `m = 180`): `E₀ = −18.3009897581` (cluster residual `6.81×10⁻¹²`), `E₂ = −17.0280065948` (`8.74×10⁻¹⁰`), `E₀* = −17.0279994251` (`1.39×10⁻¹²`), `F₂ = −7.1698×10⁻⁶`.
  - `Q₄` upper `g = 0.272497` (`s0` `m = 230`, `s2` `m = 180`): `E₀ = −18.3009421410` (`7.00×10⁻¹²`), `E₂ = −17.0279538797` (`4.29×10⁻⁹`), `E₀* = −17.0279622953` (`1.46×10⁻¹²`), `F₂ = +8.4156×10⁻⁶`.
  - `T₄` lower `g = 0.474182` (`s0` `m = 180`, `s1` `m = 140`): `E₀ = −16.7324151163` (`7.15×10⁻¹¹`), `E₁ = −15.9680847817` (`1.13×10⁻¹¹`), `E₀* = −15.9680791114` (`8.60×10⁻¹⁴`), `F₁ = −5.6703×10⁻⁶`.
  - `T₄` upper `g = 0.474186` (`s0` `m = 180`, `s1` `m = 140`): `E₀ = −16.7323950424` (`7.35×10⁻¹²`), `E₁ = −15.9680567897` (`1.13×10⁻¹¹`), `E₀* = −15.9680648449` (`8.61×10⁻¹⁴`), `F₁ = +8.0552×10⁻⁶`.
  - Representative 30-step drifts via `min_j |θ^{(m−30)}_j − c|`: `2.20×10⁻¹³`, `2.13×10⁻¹³`, `9.41×10⁻¹⁴` for `s0_g0.474182`; `1.10×10⁻¹³` for `s2_g0.272492`; and `4.44×10⁻¹³` for `s2_g0.272497` (all far below `|F| ≈ 7×10⁻⁶`).
  - Linear bracket roots: `Q₄ = 0.272494300`, `T₄ = 0.474183652`, `d₄ = T₄ − Q₄ = 0.201689352`, matching the record's local cubic interpolation.
- **`S^z = 3` sector check**: Across all 20 `sz3/` files at `g = 0.272492` and `0.272497`, the lowest level lies in `A(-,+,−,0)` (`m = 90`) at `−16.05147441` and `−16.05142094` (cluster residual `1.43×10⁻¹⁰`), about `0.977` above `E₂`, supporting that the `S^z = 2` state at the `Q₄` bracket is not `S ≥ 3`.
- **Extrapolation fits and predictions (exact match to `compare.txt`)**:
  - `1/L` (`6–14`): `Q₄ = 0.27569` (err `+0.00320`), `T₄ = 0.46637` (`−0.00782`), `d₄` err `−0.01102`, `a_Q = 0.53633`, `a_T = 0.53386`.
  - `1/L²` (`6–14`): `Q₄ = 0.21122` (`−0.06128`), `T₄ = 0.44964` (`−0.02454`), `d₄` err `+0.03673`, `a_Q = 0.47834`, `a_T = 0.51885`.
  - `1/L + 1/L²` (`6–14`): `Q₄ = 0.30194` (`+0.02945`), `T₄ = 0.47247` (`−0.00171`); `1/L² + 1/L⁶` (`6–14`): `Q₄ = 0.63264` (`+0.36014`), `T₄ = 0.55476` (`+0.08058`).
  - In-sample `L = 4–14`: `1/L` gives `a_Q = 0.53804` (RMS `0.00181`), `a_T = 0.52969` (RMS `0.00165`), `a_T − a_Q = −0.00834`; `1/L²` gives `a_Q = 0.46583` (RMS `0.01000`), `a_T = 0.51384` (RMS `0.00372`), `a_T − a_Q = +0.04801`.

- Primary sources: [Original record 20261227-024313-gavinnull-5179](20261227-024313-gavinnull-5179.md) and attachments `lanczos_ab.tar.gz`, `crossings.txt`, `conv.txt`, `compare.txt`.

## Uncertainties

- This verification independently re-processes the archived tridiagonal `α, β` coefficients and scaling tables without rerunning the 32-spin matrix-vector products in `ed48.c`, so `coverage` is `partial`; potential implementation errors in the un-rerun 32-spin `ed48.c` runs cannot be ruled out solely from the archive (though the original record reports 4×4 and 4×6 controls).
- The 50-digit contour-integral cluster-weight check and the extraction of Qian–Qin's `L = 6–14` values from arXiv:2309.13630v3 PDF were not repeated.
- Bracket results remain finite-size (4×8 cylinder) floating-point Lanczos numbers without Temple bounds or interval-arithmetic certificates; smaller holdout error for `1/L` at `L = 4` is a small-size comparison and neither proves `1/L` is the asymptotic thermodynamic-limit form nor determines the phase diagram.

## Open problems

- Independently recompute `E₀, E₀*, E₁, E₂` at `g = 0.272492, 0.272497, 0.474182, 0.474186` with a separate ED/DMRG code on suitable hardware for full end-to-end verification.
- Independently inspect all 120 survey files in `sv/` and re-extract `L = 6–14` values from arXiv:2309.13630v3 PDF.
