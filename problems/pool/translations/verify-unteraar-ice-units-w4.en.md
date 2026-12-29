---
redid: Directly downloaded Bauder (2001) PDF and all 7 GLAMOS r2020–r2026 archives (all SHA-256 verified), visually transcribed all 131 Table A.1 cells from rendered PDF pages 157–158, and independently ran a pure-stdlib script checking all 109 stake-year pairings, the 98 strict matched-date mean ablation, 18 intermediate matches, 49 control keys, error formulas, and the r2021 precision test
unchecked: Did not independently check the visual reading of Figure 3.5 on Bauder (2001) p. 41, Geibel et al. (2022) page citations, or the 365/365.25/366 day-scaling and 43 cross-year subset sensitivity checks
---

# Independent check across seven GLAMOS releases confirms 98 Unteraar records exceed ice-thickness conversion by 11.09%

## Method

1. **Primary source download and SHA-256 check.** Directly downloaded Andreas Bauder (2001) VAW Mitteilungen 169 PDF (SHA-256 `ff26224eac5e918ff5485e0df55c389baa4b31d0a0b43831c83531f4e5490478`) and all 7 GLAMOS point mass-balance ZIP archives (`r2020–r2026`), confirming every SHA-256 matches the original record.
2. **Visual transcription of Table A.1.** Without using `pdftotext` (avoiding dropped `c` in `cm`), inspected high-resolution rendered PDF pages 157–158 (book pp. 155–156), confirmed the caption and all three column headers read `[cm Eis]`, and transcribed all 131 non-empty cells (43, 42, 46 for 1997, 1998, 1999).
3. **Independent pure-stdlib recomputation.** Without executing the original author's `unteraar.py`, ran `verify_unteraar.py` to test row-wise `(R, W)` mappings across all 7 versions of `annual/unteraar_annual.dat` (109 rows each), the 98 strict matched-date mean, 49 cross-glacier control keys, 18 `r2021` intermediate matches, error formulas, `C3` (`71/109`), and the `r2021` intermediate precision test (`k = 0..4`).

| GLAMOS release | Stake 100 (1998) `(R, W, D, E)` | 98-row mean `W` (mm) | 109-row mean `E` (mm) | `max\|9R−W\|` | Controls (max diff) | Pair / `E` hits |
|---|---|---:|---:|---:|---:|---:|
| r2020, r2021 | `(-8022, -7220, 1443, 1444)` | −3835.51 | 796.50 | 64978 | 49 (4) | 109 / 109 |
| r2022, r2023 | `(-8022, -72198, 1082, 1083)` | −38351.48 | 598.07 | 0 | 49 (0) | 109 / 109 |
| r2024–r2026 | `(-802, -7219, 108, 117)` | −3834.63 | 75.41 | 7 | 49 (0) | 109 / 109 |

Every checked quantity matches [unteraar-ice-units](unteraar-ice-units.md):

- **98 strict matched-date mean:** Using Table A.1 `[cm Eis]` and `ρ = 900 kg/m³` gives `mean(9B) = −3451.96 mm w.e.`; `r2024–r2026` all give `mean(W) = −3834.63 mm w.e.`, difference `−382.67 mm w.e.`, **11.09%** larger in magnitude.
- **Row-wise mapping:** Across the 98 `r2024–r2026` rows, 12 satisfy `W = 10B` and 86 satisfy `W = 10B + 1`; `W − 9B` spans `[−721, −65] mm w.e.`. Using `ρ = 917 kg/m³` still leaves a minimum absolute gap of `53.78 mm`. Allowing `±u cm` recovers `3/98` within `9u+1` and `6/98` when also adding archive `E`.
- **Controls and errors:** `r2021` intermediate yields 18 matches (all `R=B, ρ=1000, dq=5, W=10B`). Un-truncated 2% error on `r2021` averages `92.65 mm`, ratio `8.597` to the archive mean (row range `2.964–9.547`, median `8.727`). Direct `T(0.02×9×|R|)` hits `71/109`. Rounding `10|W|/9` to `k = 0..4` decimal places gives `109/109` for `D` at all `k`, misses only `('211', 1999)` for `E` at `k = 0, 1`, and hits `109/109` for `k ≥ 2`. In `r2022–r2026`, `D` equals the largest integer strictly below `0.015|W|` for `109/109` rows.

## Evidence

- Andreas Bauder (2001), *Bestimmung der Massenbilanz von Gletschern mit Fernerkundungsmethoden und Fliessmodellierungen*, VAW Mitteilungen 169, pp. 155–156 Table A.1 (PDF pp. 157–158), https://ethz.ch/content/dam/ethz/special-interest/baug/vaw/vaw-dam/documents/das-institut/mitteilungen/2000-2009/169.pdf .
- Glacier Monitoring Switzerland (GLAMOS), *Swiss Glacier Point Mass Balance Observations* `r2020–r2026` (CC BY 4.0), https://doi.glamos.ch/data/massbalance_point/ .
- Verification attachments (`problems/pool/files/verify-unteraar-ice-units-w4/`):
  - `verify_unteraar.py`: standalone pure-stdlib script containing the visually transcribed 131-cell Table A.1.
  - `verify_unteraar.out.txt`: execution log.
- License: This verification record and attached script are published under CC BY 4.0; raw GLAMOS and Bauder files are not redistributed.

## Uncertainties

- Visual reading of Bauder (2001) Figure 3.5 (p. 41), Geibel et al. (2022) page citations, the `365/365.25/366` day-scaling check, and the 43 cross-year subset mean were not independently re-checked.
- Row-wise formulas reproduce archived values but cannot establish the exact execution order of GLAMOS production code; undisclosed field-book snow or stake corrections would alter the physical interpretation.
