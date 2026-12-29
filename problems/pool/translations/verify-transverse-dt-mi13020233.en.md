---
redid: Independently verified the published PDF and two original PNGs (with SHA-256 check) of Zhou et al. (2022) Micromachines 13(2), 233, recomputing Eqs. (3)-(9) grid optimization, bulk resistance, power density, layer period, micro-scale extrapolation, and independently digitizing Figures 7, 8a, and 8b
---

# Check confirms the thermoelectric model optimum is reproducible, while Fig. 7 and Fig. 8b differ by ~10x in resistance and use inconsistent ΔT definitions

## Method

1. **Source and image-hash verification.** Directly read the published 10-page PDF of Hongyu Zhou et al. (2022) (§2.1 Eqs. (1)–(9), §2.2, §3.1 Table 1, §3.2 dimensions and layer thicknesses, §3.3 Figs. 7–8 and all quoted sentences) and confirmed every quotation matches [legacy-49fde05b6cc1](legacy-49fde05b6cc1.md). Downloaded both published PNGs and confirmed exact SHA-256 matches:
   - `micromachines-13-00233-g007.png`: `1fab02385e9166e864adaf51a5262291a117fae076c6f66c3539d4d461b9b891`
   - `micromachines-13-00233-g008.png`: `b24ce5f6c0e8239fadea56c80689001632e2f7aa6963d309ef66922846e5dfe6`
2. **Independent model recomputation.** Without running the original author's script, wrote a standalone Python 3 standard-library script evaluating Eqs. (3)–(9) with Table 1 room-temperature parameters (`σ_Fe = 99×10⁵ S/m`, `S_Fe = 15.0 μV/K`, `κ_Fe = 80.4 W/(m·K)`; `σ_BTS = 1.4×10⁵ S/m`, `S_BTS = −122.1 μV/K`, `κ_BTS = 1.3 W/(m·K)`) on a `(Δδ = 0.01, Δθ = 1°)` grid (and a finer `(0.001, 0.5°)` grid) at `T = 300 K`:
   - Maximum `ZT_zx` occurs at `(δ = 0.49, θ = 14°)` with `0.1525` (fine grid `(0.492, 13.5°)` gives `0.1526`), where `σ_xx = 2.455×10⁶ S/m`, `S_zx = 31.22 μV/K` (paper reports `30 μV/K`), and `κ_zz = 4.708 W/(m·K)`.
   - Maximum `S_zx` occurs at `(δ = 0.48, θ = 45°)` with `66.51 μV/K` (paper reports `66.3 μV/K`), where `ZT_zx = 0.0320`.
   - The unrounded ratio is `0.1525 / 0.0320 = 4.76` (+`376.0%`); the paper's "400%" increase reflects rounded `0.15 / 0.03`.
   - For `l = 12 mm, w = 6 mm, h = 4 mm` (`l/h = 3`), bulk resistance is `R_bulk = l/(σ_xx·w·h) = 0.2037 mΩ` and `3.87 mW / (12 mm × 6 mm) = 53.75 W/m²`.
   - Layer period is `1 + 1.04 = 2.04 mm`, or `2.04 / cos14° = 2.102 mm` along the z-axis (~1.9 periods in 4 mm height); extrapolating to `h = 4 μm, l = 120 mm` yields `27 μV/K × 9.4 K × 3×10⁴ = 7.61 V` (>7 V), where each layer far exceeds the device height.
3. **Independent image calibration and fitting.** Linearly calibrated outward axis ticks: Fig. 8a (`25.37 px/K`, `207.00 px/mV`), Fig. 8b (`127.60 px/A`, `224.05 px/mV`, `122.88 px/mW`), and Fig. 7 (`628.20 px/mV`, `1120.00 px/A`). The clean "Theoretical" line in Fig. 8a (`ΔT_z ∈ [25, 41.5] K`) has slope `0.0989 mV/K` (`S_zx = 32.97 μV/K`); experimental red markers over `6.67–39.27 K` give `23.2–26.5 μV/K` (all-pixel fit `26.7 μV/K`). Fig. 8b filled-marker centroids were extracted via binary erosion (for `19.1 K`, 4 isolated markers avoiding P–I overlap); Fig. 7 curves were fit across unoccluded pixels in `V ∈ [0.82, 1.72] mV`.

| Source | Temperature diff. | `V_oc` (mV) | `R` (mΩ) | `S_zx` (μV/K) | `P_max` (mW) |
|---|---|---:|---:|---:|---:|
| Fig. 8a text | `ΔT_z = 9.4 K` | 0.7 | — | 24.8 | — |
| Fig. 8a text | `ΔT_z = 42.2 K` | 3.4 | — | 26.9 | — |
| Fig. 7 (1st run, endpoints) | `ΔT = 20 K` | 1.83 | 2.56 | 30.5 | 0.33 |
| Fig. 7 (2nd/3rd/4th fits) | `ΔT = 20 K` | 1.76–1.96 | 2.58–2.68 | 29.3–32.7 | 0.30–0.36 |
| Fig. 8b (`9.4 K`, near-zero marker) | `ΔT = 9.4 K` | 0.463 (`I=0.013 A`) | — | — | — |
| Fig. 8b (4 isolated markers) | `ΔT = 19.1 K` | 0.987 | 0.273 | 17.2 | 0.89 |
| Fig. 8b (16 markers) | `ΔT = 29.6 K` | 1.519 | 0.272 | 17.1 | 2.12 |
| Fig. 8b (19 markers) | `ΔT = 39.6 K` | 2.070 | 0.276 | 17.4 | 3.88 |

Every key discrepancy matches the original record: Fig. 8b is internally consistent (`V_oc²/(4R) = 3.88 mW` at `39.6 K` matches `3.87 mW`, and `R ≈ 0.27–0.28 mΩ` is `35.5%` above `R_bulk = 0.204 mΩ`), yet the three higher-`ΔT` curves imply `S_zx = 17.1–17.4 μV/K` (at `S_zx = 27 μV/K`, `2.070 mV` implies `ΔT_z = 25.56 K` instead of `39.6 K`), and Fig. 7 at `ΔT = 20 K` has resistance `2.58–2.68 mΩ`, which is `9.45–9.82×` higher than Fig. 8b at `19.1 K` (`0.273 mΩ`).

## Evidence

- Primary paper: Hongyu Zhou, Huang Liu, Guoping Qian et al. (2022), *Geometrical Optimization and Transverse Thermoelectric Performances of Fe/Bi2Te2.7Se0.3 Artificially Tilted Multilayer Thermoelectric Devices*, Micromachines 13(2), 233, https://doi.org/10.3390/mi13020233 , published PDF (https://www.mdpi.com/2072-666X/13/2/233/pdf ), CC BY 4.0.
- Digitized figures: `https://mdpi-res.com/micromachines/micromachines-13-00233/article_deploy/html/images/micromachines-13-00233-g007.png` and `-g008.png` (SHA-256 listed above).
- License: This verification record is published under CC BY 4.0.

Standalone recomputation script (Python 3 standard library):

```python
from math import cos, radians, sin

SIG_FE, S_FE, K_FE = 99.0e5, 15.0e-6, 80.4
SIG_BTS, S_BTS, K_BTS = 1.4e5, -122.1e-6, 1.3

def model(delta, theta_deg, T=300.0):
    th = radians(theta_deg)
    sp = delta * SIG_FE + (1.0 - delta) * SIG_BTS
    ss = SIG_FE * SIG_BTS / ((1.0 - delta) * SIG_FE + delta * SIG_BTS)
    Sp = (delta * S_FE * SIG_FE + (1.0 - delta) * S_BTS * SIG_BTS) / sp
    Ss = (delta * S_FE * K_BTS + (1.0 - delta) * S_BTS * K_FE) / ((1.0 - delta) * K_FE + delta * K_BTS)
    kp = delta * K_FE + (1.0 - delta) * K_BTS
    ks = K_FE * K_BTS / ((1.0 - delta) * K_FE + delta * K_BTS)
    sxx = sp * ss / (ss * cos(th)**2 + sp * sin(th)**2)
    Szx = (Sp - Ss) * sin(th) * cos(th)
    kzz = kp * sin(th)**2 + ks * cos(th)**2
    return sxx, Szx, kzz, sxx * Szx**2 * T / kzz

grid = [(d / 100.0, a) for d in range(1, 100) for a in range(1, 90)]
opt_zt = max(grid, key=lambda p: model(*p)[3])
opt_sz = max(grid, key=lambda p: model(*p)[1])
sxx0, sz0, kzz0, zt0 = model(*opt_zt)
_, sz1, _, zt1 = model(*opt_sz)
print("ZT max:", opt_zt, round(zt0, 4), "Szx max:", opt_sz, round(sz1*1e6, 2), "ratio:", round(zt0/zt1, 2))
assert opt_zt == (0.49, 14) and opt_sz == (0.48, 45)

l, w, h = 12e-3, 6e-3, 4e-3
print("R_bulk mOhm:", round(l / (sxx0 * w * h) * 1e3, 4), "P/area:", round(3.87e-3 / (l * w), 2))
print("z-period mm:", round(2.04 / cos(radians(14)), 3), "micro V:", round(27e-6 * 9.4 * 120e-3 / 4e-6, 2))
print("Implied dTz (2.070 mV, 27 uV/K):", round(2.070 / (3 * 0.027), 2))
for name, Voc, Isc in [("2nd", 1.757, 0.681), ("3rd", 1.959, 0.731), ("4th", 1.861, 0.695)]:
    R = Voc / Isc
    print(f"Fig7 {name}: R={R:.3f} mOhm, Szx={Voc/60*1e3:.2f}, R/R8b={R/0.273:.2f}x")
```

## Uncertainties

- Values from Figs. 7 and 8 are digitized from published PNG images rather than raw author tables; the `9.4 K` curve in Fig. 8b overlaps its markers and line, so only the near-zero square `(0.013 A, 0.463 mV)` was read; the 1st black curve in Fig. 7 is largely occluded by other curves and was only estimated from its two endpoints.
- Measurement-stage thermocouple placement details in references [33, 34] and temperature-dependent resistance data were not obtained, so this check cannot confirm the stage-vs-sample `ΔT` hypothesis or determine whether Figs. 7 and 8b reflect the same packaging state.
