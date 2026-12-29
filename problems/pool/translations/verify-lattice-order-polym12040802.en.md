---
redid: Independently digitized and recomputed the published PDF, HTML, and Figure 6 PNG of Chen et al. (2020) Polymers 12(4), 802, covering all lattice-constant pairings, effective-index mixing rules, Eq. (2) sphere-diameter checks, Bragg-Snell angle sensitivity, and fused-silica Sellmeier dispersion scale
---

# Independent check confirms the five printed lattice constants are reversed relative to position order

## Method

1. **Source check.** Directly inspected the published 9-page PDF of Ting-Hui Chen, Bing-Yau Huang, and Chie-Tong Kuo (2020) (§2 Eqs. (1)–(2), §3 Figs. 5–6 and final paragraph, §4 Conclusions) and its HTML version. Both versions contain identical text at the end of §3 reporting lattice constants of 198.6, 199.1, 200.2, 201, and 201.9 nm for positions 0–0.4 mm, while earlier text reports reflection peaks decreasing from 604 nm to 594 nm. No `correction` or `erratum` notice appeared in the downloaded HTML page.
2. **Independent digitization.** Downloaded the published `polymers-12-00802-g006.png` (3411×1157 px, SHA-256 prefix `b5b99a75c43a242d`), calibrated panel (b) linearly from the green 590 nm axis (x = 1995 px) and blue 610 nm axis (x = 3118 px; 56.15 px/nm), checked alignment against bottom ticks, and extracted centroids of the blue-circle connected components for positions 0–0.4 mm (plus −0.1 mm at 604.60 nm, 37.5% reflectance). Also extracted panel (a) red lasing peaks for cross-check: 604.41, 601.34, 599.02, 596.30, and 593.97 nm.
3. **Independent recomputation.** Without executing the original author's script, wrote a standalone Python 3 standard-library script to compute the implied effective index `n = λ/(2d)` under Eq. (1) (`m = 1`, normal incidence `sinθ = 1`), two mixing rules, Eq. (2) `d = √(2/3)a` sphere-diameter and wavelength checks, Bragg–Snell angle differences at 0.4 mm under that external assumption, and Malitson (1965) fused-silica Sellmeier dispersion over 594.3–604.0 nm.

| Position (mm) | Fig. 6b peak λ (nm) | Reflectance (%) | Printed d (nm) | Printed order n = λ/(2d) | Reversed order n = λ/(2d) |
|---:|---:|---:|---:|---:|---:|
| 0 | 604.01 | 60.0 | 198.6 | 1.5207 | 1.4958 |
| 0.1 | 601.28 | 65.7 | 199.1 | 1.5100 | 1.4957 |
| 0.2 | 598.95 | 70.5 | 200.2 | 1.4959 | 1.4959 |
| 0.3 | 595.84 | 68.7 | 201.0 | 1.4822 | 1.4963 |
| 0.4 | 594.28 | 68.1 | 201.9 | 1.4717 | 1.4962 |

Key results match [legacy-bdbcf12dc24e](legacy-bdbcf12dc24e.md) across all checked findings:

- **Order test:** Pairing in printed order yields `n` dropping monotonically from 1.5207 to 1.4717 (relative spread `(max−min)/min = 3.33%`). Reversing `d` gives `n = 1.4960 ± 0.0003` (relative spread `0.041%`, consistent with ~`0.05%` within digitization uncertainty).
- **Mixing rules and Eq. (2):** With `n_SiO2 = 1.45` and `n_NOA = 1.64`, `φ = 0.74` gives volume-average `n_lin = 1.4994` and permittivity-average `n_eps = 1.5017` (exact FCC packing `π√2/6 = 0.74048` gives `1.4993` and `1.5016`). For `a = 240 nm` (`d = 195.96 nm`), predicted normal-incidence peaks are `587.6–588.5 nm`, below all observed peaks; printed `d` values imply contacting diameters `243.23–247.28 nm` (1.3%–3.0% above 240 nm).
- **Bragg–Snell sensitivity (external assumption):** Fixing `594.28 nm` at 0.4 mm and comparing `A = (198.6 nm, 1.4962)` vs `B = (201.9 nm, 1.4717)` produces wavelength differences of `0.00, 1.18, 2.53, and 4.11 nm` at external angles 0°, 30°, 45°, and 60°, matching the original's `1.2, 2.5, and 4.1 nm`.
- **Dispersion scale:** Using standard published Malitson (1965) fused-silica Sellmeier coefficients gives `Δn = 3.24×10⁻⁴` (`Δn/n = 2.22×10⁻⁴`) over 594.3–604.0 nm, which is `1/72.4` of the observed relative blue shift `9.73/604.0 = 1.61%`, matching "~1/70".

## Evidence

- Primary paper: Ting-Hui Chen, Bing-Yau Huang, Chie-Tong Kuo (2020), *Position Dependence of Emission Wavelength of a SiO2 Colloidal Photonic-Crystal Laser*, Polymers 12(4), 802, https://doi.org/10.3390/polym12040802 , published PDF (https://www.mdpi.com/2073-4360/12/4/802/pdf ) and HTML (https://www.mdpi.com/2073-4360/12/4/802/htm ), CC BY 4.0.
- Digitized figure: `https://mdpi-res.com/polymers/polymers-12-00802/article_deploy/html/images/polymers-12-00802-g006.png` (3411×1157 px).
- Dispersion reference: I. H. Malitson (1965), *J. Opt. Soc. Am.* 55, 1205, https://doi.org/10.1364/JOSA.55.001205 .
- License: This verification record is published under CC BY 4.0.

Standalone recomputation script (Python 3 standard library):

```python
from math import pi, radians, sin, sqrt

lam_6b = [604.01, 601.28, 598.95, 595.84, 594.28]
d_printed = [198.6, 199.1, 200.2, 201.0, 201.9]

def n_eff(lam_nm, d_nm):
    return lam_nm / (2.0 * d_nm)

def rel_spread(vals):
    return (max(vals) - min(vals)) / min(vals)

n_fwd = [n_eff(l, d) for l, d in zip(lam_6b, d_printed)]
n_rev = [n_eff(l, d) for l, d in zip(lam_6b, d_printed[::-1])]
print("Forward:", [round(x, 4) for x in n_fwd], f"{rel_spread(n_fwd)*100:.3f}%")
print("Reverse:", [round(x, 4) for x in n_rev], f"{rel_spread(n_rev)*100:.3f}%")
assert rel_spread(n_fwd) > 0.03 and rel_spread(n_rev) < 0.001

for label, phi in [("0.74", 0.74), ("FCC", pi * sqrt(2) / 6)]:
    n_lin = phi * 1.45 + (1.0 - phi) * 1.64
    n_eps = sqrt(phi * 1.45**2 + (1.0 - phi) * 1.64**2)
    d240 = sqrt(2.0 / 3.0) * 240.0
    print(label, round(n_lin, 4), round(2*n_lin*d240, 2), round(n_eps, 4), round(2*n_eps*d240, 2))
print("implied a:", [round(d / sqrt(2.0 / 3.0), 2) for d in d_printed])

lam04 = lam_6b[-1]
A, B = (198.6, n_eff(lam04, 198.6)), (201.9, n_eff(lam04, 201.9))
for deg in (0, 30, 45, 60):
    diff = 2*A[0]*sqrt(A[1]**2 - sin(radians(deg))**2) - 2*B[0]*sqrt(B[1]**2 - sin(radians(deg))**2)
    print(deg, round(diff, 2))

def n_fused_silica(lam_um):
    l2 = lam_um**2
    return sqrt(1 + 0.6961663*l2/(l2-0.0684043**2) + 0.4079426*l2/(l2-0.1162414**2) + 0.8974794*l2/(l2-9.896161**2))

dn = n_fused_silica(0.5943) - n_fused_silica(0.6040)
print("dn:", f"{dn:.2e}", "ratio:", round(((lam_6b[0]-lam_6b[-1])/lam_6b[0]) / (dn/n_fused_silica(0.5943)), 1))
```

## Uncertainties

- Figure 6b wavelengths come from pixel-centroid digitization of the published PNG and may differ from raw author data by roughly ±0.3 nm; using Figure 6a red lasing peaks shifts positions 0 and 0.3 mm by ~0.4–0.5 nm without changing the forward-vs-reversed conclusion.
- The fused-silica dispersion check uses standard published Malitson (1965) Sellmeier coefficients for order-of-magnitude reference only, without directly retrieving the 1965 JOSA PDF; Stöber silica spheres differ from fused silica in refractive index.
- The paper does not disclose its exact mixing formula, particle-size distribution, or raw spectra; Figure 5b SEM images were only inspected visually without quantitative center-to-center spacing measurements, so neither this check nor the original record adjudicates the coffee-ring mechanism or distinguishes spacing vs effective-index changes.
