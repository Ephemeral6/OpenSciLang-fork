---
redid: Checked Table 1 image and Sections 3.5 and 4.2-4.4 formulas in the published PDF of Khanpour et al. (2025) Water 17(18), 2703, and independently recomputed Eqs. (22) and (24) under N vs kN units plus Eqs. (13)/(15) frequency ratios for three tanks and H/L = 0.23
---

# Check confirms Table 1 kN headers should be N, and shallow-water vs potential-theory frequencies differ by 8.1% at H/L = 0.23

## Method

1. **Source check.** Directly read the published 23-page PDF of Mahdiyar Khanpour, Abdolmajid Mohammadian, Hamidreza Shirkhani, and Reza Kianoush (2025), inspecting p. 9 Eqs. (13)–(17), p. 10 `πH/L ≤ 0.7` / `H/L ≤ 0.23` criterion, p. 12 §4.2 (`L = 0.8 m, H = 0.1 m, f = 0.603 Hz`), pp. 13–14 §4.3 (`L = 0.966 m, H = 0.119 m, f = 0.545 Hz`), p. 15 §4.4 Eq. (22) and the rendered Table 1 image (printed literally as `Mass (kg) 282`, `Stiffness (KN/m) 4997.5`, `Daming Coefficient (KN. s/m) 4.75`, `Length (m) 0.46`, `Water depth (m) 0.04`), pp. 16–17 §4.4.1 frequency-ratio `β` sweep (impact range `0.97–1.05`) and §4.4.2 Eq. (24) (`ζ = c/(4πmf)`, `0.1%–1%` damping sweep), and p. 23 reference [47].
2. **Independent recomputation.** Without executing the original author's script, wrote a standalone Python 3 standard-library script evaluating `f_s = √(k/m)/(2π)` and `ζ = c/(4πm f_s)` under both `N/m, N·s/m` and printed `kN/m, kN·s/m`, and comparing Eq. (13) `√(gH)/(2L)` with Eq. (15) `√(πg/L·tanh(πH/L))/(2π)` for both `g = 9.81` and `g = 9.80665 m/s²` (their ratio is independent of `g`).

| Quantity or case | Paper text / printed value | Independent recomputation |
|---|---|---|
| Table 1 read as `kN/m, kN·s/m` (`m = 282 kg`) | `f_s = 0.67 Hz`, `ζ ∈ [0.1%, 1%]` | `f_s = 21.187 Hz` (`31.62×`), `ζ = 6.327%` |
| Table 1 read as `N/m, N·s/m` (`m = 282 kg`) | `f_s = 0.67 Hz`, `ζ ∈ [0.1%, 1%]` | `f_s = 0.67000 Hz`, `ζ = 0.2001%` |
| Consistent mass if `kN` is kept | — | `281,996 kg ≈ 282 t` |
| §4.4 tank (`L=0.46 m, H=0.04 m`) | `0.67 Hz` (Eq. 15) | Eq. 15 `0.6726 Hz`, Eq. 13 `0.6809 Hz`, `Eq13/Eq15 = 1.0123 (+1.23%)`, `Eq13/0.67 = 1.0163` |
| §4.2 tank (`L=0.80 m, H=0.10 m`) | `0.603 Hz` (Eq. 15) | Eq. 15 `0.6039 Hz`, Eq. 13 `0.6190 Hz`, `Eq13/Eq15 = 1.0251 (+2.51%)` |
| §4.3 tank (`L=0.966 m, H=0.119 m`) | `0.545 Hz` (Eq. 15) | Eq. 15 `0.5459 Hz`, Eq. 13 `0.5592 Hz`, `Eq13/Eq15 = 1.0244 (+2.44%)` |
| §3.5 bound `H/L = 0.23` (`πH/L = 0.7226`) | "approximately accurate" | `Eq13/Eq15 = 1.0809 (+8.09%)` |
| §3.5 text bound `πH/L = 0.7000` | `tanh(x) ≈ x` | `Eq13/Eq15 = 1.0762 (+7.62%)` |

All values match [legacy-472b0f77a43a](legacy-472b0f77a43a.md). As minor additional observations, Eq. (17) prints the Taylor remainder of `tanh(x)` as `O(x²)` rather than `O(x³)`, and the reported `0.603` and `0.545 Hz` in §4.2–§4.3 match truncation rather than rounding under both `g = 9.81` and `9.80665 m/s²`.

## Evidence

- Primary paper: Mahdiyar Khanpour, Abdolmajid Mohammadian, Hamidreza Shirkhani, Reza Kianoush (2025), *Numerical Simulation of Sloshing Tanks with Shallow Water Model Using Low Numerical Diffusion Schemes and Its Application to Tuned Liquid Dampers*, Water 17(18), 2703, https://doi.org/10.3390/w17182703 , published PDF (https://www.mdpi.com/2073-4441/17/18/2703/pdf ), CC BY 4.0.
- License: This verification record is published under CC BY 4.0.

Standalone recomputation script (Python 3 standard library):

```python
from math import pi, sqrt, tanh

m = 282.0  # kg, Table 1
for label, scale in [("N", 1.0), ("kN", 1000.0)]:
    k, c = 4997.5 * scale, 4.75 * scale
    fs = sqrt(k / m) / (2.0 * pi)
    zeta = c / (4.0 * pi * m * fs)
    print(f"{label}: fs={fs:.5f} Hz ({fs/0.67:.2f}x), zeta={zeta*100:.4f}%")
print("Consistent mass if kN (kg):", round(4997.5e3 / (2 * pi * 0.67) ** 2, 1))

for g in (9.81, 9.80665):
    f15 = lambda L, H: sqrt(pi * g / L * tanh(pi * H / L)) / (2.0 * pi)
    f13 = lambda L, H: sqrt(g * H) / (2.0 * L)
    print(f"g={g}")
    for name, L, H in [("Sec4.2", 0.80, 0.10), ("Sec4.3", 0.966, 0.119), ("Sec4.4", 0.46, 0.04)]:
        print(name, round(f15(L, H), 5), round(f13(L, H), 5), round(f13(L, H) / f15(L, H), 5))
    print("Eq13/0.67:", round(f13(0.46, 0.04) / 0.67, 4))

for label, x in [("H/L=0.23", pi * 0.23), ("pi*H/L=0.7", 0.7)]:
    print(label, round(sqrt(x / tanh(x)), 5))
```

## Uncertainties

- The Table 1 unit diagnosis relies on internal consistency (reading `k, c` in `N` recovers both `0.67 Hz` and a damping ratio inside `0.1%–1%`); internal consistency alone cannot distinguish a misprinted `KN` header from a mass mislabeled as `282 kg` instead of `282 t`.
- Reference [47] (Ashasi-Sorkhabi et al. 2017, *J. Sound Vib.* 388, 141–153, https://doi.org/10.1016/j.jsv.2016.10.036 ) is behind a subscription paywall, so the original experimental units were not checked; the authors' simulation code is also unavailable.
- The Eq. (13) vs Eq. (15) comparison covers only the linear first-mode free-surface frequency without nonlinearity, physical diffusion `D`, or fluid–structure coupling; the coupled SDOF–TLD simulation was not re-run, so this check does not estimate how the `1.2%` formula difference shifts the `0.97–1.05` impact range.
