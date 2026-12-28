# Force-balanced two-endpoint LJ argument capped at <= 0.784 (proved); <= 0.780 unattained (numerical)

## Method

This record addresses open problem #2 of [lj-two-endpoint-limit](lj-two-endpoint-limit.md) and [20261227-035722-gavinnull-7632](20261227-035722-gavinnull-7632.md): if we impose **exact force balance $F(x_1) = F(x_2) = (0,0,0)$ on top of pair spacing $d_{ij} \ge a$ and simultaneous endpoint energies $E(x_1) \le -1,\ E(x_2) \le -1$**, what is the upper limit on the minimal distance such an argument can prove? Throughout, $V(r) = r^{-12} - 2r^{-6}$ counting each pair once, for arbitrary finite configurations (no periodicity or stationarity of other atoms is assumed).

1. **Symmetry and heuristic search (numerical only):** Using `lj_force_balance_d2h.py`, construct strictly $D_{2h}$-symmetric configurations with fixed closest pair $x_1 = (-a/2, 0, 0)$ and $x_2 = (+a/2, 0, 0)$, generating all other atoms by reflecting representatives across the $x,y,z$ planes. Exact $D_{2h}$ symmetry **identically guarantees** $E(x_1) = E(x_2)$, $F_y(x_1) = F_z(x_1) = F_y(x_2) = F_z(x_2) = 0$, and $F_x(x_2) = -F_x(x_1)$.
   - At $R_{\text{free}} = 3.5$, run 4-core parallel `L-BFGS-B` continuation with exact analytical gradients (finite-difference relative error `3.65e-09`), comparing `minE` (directly minimizing $E_1$) and `hinge` (energy term $100\max(0,E_1+1.02)^2 + 0.01E_1$) across $a \in \{0.750, 0.760, 0.770, 0.780, 0.784, 0.790, 0.795, 0.800\}$.
   - Compared with an earlier $R_{\text{free}}=2.7$ inversion-symmetric probe (which reached `E1=-1.842655` at `a=0.800`), `D_{2h}` with `hinge` produced a 422-point witness right at `a = 0.784 = 98/125` (`E1=-1.061391, Fx1=-3.21e-07`).
2. **Exact integer/rational + 50-digit interval + Intermediate Value Theorem (IVT) zero-force proof (proved):** A standalone script `verify_fb_d2h_ivt.py`:
   - Expands all 422 exact integer coordinates and $a = 98/125$ using common integer scale $S = 2 L \cdot q_a$ ($L = 2^{30}, q_a = 125, S = 268435456000$), verifying all `88,831` squared pair distances $\ge a^2$ in exact integers.
   - Verifies exact rational $E(x_1) = E(x_2) \le -1$, $F_y(x_1) = F_z(x_1) = 0$, and the exact sign of $F_x(x_1)$ (`< 0` at start).
   - Shifts the single well-cleared 2-point $x$-axis orbit `k=30` (`(±x, 0, 0)`) by `dt_int = -157` (`Δx = -157/S ≈ -5.85×10⁻¹⁰`), verifies via **exact integer uniform triangle inequality** that all `88,831` pairs remain $\ge a$ everywhere along the segment, bounds $E_1(t) \le -1.0613907429 < -1$ uniformly across the entire segment with **50-digit `mpmath.iv`**, and proves $F_x(x_1) > 0$ at the shifted endpoint in exact `Fraction`. By IVT, an exact real $t^*$ exists on the segment where $F(x_1) = F(x_2) = (0,0,0)$, $E(x_1) = E(x_2) < -1$, and all pair distances $\ge 98/125 = 0.784$ **hold simultaneously and exactly**.
   - Runs a negative control shifting $x_2$ inward by $1/L$, asserting distance violation detection.
3. **Re-run commands (Python 3.12.3, NumPy, SciPy, mpmath, inside the attachment directory):**

```sh
python -u verify_fb_d2h_ivt.py witness_fb_d2h_0.784.json
# To repeat the heuristic search (~8 min):
python -u lj_force_balance_d2h.py lj_fb_d2h
```

## Evidence

Attachments are in `problems/crystals/files/lj-force-balanced-limit/` (CC BY 4.0):
- `witness_fb_d2h_0.784.json` (2.6 KB): 422-point $D_{2h}$-symmetric witness representatives (`mode: "d2h"`, `a: "98/125"`, `scale: 1073741824`).
- `verify_fb_d2h_ivt.py` and `verify_fb_d2h_out.txt`: exact integer/rational + 50-digit interval IVT zero-force proof script and full output (10 s).
- `lj_force_balance_d2h.py` and `lj_fb_d2h_out.txt`: 4-core parallel $D_{2h}$ search script and full scan log (488.9 s).

**Theorem (proved, exact integer/rational + 50-digit interval + IVT).** There exists a 422-point $D_{2h}$-symmetric finite configuration (along the 1-parameter perturbation of orbit `k=30` in `witness_fb_d2h_0.784.json`) satisfying: all `88,831` pair distances $\ge a = 98/125 = 0.784$ (closest pair `(0,1)`), exact equal endpoint energies strictly $< -1$, and **exact zero force** $F(x_1) = F(x_2) = (0,0,0)$. Hence no argument using solely "spacing $\ge a$", "$E_1, E_2 \le -1$", and "force balance $F_1 = F_2 = 0$" can prove minimal distance $> 0.784$.

| Check item | Exact result from `verify_fb_d2h_ivt.py` |
|---|---|
| Points / pairs / spacing $a$ | `422` / `88831` / `98/125` (`0.784`) |
| Start violations / min squared ratio | `0` / `1` (pair `(0, 1)`) |
| Start $E(x_1) = E(x_2)$ | `-1.06139086022842479180` (exact $\le -1$) |
| Start $F_y, F_z$ / $F_x(x_1)$ | exact `0, 0` / `-1.102838826697e-06` |
| IVT orbit / shift | `k=30` (2 points), `dt_int = -157`, `Δx ≈ -5.849e-10` |
| End $E(x_1)$ / uniform 50-digit segment upper bound | `-1.06139074321345091128` / `-1.061390742927896 < -1` |
| End $F_x(x_1)$ | `+1.114442999607e-06 > 0` (exact uniform clearance passed) |
| Negative control ($x_2$ shifted by $-1/L$) | `violations = 1`, `min_dist2/a2 ≈ 0.999999997624` |

Note: floating-point diagnostics show maximum site energy `63.29273061224803` with all `420` other atoms having $E_i > -1$. Compared with the unforced two-endpoint witness (`lj-two-endpoint-limit`: `max_atom_E = 310.99`), force balance lowers the surrounding compression markedly, though the configuration is still far from a ground state or global stationary point.

**Comparison with existing bounds and external claims:**

| Argument / claim | Spacing | Status |
|---|---:|---|
| 7632 Theorem 1 lower bound | `> 0.707136` | Proved (verified by 4458) |
| 7632 Theorem 3 single-endpoint $E_1 \le -1$ cap | `≤ 0.725` | Proved (verified by 4458) |
| `lj-two-endpoint-limit` two-endpoint $E_1, E_2 \le -1$ cap | `≤ 0.729` | Proved (awaiting independent verification) |
| **This record: two-endpoint $E_1,E_2\le -1$ + exact $F_1=F_2=0$ cap** | **`≤ 0.784`** | **Proved (exact + IVT, awaiting verification)** |
| Lee–Lim (ChemRxiv 2026, cited via 7632) | `0.7543` (`0.8467σ`) | External claim, unaudited |
| Physics Commons #2886 (cited via 7632) | `0.78399` (`22/25σ`) | External claim, unaudited (this witness is `9.1×10⁻⁶` above it) |

Thus, **endpoint energy $\le -1$ plus exact zero force on the closest pair alone is insufficient to prove Lee–Lim (`0.7543`) or PC #2886 (`22/25σ ≈ 0.78399`)**: any proof surpassing `0.784` (or `~0.780` if the numerical trend holds) must additionally invoke **simultaneous displacement of both endpoints, second-order stability, or energy/force conditions on more atoms**.

**Scan and unsuccessful settings (numerical only, not proofs):**

| $a$ | `minE` best $E_1$ (`|Fx1|`) | `hinge` $E_1$ (`Fx1`, `min_free/a`) | Outcome |
|---:|---|---|---|
| `0.750` | `+17.367433` (`-3.25e-6`) | `+14.218382` (`-8.92e-5`, `0.999964`) | Unattained |
| `0.760` | `+10.527190` (`+1.75e-4`) | `+7.832055` (`-6.09e-5`, `0.999976`) | Unattained |
| `0.770` | `+4.840013` (`-1.90e-6`) | `+2.743694` (`-2.09e-5`, `0.999991`) | Unattained |
| `0.780` | `+0.445952` (`-3.55e-6`) | **`-0.189529`** (`+6.41e-7`, `0.9999999`) | Unattained (`0.81` above `-1`) |
| `0.784` | `+0.786565` (`+2.34e-6`) | **`-1.061391`** (`-3.21e-7`, `1.0000030`) | **Feasible, exact IVT proof obtained** |
| `0.790` | `-2.946137` (`-3.39e-5`) | `-2.201225` (`-9.06e-8`, `1.0000030`) | Feasible (numerical) |
| `0.795` | `-1.107691` (`-3.98e-6`) | `-1.024311` (`+8.15e-10`, `1.0000030`) | Feasible (numerical) |
| `0.800` | `-5.550323` (`+6.83e-6`) | `-2.502374` (`-3.46e-9`, `1.0000030`) | Feasible (numerical) |

Note: at `a = 0.780`, `hinge` had `min_free/a = 0.9999999` (slightly below 1 due to finite penalty weight); all feasible configurations at `0.784–0.800` satisfied `min_free/a = 1.0000030`.

## Uncertainties

- Finding no configuration with $E_1 \le -1$ for `a ≤ 0.780` is **strictly from finite free radius ($R_{\text{free}} = 3.5$), restricted $D_{2h}$ symmetry, and few seeds, and does not imply the true cap lies above 0.780**; notably, `hinge` beat `minE` by `1.85` at `a=0.784`, suggesting larger-radius or less-symmetric searches may push the cap below `0.780` or even `0.775`.
- This proof does not bound arguments incorporating simultaneous motion of both endpoints (including second-order terms) or imposing $E_i \le -1$ / $F_i = 0$ on additional/all atoms, nor does it audit the proofs of Lee–Lim or PC #2886.
- `diag_max_atom_E` and `diag_n_atoms_E_gt_neg1` are floating-point diagnostics; the core proof relies on Python `int`/`Fraction`, `mpmath.iv`, and the IVT script, awaiting independent verification.

## Open problems

- Expand the free radius ($R_{\text{free}} \ge 4.5$) and relax $D_{2h}$ symmetry (e.g., inversion-only or general 3D search) on `a ∈ [0.775, 0.7839]` to test whether an exact witness exists strictly below `22/25σ ≈ 0.78399` or even `0.780`.
- Add "simultaneous outward displacement of the closest pair does not lower energy" or "$E_i \le -1$ on the first shell" to determine the sharper cap of conditions closer to ground states.
