import Mathlib
import LJStability

/-!
# Energy per particle of a periodic configuration (lattice-sum definition)

`V(r) = r⁻¹² − 2 r⁻⁶` is `LJ.V` of Pérez-Sánchez's `lennard-jones-stability-lean`, every pair
counted once.  A periodic configuration is given by three lattice vectors `a₀, a₁, a₂` and `m`
basis sites `b₀, …, b_{m-1}`; its points are `n₀ a₀ + n₁ a₁ + n₂ a₂ + bᵢ` with `n ∈ ℤ³`.
Scaled by `s`, the energy per particle is the average over the basis sites `bᵢ` of
`½ Σ_{y ≠ bᵢ} V(s |y − bᵢ|)`, the sum running over all points `y` of the configuration.
This is the lattice-sum definition; it equals the per-particle limit over growing periodic
blocks whenever the sums converge absolutely (not formalized here).  An unsummable family
would give `tsum = 0`; summability for FCC and HCP is proved in `Main.lean`.
-/

open scoped BigOperators

namespace LJX
open LJ

/-- The lattice point `n₀ a₀ + n₁ a₁ + n₂ a₂`. -/
noncomputable def latPt (a : Fin 3 → E3) (n : ℤ × ℤ × ℤ) : E3 :=
  (n.1 : ℝ) • a 0 + (n.2.1 : ℝ) • a 1 + (n.2.2 : ℝ) • a 2

/-- Energy per particle of the configuration `{latPt a n + b i}` scaled by `s`. -/
noncomputable def energyPerParticle {m : ℕ} (a : Fin 3 → E3) (b : Fin m → E3) (s : ℝ) : ℝ :=
  (1 / m : ℝ) * ∑ i, ∑ j, (1 / 2 : ℝ) * ∑' n : ℤ × ℤ × ℤ,
    (if latPt a n + b j - b i = 0 then 0 else V (s * ‖latPt a n + b j - b i‖))

/-- FCC: primitive vectors `(1,1,0), (1,0,1), (0,1,1)`, one site.  Nearest-neighbour distance
`√2 · s`; every scale is covered by `s > 0`. -/
noncomputable def fccBasis : Fin 3 → E3 := ![!₂[1, 1, 0], !₂[1, 0, 1], !₂[0, 1, 1]]

noncomputable def fccSites : Fin 1 → E3 := ![0]

/-- HCP with in-plane spacing `1` and axial ratio `c`: `a₀ = (1,0,0)`, `a₁ = (1/2, √3/2, 0)`,
`a₂ = (0,0,c)`, sites `0` and `(1/2, √3/6, c/2)` (A–B stacking). -/
noncomputable def hcpBasis (c : ℝ) : Fin 3 → E3 :=
  ![!₂[1, 0, 0], !₂[1 / 2, √3 / 2, 0], !₂[0, 0, c]]

noncomputable def hcpSites (c : ℝ) : Fin 2 → E3 := ![0, !₂[1 / 2, √3 / 6, c / 2]]

noncomputable def fccEnergy (s : ℝ) : ℝ := energyPerParticle fccBasis fccSites s

noncomputable def hcpEnergy (c s : ℝ) : ℝ := energyPerParticle (hcpBasis c) (hcpSites c) s

end LJX
