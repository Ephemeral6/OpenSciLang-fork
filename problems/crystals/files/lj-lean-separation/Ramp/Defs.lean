import LJLean.CellsSound

/-!
Radial steps in dimension 3. The contribution of a pair of endpoints p,n
is the transform of the density (p.A/q) r on [p.n/q, n.n/q].
All distances here are expressed at outer cutoff 6, and κ = 8 k.
-/

namespace Ramp

open LJ LJ.Dual

def Valid (P Nn : List Shell) : Prop := List.Forall₂ (fun p n => p.A = n.A ∧ 0 ≤ p.A ∧ 0 < p.n ∧ p.n ≤ n.n) P Nn
noncomputable def cs (P : List Shell) (κ : ℝ) : ℝ := (P.map fun s => (s.A : ℝ) * Real.cos (κ * (s.n / Q : ℝ))).sum
noncomputable def psi (D : ℤ) (S P Nn : List Shell) (κ : ℝ) : ℝ := Phi D S κ + 64 * κ * ((cs P κ - cs Nn κ) / q)

end Ramp
