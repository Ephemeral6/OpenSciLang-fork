import Ramp.Main

/-!
The infimum over all finite *nonempty* configurations and the stability
constant of the paper. This file is in addition to the archived Lean sources.
-/
namespace GroundState

open Ramp
local notation "E" => EuclideanSpace ℝ (Fin 3)

noncomputable def perParticle {n : ℕ} (x : Fin n → E) : ℝ :=
  (∑ i, ∑ j ∈ Finset.Ioi i,
    (1 / dist (x i) (x j) ^ 12 - 2 / dist (x i) (x j) ^ 6)) / n

def energies : Set ℝ :=
  {e | ∃ (n : ℕ), 0 < n ∧ ∃ x : Fin n → E, Function.Injective x ∧ e = perParticle x}

def stabilityValues : Set ℝ := (fun e : ℝ => -e) '' energies
noncomputable def B : ℝ := sSup stabilityValues
noncomputable def e₀ : ℝ := sInf energies

lemma inhabited_energies : energies.Nonempty := by
  let x : Fin 1 → E := fun _ => 0
  exact ⟨perParticle x, 1, Nat.zero_lt_one, x, fun i j _ => Subsingleton.elim i j, rfl⟩

lemma universal : ∀ e ∈ energies, -(9.115582910 : ℝ) ≤ e := by
  rintro _ ⟨n, hn, x, hx, rfl⟩
  exact (le_div_iff₀ (by exact_mod_cast hn : (0 : ℝ) < n)).2 (LJ.energy_ge x hx)

theorem energy_glb : IsGLB energies e₀ :=
  isGLB_csInf inhabited_energies ⟨_, universal⟩

theorem stability_lub : IsLUB stabilityValues B := by
  refine isLUB_csSup (inhabited_energies.image (fun e : ℝ => -e)) ?_
  refine ⟨(9.115582910 : ℝ), ?_⟩
  rintro _ ⟨e, he, rfl⟩
  linarith only [universal e he]

theorem energy_eq_neg_B : e₀ = -B := by
  apply le_antisymm
  · have h : B ≤ -e₀ := by
      apply stability_lub.2
      rintro _ ⟨e, he, rfl⟩
      exact neg_le_neg (energy_glb.1 he)
    linarith only [h]
  · apply energy_glb.2
    intro e he
    have h : -e ≤ B := stability_lub.1 ⟨e, he, rfl⟩
    linarith only [h]

/-- The two-point ceiling and the strict separation, without a minimizer. -/
theorem ground_state_gap :
    sSup Ramp.twoPointValues ≤ -(9.115897377 : ℝ) ∧
    -(9.115582910 : ℝ) ≤ -B ∧
    (0.000314467 : ℝ) ≤ -B - sSup Ramp.twoPointValues ∧
    sSup Ramp.twoPointValues < e₀ := by
  have h : -(9.115582910 : ℝ) ≤ e₀ := energy_glb.2 universal
  have t := Ramp.two_point_sup_limit
  refine ⟨t, ?_, ?_, Ramp.strict_ceiling.trans_le h⟩
  · rwa [← energy_eq_neg_B]
  · rw [← energy_eq_neg_B]
    linarith only [t, h]

end GroundState

#print axioms GroundState.energy_glb
#print axioms GroundState.stability_lub
#print axioms GroundState.energy_eq_neg_B
#print axioms GroundState.ground_state_gap
