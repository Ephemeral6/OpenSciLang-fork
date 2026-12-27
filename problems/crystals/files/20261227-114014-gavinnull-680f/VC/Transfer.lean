import Mathlib

/-!
Independent formalization (verifier's own code) of the transfer step:
if every admissible two-point function `H` on ℝ³ admits, for each `0 < θ ≤ 1/2`,
a continuous positive-definite `G` with `G 0 = H 0` and the widened envelope
`G y ≤ ((1-θ)‖y‖)⁻¹² - 2((1+θ)‖y‖)⁻⁶`, then the supremum of `-H 0 / 2` over all
admissible `H` equals the supremum over continuous admissible `H`.
The interpolation statement is an explicit hypothesis here; it is proved on paper
in the accompanying verification record.
-/

noncomputable section
namespace VC

abbrev E := EuclideanSpace ℝ (Fin 3)

/-- Lennard-Jones potential `r⁻¹² - 2 r⁻⁶`, each pair counted once. -/
def V (r : ℝ) : ℝ := r⁻¹ ^ 12 - 2 * r⁻¹ ^ 6

/-- Positive definiteness with real coefficients; points may coincide. -/
def PD (H : E → ℝ) : Prop :=
  ∀ (n : ℕ) (y : Fin n → E) (c : Fin n → ℝ),
    0 ≤ ∑ i, ∑ j, c i * c j * H (y i - y j)

def Adm (H : E → ℝ) : Prop := PD H ∧ ∀ x : E, x ≠ 0 → H x ≤ V ‖x‖

def allVals : Set ℝ := {v | ∃ H, Adm H ∧ v = -H 0 / 2}
def contVals : Set ℝ := {v | ∃ H, Continuous H ∧ Adm H ∧ v = -H 0 / 2}

/-- Envelope produced by the interpolation step. -/
def Env (θ r : ℝ) : ℝ := ((1 - θ) * r)⁻¹ ^ 12 - 2 * ((1 + θ) * r)⁻¹ ^ 6

def InterpHyp : Prop :=
  ∀ H : E → ℝ, Adm H → ∀ θ : ℝ, 0 < θ → θ ≤ 1 / 2 →
    ∃ G : E → ℝ, Continuous G ∧ PD G ∧ G 0 = H 0 ∧
      ∀ y : E, y ≠ 0 → G y ≤ Env θ ‖y‖

lemma PD.zero_le {H : E → ℝ} (h : PD H) : 0 ≤ H 0 := by
  have := h 1 (fun _ => 0) (fun _ => 1)
  simpa using this

lemma PD.rescale {G : E → ℝ} (h : PD G) {a : ℝ} (ha : 0 ≤ a) (s : ℝ) :
    PD (fun x => a * G (s • x)) := by
  intro n y c
  have key := h n (fun i => s • y i) c
  have : ∑ i, ∑ j, c i * c j * (a * G (s • (y i - y j)))
      = a * ∑ i, ∑ j, c i * c j * G (s • y i - s • y j) := by
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl (fun i _ => ?_)
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl (fun j _ => ?_)
    rw [smul_sub]; ring
  simp only
  rw [this]
  exact mul_nonneg ha key

/-- The algebraic identity behind the rescaling. -/
lemma env_rescale {θ r : ℝ} (hθ0 : 0 < θ) (hθ1 : θ < 1) (hr : r ≠ 0) :
    ((1 + θ) / (1 - θ)) ^ 12 *
        Env θ (((1 + θ) / (1 - θ)) / (1 - θ) * r) = V r := by
  have h1 : (1 - θ) ≠ 0 := by linarith
  have h2 : (1 + θ) ≠ 0 := by linarith
  unfold Env V
  field_simp

lemma approx (hI : InterpHyp) {H : E → ℝ} (hH : Adm H) {ε : ℝ} (hε : 0 < ε) :
    ∃ F : E → ℝ, Continuous F ∧ Adm F ∧ -H 0 / 2 < -F 0 / 2 + ε := by
  -- choose θ with ((1+θ)/(1-θ))^12 * H 0 < H 0 + 2ε
  let f : ℝ → ℝ := fun θ => ((1 + θ) / (1 - θ)) ^ 12 * H 0
  have hf : f = fun θ => ((1 + θ) / (1 - θ)) ^ 12 * H 0 := rfl
  have hcont : ContinuousAt f 0 := by
    rw [hf]
    fun_prop (disch := norm_num)
  have hf0 : f 0 = H 0 := by simp [hf]
  have hev : ∀ᶠ θ in nhds (0 : ℝ), f θ < H 0 + 2 * ε :=
    hcont.eventually (gt_mem_nhds (by rw [hf0]; linarith))
  have hev2 : ∀ᶠ θ in nhdsWithin (0 : ℝ) (Set.Ioi 0),
      (f θ < H 0 + 2 * ε ∧ θ ∈ Set.Ioo (0 : ℝ) (1 / 2)) :=
    (eventually_nhdsWithin_of_eventually_nhds hev).and
      (Ioo_mem_nhdsGT (by norm_num))
  obtain ⟨θ, hθf, hθ0, hθ1⟩ := hev2.exists
  obtain ⟨G, hGc, hGpd, hG0, hGenv⟩ := hI H hH θ hθ0 hθ1.le
  set u : ℝ := (1 + θ) / (1 - θ) with hu
  set s : ℝ := u / (1 - θ) with hs
  have hu0 : 0 < u := by rw [hu]; apply div_pos <;> linarith
  have hs0 : 0 < s := by rw [hs]; apply div_pos hu0; linarith
  refine ⟨fun x => u ^ 12 * G (s • x), ?_, ⟨hGpd.rescale (by positivity) s, ?_⟩, ?_⟩
  · fun_prop
  · intro x hx
    have hsx : s • x ≠ 0 := smul_ne_zero hs0.ne' hx
    have hn : ‖s • x‖ = s * ‖x‖ := by
      rw [norm_smul, Real.norm_of_nonneg hs0.le]
    have hxn : ‖x‖ ≠ 0 := norm_ne_zero_iff.mpr hx
    have := hGenv (s • x) hsx
    rw [hn] at this
    calc u ^ 12 * G (s • x) ≤ u ^ 12 * Env θ (s * ‖x‖) :=
          mul_le_mul_of_nonneg_left this (by positivity)
      _ = V ‖x‖ := env_rescale hθ0 (by linarith) hxn
  · simp only [smul_zero, hG0]
    have : u ^ 12 * H 0 = f θ := by simp [hf, hu]
    rw [this]
    linarith

lemma allVals_bdd : BddAbove allVals := by
  refine ⟨0, ?_⟩
  rintro v ⟨H, hH, rfl⟩
  have := hH.1.zero_le
  linarith

lemma cont_sub_all : contVals ⊆ allVals := by
  rintro v ⟨H, -, hH, rfl⟩
  exact ⟨H, hH, rfl⟩

/-- Main statement: dropping continuity does not change the supremum. -/
theorem sSup_eq (hI : InterpHyp) : sSup allVals = sSup contVals := by
  rcases Set.eq_empty_or_nonempty allVals with h | ⟨v0, hv0⟩
  · have : contVals = ∅ := Set.eq_empty_of_subset_empty (h ▸ cont_sub_all)
    rw [h, this]
  · have hbc : BddAbove contVals := allVals_bdd.mono cont_sub_all
    have hne : contVals.Nonempty := by
      obtain ⟨H, hH, -⟩ := hv0
      obtain ⟨F, hFc, hF, -⟩ := approx hI hH one_pos
      exact ⟨_, F, hFc, hF, rfl⟩
    apply le_antisymm
    · apply csSup_le ⟨v0, hv0⟩
      rintro v ⟨H, hH, rfl⟩
      apply le_of_forall_pos_lt_add
      intro ε hε
      obtain ⟨F, hFc, hF, hlt⟩ := approx hI hH hε
      have : -F 0 / 2 ≤ sSup contVals := le_csSup hbc ⟨F, hFc, hF, rfl⟩
      linarith
    · exact csSup_le_csSup allVals_bdd hne cont_sub_all

end VC
end

#print axioms VC.sSup_eq
