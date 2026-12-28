import LJLean.Geometry

namespace WC

open LJ LJ.Shell Finset
open scoped RealInnerProductSpace

/-- Six neighbors of a pole in the given band cannot be mutually separated. -/
private lemma six_in_band (q : E3) (y : Fin 6 → E3) (hq : ‖q‖ = 1)
    (hy : ∀ i, ‖y i‖ = 1)
    (hb : ∀ i, 0.544639 < ⟪q, y i⟫ ∧ ⟪q, y i⟫ ≤ (0.6 : ℝ)) :
    ∃ i j, i ≠ j ∧ (0.6 : ℝ) < ⟪y i, y j⟫ := by
  have hq0 : (0 : E3) ≠ q := by
    intro h
    simp [← h] at hq
  obtain ⟨a, z, hdist, hzero, hpole⟩ := axis hq0
  -- The origin of the axial coordinate is the midpoint of 0 and q.
  have hunit (i : Fin 6) : 1 = (a (y i) + 1 / 2) ^ 2 + ‖z (y i)‖ ^ 2 := by
    simpa only [dist_zero_right, dist_zero_left, hq, hy, one_pow] using hzero (y i)
  have hax (i : Fin 6) : a (y i) + 1 / 2 = ⟪q, y i⟫ := by
    have h := hpole (y i)
    rw [dist_zero_left, hq, dist_comm, dist_eq_norm, norm_sub_sq_real, hq, hy] at h
    linarith only [h, hunit i]
  have hlo (i : Fin 6) : 0.544 ≤ a (y i) + 1 / 2 := by
    rw [hax]
    linarith only [(hb i).1]
  have hr (i : Fin 6) : 0.8 ≤ ‖z (y i)‖ := by
    have hu : a (y i) + 1 / 2 ≤ 0.6 := (hax i).le.trans (hb i).2
    have hs := mul_le_mul hu hu (by linarith only [hlo i]) (by norm_num)
    nlinarith only [hs, hunit i, norm_nonneg (z (y i))]
  obtain ⟨i, j, hij, hc⟩ := close_angles (by norm_num) (fun i : Fin 6 => z (y i))
  refine ⟨i, j, hij, ?_⟩
  have hangle : 2 * Real.pi / ((6 : ℕ) : ℝ) = Real.pi / 3 := by push_cast; ring
  rw [hangle, Real.cos_pi_div_three] at hc
  have hp := hdist (y i) (y j)
  rw [dist_eq_norm, norm_sub_sq_real, hy, hy, LJ.Shell.dist_sq] at hp
  have ha := mul_le_mul (hlo i) (hlo j) (by norm_num) (by linarith only [hlo i])
  have hz := mul_le_mul (hr i) (hr j) (by norm_num) (norm_nonneg _)
  linarith only [hp, hunit i, hunit j, ha, hz, hc]

/-- Greedy six-coloring of the small-angle graph in §3. -/
theorem color6 {N : ℕ} (x : Fin N → E3) (s : Finset (Fin N))
    (hn : ∀ i ∈ s, ‖x i‖ = 1)
    (hd : ∀ i ∈ s, ∀ j ∈ s, i ≠ j → ⟪x i, x j⟫ ≤ (0.6 : ℝ)) :
    ∃ c : Fin N → Fin 6, ∀ i ∈ s, ∀ j ∈ s, i ≠ j → 0.544639 < ⟪x i, x j⟫ → c i ≠ c j := by
  classical
  induction s using Finset.induction_on with
  | empty => exact ⟨fun _ => 0, by simp⟩
  | @insert a s ha ih =>
    have hs : s ⊆ insert a s := subset_insert _ _
    have ha' : a ∈ insert a s := mem_insert_self _ _
    have hne {i : Fin N} (hi : i ∈ s) : i ≠ a := ne_of_mem_of_not_mem hi ha
    obtain ⟨c, hc⟩ := ih (fun i hi => hn i (hs hi))
      (fun i hi j hj => hd i (hs hi) j (hs hj))
    let t := s.filter (fun j => 0.544639 < ⟪x a, x j⟫)
    have ht : #t ≤ 5 := by
      by_contra h
      obtain ⟨f, hf, hft⟩ := LJ.Shell.pick t (not_le.mp h)
      have hfmem (i : Fin 6) : f i ∈ s := (mem_filter.mp (hft i)).1
      obtain ⟨i, j, hij, hclose⟩ := six_in_band (x a) (fun i => x (f i)) (hn a ha')
        (fun i => hn _ (hs (hfmem i)))
        (fun i => ⟨(mem_filter.mp (hft i)).2,
          hd a ha' _ (hs (hfmem i)) (hne (hfmem i)).symm⟩)
      exact (hd _ (hs (hfmem i)) _ (hs (hfmem j)) (hf.ne hij)).not_gt hclose
    have hlt : #(t.image c) < #(univ : Finset (Fin 6)) := by
      have hle : #(t.image c) ≤ 5 := card_image_le.trans ht
      rw [card_univ, Fintype.card_fin]
      exact Nat.lt_succ_of_le hle
    obtain ⟨k, _, hk⟩ := exists_mem_notMem_of_card_lt_card hlt
    have hfree (j : Fin N) (hj : j ∈ s) (he : 0.544639 < ⟪x a, x j⟫) : c j ≠ k :=
      fun heq => hk (mem_image.mpr ⟨j, mem_filter.mpr ⟨hj, he⟩, heq⟩)
    refine ⟨fun i => if i = a then k else c i, ?_⟩
    intro i hi j hj hij he
    by_cases hia : i = a
    · subst i
      have hj' := (mem_insert.mp hj).resolve_left hij.symm
      simpa [hij.symm] using (hfree j hj' he).symm
    have hi' := (mem_insert.mp hi).resolve_left hia
    by_cases hja : j = a
    · subst j
      rw [real_inner_comm] at he
      simpa [hia] using hfree i hi' he
    have hj' := (mem_insert.mp hj).resolve_left hja
    simpa [hia, hja] using hc i hi' j hj' hij he

end WC

#print axioms WC.color6
