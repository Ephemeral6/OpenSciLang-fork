import LJLean.Geometry

open LJ LJ.Shell Finset
open scoped RealInnerProductSpace Classical

namespace WC

/-- Weighted Caro–Wei for a symmetric relation on a finite set. Loops are ignored. -/
theorem weightedCW {N : ℕ} (R : Fin N → Fin N → Prop) (hs : ∀ u v, R u v → R v u)
    (S : Finset (Fin N)) (w : Fin N → ℝ) (hn : ∀ i ∈ S, 0 < w i) :
    ∃ I ⊆ S, (∀ i ∈ I, ∀ j ∈ I, i ≠ j → ¬ R i j) ∧
      ∑ i ∈ S, w i / (1 + (deg R S i : ℝ)) ≤ ∑ i ∈ I, w i := by
  induction S using Finset.strongInduction with
  | H S ih =>
    rcases S.eq_empty_or_nonempty with rfl | hne
    · exact ⟨∅, by simp, by simp, by simp⟩
    let score (i : Fin N) := w i / (1 + (deg R S i : ℝ))
    obtain ⟨v, hv, hmax⟩ := S.exists_max_image score hne
    let M := insert v (S.filter fun j => j ≠ v ∧ R v j)
    have hvM : v ∈ M := mem_insert_self _ _
    have hMS : M ⊆ S := insert_subset hv (filter_subset _ _)
    have hss : S \ M ⊂ S := by
      refine Finset.ssubset_iff_subset_ne.2 ⟨sdiff_subset, fun h => ?_⟩
      exact (mem_sdiff.mp ((Finset.ext_iff.mp h v).mpr hv)).2 hvM
    obtain ⟨I, hI, hind, hsum⟩ := ih _ hss (fun i hi => hn i (mem_sdiff.mp hi).1)
    have hvI : v ∉ I := fun h => (mem_sdiff.mp (hI h)).2 hvM
    refine ⟨insert v I, insert_subset hv (hI.trans sdiff_subset), ?_, ?_⟩
    · have hfree : ∀ j ∈ I, ¬ R v j := by
        intro j hj hr
        obtain ⟨hjS, hjM⟩ := mem_sdiff.mp (hI hj)
        have hjv : j ≠ v := fun h => hvI (h ▸ hj)
        exact hjM (mem_insert_of_mem (mem_filter.mpr ⟨hjS, hjv, hr⟩))
      intro i hi j hj hij
      rcases mem_insert.mp hi with rfl | hiI
      · rcases mem_insert.mp hj with rfl | hjI
        · exact absurd rfl hij
        · exact hfree _ hjI
      · rcases mem_insert.mp hj with rfl | hjI
        · exact fun h => hfree _ hiI (hs _ _ h)
        · exact hind i hiI j hjI hij
    · -- The maximum score pays for every vertex in the closed neighbourhood.
      have hcard : M.card = deg R S v + 1 := by
        unfold M deg
        rw [card_insert_of_notMem (by simp)]
      have hnear : ∑ i ∈ M, score i ≤ w v := by
        calc
          _ ≤ ∑ _i ∈ M, score v := sum_le_sum fun i hi => hmax i (hMS hi)
          _ = w v := by
            rw [sum_const, nsmul_eq_mul, hcard, Nat.cast_add, Nat.cast_one, add_comm]
            unfold score
            exact mul_div_cancel₀ _ (by positivity)
      -- On the remaining vertices, deleting neighbours can only raise the score.
      have hrest : ∑ i ∈ S \ M, score i ≤ ∑ i ∈ I, w i := by
        refine le_trans (sum_le_sum fun i hi => ?_) hsum
        apply div_le_div_of_nonneg_left (hn i (mem_sdiff.mp hi).1).le (by positivity)
        exact add_le_add_right (Nat.cast_le.mpr (deg_mono R sdiff_subset i)) _
      rw [sum_insert hvI, ← sum_sdiff hMS, add_comm (w v)]
      exact add_le_add hrest hnear

end WC

#print axioms WC.weightedCW
