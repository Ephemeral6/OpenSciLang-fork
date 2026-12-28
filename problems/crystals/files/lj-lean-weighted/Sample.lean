import LJLean.Geometry

open LJ LJ.Shell Finset
open scoped RealInnerProductSpace

namespace WC

/-- Inserting a vertex gives two equal cross terms and no diagonal term. -/
private lemma sample_insert {N : ℕ} (P : Finset (Fin N)) (p : Fin N → ℝ)
    (cost : Fin N → Fin N → ℝ)
    (hsym : ∀ i j, cost i j = cost j i) (hdiag : ∀ i, cost i i = 0)
    (x : Fin N) (hx : x ∉ P) :
    (∑ i ∈ insert x P, ∑ j ∈ insert x P, p i * p j * cost i j) =
      (∑ i ∈ P, ∑ j ∈ P, p i * p j * cost i j) +
      2 * p x * ∑ i ∈ P, p i * cost i x := by
  have row : (∑ j ∈ P, p x * p j * cost x j) = p x * ∑ j ∈ P, p j * cost j x := by
    rw [mul_sum]
    exact sum_congr rfl fun j _ => by rw [hsym x j, mul_assoc]
  have column : (∑ i ∈ P, p i * p x * cost i x) = p x * ∑ i ∈ P, p i * cost i x := by
    rw [mul_sum]
    exact sum_congr rfl fun i _ => by rw [mul_comm (p i), mul_assoc]
  simp only [sum_insert hx, hdiag, mul_zero, zero_add, sum_add_distrib, row, column]
  ring

/-- Keep B fixed while interpolating each primary vertex between absent and present. -/
private lemma sample_fixed {N : ℕ} (P B : Finset (Fin N)) (p : Fin N → ℝ)
    (cost : Fin N → Fin N → ℝ) (budget : ℝ)
    (hd : Disjoint P B) (hp : ∀ i ∈ P, 0 ≤ p i ∧ p i ≤ 1)
    (hsym : ∀ i j, cost i j = cost j i) (hdiag : ∀ i, cost i i = 0)
    (h : ∀ S ⊆ P ∪ B, (S.card : ℝ) ≤ budget + ∑ i ∈ S, ∑ j ∈ S, cost i j) :
    (∑ i ∈ P, p i) + (B.card : ℝ) ≤
      budget + (∑ i ∈ P, ∑ j ∈ P, p i * p j * cost i j) +
      2 * (∑ j ∈ B, ∑ i ∈ P, p i * cost i j) +
      ∑ i ∈ B, ∑ j ∈ B, cost i j := by
  induction P using Finset.induction_on generalizing B with
  | empty => simpa using h B (by simp)
  | @insert x P hx ih =>
    obtain ⟨hxB, hPB⟩ := disjoint_insert_left.mp hd
    have px := hp x (mem_insert_self x P)
    have hp' : ∀ i ∈ P, 0 ≤ p i ∧ p i ≤ 1 := fun i hi => hp i (mem_insert_of_mem hi)
    have h0 := ih B hPB hp' (fun S hS =>
      h S (hS.trans (union_subset_union (subset_insert x P) (Subset.refl B))))
    have h1 := ih (insert x B) (disjoint_insert_right.mpr ⟨hx, hPB⟩) hp'
      (fun S hS => h S (by rw [insert_union]; rwa [union_insert] at hS))
    have bb := sample_insert B (fun _ => 1) cost hsym hdiag x hxB
    simp only [one_mul, mul_one] at bb
    rw [card_insert_of_notMem hxB, Nat.cast_add, Nat.cast_one, sum_insert hxB, bb] at h1
    have cross : (∑ j ∈ B, ∑ i ∈ insert x P, p i * cost i j) =
        p x * (∑ j ∈ B, cost j x) + ∑ j ∈ B, ∑ i ∈ P, p i * cost i j := by
      simp only [sum_insert hx, sum_add_distrib, mul_sum]
      exact congrArg (· + ∑ j ∈ B, ∑ i ∈ P, p i * cost i j)
        (sum_congr rfl fun j _ => by rw [hsym x j])
    rw [sum_insert hx, sample_insert P p cost hsym hdiag x hx, cross]
    linarith only [mul_le_mul_of_nonneg_left h0 (sub_nonneg.mpr px.2),
      mul_le_mul_of_nonneg_left h1 px.1]

/-- Sampling just the primary vertices, with no auxiliary class. -/
theorem sample_primary {N : ℕ} (P : Finset (Fin N)) (p : Fin N → ℝ)
    (cost : Fin N → Fin N → ℝ) (budget : ℝ)
    (hp : ∀ i ∈ P, 0 ≤ p i ∧ p i ≤ 1)
    (hsym : ∀ i j, cost i j = cost j i) (hdiag : ∀ i, cost i i = 0)
    (h : ∀ S ⊆ P, (S.card : ℝ) ≤ budget + ∑ i ∈ S, ∑ j ∈ S, cost i j) :
    ∑ i ∈ P, p i ≤ budget + ∑ i ∈ P, ∑ j ∈ P, p i * p j * cost i j := by
  simpa using sample_fixed P ∅ p cost budget (by simp) hp hsym hdiag (by simpa using h)

/-- Average the bounds on the six fibres, counting each auxiliary vertex once. -/
private lemma sample_average {N : ℕ} (A : Finset (Fin N)) (col : Fin N → Fin 6)
    (x y : ℝ) (f g : Fin N → ℝ)
    (h : ∀ c : Fin 6,
      x + (∑ _j ∈ A with col _j = c, (1 : ℝ)) ≤
        y + 2 * (∑ j ∈ A with col j = c, f j) + ∑ j ∈ A with col j = c, g j) :
    x + (A.card : ℝ) / 6 ≤ y + 2 * ((∑ j ∈ A, f j) / 6) + (∑ j ∈ A, g j) / 6 := by
  have hs := sum_le_sum (s := univ) fun c _ => h c
  simp only [sum_add_distrib, ← mul_sum, sum_fiberwise] at hs
  simp only [sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul, mul_one] at hs
  push_cast at hs
  linarith only [hs]

/-- Independent primary weights and a single shared uniform colour for auxiliaries. -/
theorem sample {N : ℕ} (P A : Finset (Fin N)) (p : Fin N → ℝ)
    (cost : Fin N → Fin N → ℝ) (budget : ℝ)
    (bad : Fin N → Fin N → Prop) [DecidableRel bad] (col : Fin N → Fin 6)
    (hd : Disjoint P A) (hp : ∀ i ∈ P, 0 ≤ p i ∧ p i ≤ 1)
    (hnn : ∀ i j, 0 ≤ cost i j)
    (hsym : ∀ i j, cost i j = cost j i) (hdiag : ∀ i, cost i i = 0)
    (h : ∀ S ⊆ P ∪ A, (S.card : ℝ) ≤ budget + ∑ i ∈ S, ∑ j ∈ S, cost i j)
    (good : ∀ i ∈ A, ∀ j ∈ A, bad i j → col i ≠ col j) :
    (∑ i ∈ P, p i) + (A.card : ℝ) / 6 ≤
      budget + (∑ i ∈ P, ∑ j ∈ P, p i * p j * cost i j) +
      2 * (∑ i ∈ P, ∑ j ∈ A, p i / 6 * cost i j) +
      ∑ i ∈ A, ∑ j ∈ A, (if bad i j then 0 else 1/6 : ℝ) * cost i j := by
  let f (j : Fin N) := ∑ i ∈ P, p i * cost i j
  let g (i : Fin N) := ∑ j ∈ A, if bad i j then 0 else cost i j
  have hf : (∑ j ∈ A, f j) / 6 = ∑ i ∈ P, ∑ j ∈ A, p i / 6 * cost i j := by
    unfold f
    rw [sum_comm]
    simp only [sum_div, div_mul_eq_mul_div]
  have hg : (∑ i ∈ A, g i) / 6 =
      ∑ i ∈ A, ∑ j ∈ A, (if bad i j then 0 else 1/6 : ℝ) * cost i j := by
    unfold g
    simp only [sum_div]
    refine sum_congr rfl fun i _ => sum_congr rfl fun j _ => ?_
    split <;> ring
  rw [← hf, ← hg]
  apply sample_average A col _ _ f g
  intro c
  let B := A.filter (fun j => col j = c)
  have hB : B ⊆ A := filter_subset _ _
  have hfixed := sample_fixed P B p cost budget (hd.mono_right hB) hp hsym hdiag
    (fun S hS => h S (hS.trans (union_subset_union (Subset.refl P) hB)))
  have hb : (∑ i ∈ B, ∑ j ∈ B, cost i j) ≤ ∑ i ∈ B, g i := by
    refine sum_le_sum fun i hi => ?_
    obtain ⟨hiA, hic⟩ := mem_filter.mp hi
    calc
      _ = ∑ j ∈ B, if bad i j then 0 else cost i j := by
        refine sum_congr rfl fun j hj => ?_
        obtain ⟨hjA, hjc⟩ := mem_filter.mp hj
        exact (ite_eq_right fun hij => good i hiA j hjA hij (hic.trans hjc.symm)).symm
      _ ≤ g i := by
        refine sum_le_sum_of_subset_of_nonneg hB fun j _ _ => ?_
        split
        · exact le_rfl
        · exact hnn i j
  have ones : (∑ _j ∈ B, (1 : ℝ)) = B.card := by simp
  rw [ones]
  exact hfixed.trans (add_le_add_right hb _)

/-- Discard the larger endpoint of every short edge. Each discarded vertex
has a witness contributing twice 1/12 after the two orientations are paired. -/
private lemma sample_retain {N : ℕ} (A : Finset (Fin N))
    (short : Fin N → Fin N → Prop) [DecidableRel short]
    (ssym : ∀ i ∈ A, ∀ j ∈ A, short i j → short j i)
    (sdiag : ∀ i ∈ A, ¬ short i i) :
    ∃ B ⊆ A, (∀ i ∈ B, ∀ j ∈ B, ¬ short i j) ∧
      (A.card : ℝ) / 6 ≤ (B.card : ℝ) / 6 +
        ∑ i ∈ A, ∑ j ∈ A, if short i j then (1 : ℝ) / 12 else 0 := by
  classical
  let keep (i : Fin N) := ∀ j ∈ A, j < i → ¬ short i j
  let d (i j : Fin N) := if j < i ∧ short i j then (1 : ℝ) / 12 else 0
  refine ⟨A.filter keep, filter_subset _ _, ?_, ?_⟩
  · intro i hi j hj hij
    obtain ⟨hiA, hiK⟩ := mem_filter.mp hi
    obtain ⟨hjA, hjK⟩ := mem_filter.mp hj
    rcases lt_trichotomy i j with hlt | rfl | hgt
    · exact hjK i hiA hlt (ssym i hiA j hjA hij)
    · exact sdiag i hiA hij
    · exact hiK j hjA hgt hij
  have paired : (∑ i ∈ A, ∑ j ∈ A, if short i j then (1 : ℝ) / 12 else 0) =
      (∑ i ∈ A, ∑ j ∈ A, d i j) + ∑ i ∈ A, ∑ j ∈ A, d i j := by
    calc
      _ = ∑ i ∈ A, ∑ j ∈ A, (d i j + d j i) := by
        refine sum_congr rfl fun i hi => sum_congr rfl fun j hj => ?_
        have hs : short j i ↔ short i j := ⟨ssym j hj i hi, ssym i hi j hj⟩
        rcases lt_trichotomy i j with hlt | rfl | hgt
        · simp [d, hlt, not_lt.mpr hlt.le, hs]
        · simp [d, sdiag i hi]
        · simp [d, hgt, not_lt.mpr hgt.le]
      _ = _ := by
        simp only [sum_add_distrib]
        rw [sum_comm (s := A) (t := A) (f := fun i j => d j i)]
  have bound : (∑ _i ∈ A, (1 : ℝ) / 6) ≤
      ∑ i ∈ A, ((if keep i then (1 : ℝ) / 6 else 0) +
        ((∑ j ∈ A, d i j) + ∑ j ∈ A, d i j)) := by
    refine sum_le_sum fun i _ => ?_
    have nn : ∀ j ∈ A, 0 ≤ d i j := by
      intro j _
      unfold d
      split <;> norm_num
    by_cases hk : keep i
    · rw [ite_eq_left hk]
      exact le_add_of_nonneg_right (add_nonneg (sum_nonneg nn) (sum_nonneg nn))
    · rw [ite_eq_right hk]
      unfold keep at hk
      push Not at hk
      obtain ⟨j, hj, hlt, hij⟩ := hk
      have hw := single_le_sum (f := d i) nn hj
      have hd : d i j = 1 / 12 := ite_eq_left ⟨hlt, hij⟩
      rw [hd] at hw
      linarith only [hw]
  rw [sum_add_distrib, sum_add_distrib, ← sum_filter] at bound
  simp only [sum_const, nsmul_eq_mul] at bound
  rw [paired]
  linarith only [bound]

/-- Delete short edges before sampling. Short pairs pay only their deletion
charge, and the remaining pairs pay at most their shared-colour cost. -/
theorem sample_aux {N : ℕ} (P A : Finset (Fin N)) (p : Fin N → ℝ)
    (cost : Fin N → Fin N → ℝ) (budget : ℝ)
    (bad short : Fin N → Fin N → Prop) [DecidableRel bad] [DecidableRel short]
    (hd : Disjoint P A) (hp : ∀ i ∈ P, 0 ≤ p i ∧ p i ≤ 1)
    (hnn : ∀ i j, 0 ≤ cost i j)
    (hsym : ∀ i j, cost i j = cost j i) (hdiag : ∀ i, cost i i = 0)
    (h : ∀ S ⊆ P ∪ A, (S.card : ℝ) ≤ budget + ∑ i ∈ S, ∑ j ∈ S, cost i j)
    (ssym : ∀ i ∈ A, ∀ j ∈ A, short i j → short j i)
    (sdiag : ∀ i ∈ A, ¬ short i i)
    (good : ∀ B ⊆ A, (∀ i ∈ B, ∀ j ∈ B, ¬ short i j) →
      ∃ col : Fin N → Fin 6, ∀ i ∈ B, ∀ j ∈ B, bad i j → col i ≠ col j) :
    (∑ i ∈ P, p i) + (A.card : ℝ) / 6 ≤
      budget + (∑ i ∈ P, ∑ j ∈ P, p i * p j * cost i j) +
      2 * (∑ i ∈ P, ∑ j ∈ A, p i / 6 * cost i j) +
      ∑ i ∈ A, ∑ j ∈ A, if short i j then (1 : ℝ) / 12
        else (if bad i j then 0 else 1/6 : ℝ) * cost i j := by
  obtain ⟨B, hB, hfree, loss⟩ := sample_retain A short ssym sdiag
  obtain ⟨col, hcol⟩ := good B hB hfree
  have sampled := sample P B p cost budget bad col (hd.mono_right hB) hp hnn hsym hdiag
    (fun S hS => h S (hS.trans (union_subset_union (Subset.refl P) hB))) hcol
  have cross : (∑ i ∈ P, ∑ j ∈ B, p i / 6 * cost i j) ≤
      ∑ i ∈ P, ∑ j ∈ A, p i / 6 * cost i j := by
    refine sum_le_sum fun i hi => sum_le_sum_of_subset_of_nonneg hB fun j _ _ => ?_
    exact mul_nonneg (div_nonneg (hp i hi).1 (by norm_num)) (hnn i j)
  let c (i j : Fin N) := (if bad i j then 0 else 1/6 : ℝ) * cost i j
  let remCost (i j : Fin N) := if short i j then 0 else c i j
  have nn : ∀ i j, 0 ≤ remCost i j := by
    intro i j
    unfold remCost c
    split
    · exact le_rfl
    · exact mul_nonneg (by split <;> norm_num) (hnn i j)
  have pairs : (∑ i ∈ B, ∑ j ∈ B, c i j) ≤ ∑ i ∈ A, ∑ j ∈ A, remCost i j := by
    calc
      _ = ∑ i ∈ B, ∑ j ∈ B, remCost i j := by
        refine sum_congr rfl fun i hi => sum_congr rfl fun j hj => ?_
        exact (ite_eq_right (hfree i hi j hj)).symm
      _ ≤ ∑ i ∈ B, ∑ j ∈ A, remCost i j :=
        sum_le_sum fun i _ => sum_le_sum_of_subset_of_nonneg hB fun j _ _ => nn i j
      _ ≤ _ := sum_le_sum_of_subset_of_nonneg hB fun i _ _ => sum_nonneg fun j _ => nn i j
  have splitCost : (∑ i ∈ A, ∑ j ∈ A, if short i j then (1 : ℝ) / 12 else c i j) =
      (∑ i ∈ A, ∑ j ∈ A, if short i j then (1 : ℝ) / 12 else 0) +
      ∑ i ∈ A, ∑ j ∈ A, remCost i j := by
    simp only [← sum_add_distrib]
    refine sum_congr rfl fun i _ => sum_congr rfl fun j _ => ?_
    unfold remCost
    split <;> simp
  unfold c at splitCost pairs
  rw [splitCost]
  linarith only [sampled, loss, cross, pairs]

#print axioms sample_primary
#print axioms sample
#print axioms sample_aux
end WC
