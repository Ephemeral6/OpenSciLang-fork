import LJLean.Geometry

/-! Common centres for a fixed edge, §4 of lj-weighted-centres. -/

namespace WC

open LJ LJ.Shell Finset
open scoped RealInnerProductSpace

/- The difference of the squared endpoint distances controls the axial
   coordinate, while their sum determines the squared midpoint radius. -/
private lemma lens_coords {r x y a t k : ℝ} (hr : 0 < r) (hk : 0.068 ≤ k * r)
    (hx : 0.948 ≤ x ∧ x ≤ 1.017) (hy : 0.948 ≤ y ∧ y ≤ 1.017)
    (hP : x ^ 2 = (a + r / 2) ^ 2 + t ^ 2)
    (hQ : y ^ 2 = (a - r / 2) ^ 2 + t ^ 2) :
    a ^ 2 ≤ k ^ 2 ∧ 2 * (a ^ 2 + t ^ 2) = x ^ 2 + y ^ 2 - r ^ 2 / 2 := by
  have bounds {u : ℝ} (hu : 0.948 ≤ u ∧ u ≤ 1.017) :
      (0.948 : ℝ) ^ 2 ≤ u ^ 2 ∧ u ^ 2 ≤ (1.017 : ℝ) ^ 2 := by
    exact ⟨pow_le_pow_left₀ (by norm_num) hu.1 2,
      pow_le_pow_left₀ (by linarith [hu.1]) hu.2 2⟩
  constructor
  · apply sq_le_sq' <;> apply le_of_mul_le_mul_right _ hr <;>
      linarith only [hk, hP, hQ, bounds hx, bounds hy]
  · linarith only [hP, hQ]

private lemma lens_span {a b k : ℝ} (ha : a ^ 2 ≤ k ^ 2) (hb : b ^ 2 ≤ k ^ 2) :
    (a - b) ^ 2 ≤ 4 * k ^ 2 := by
  linarith [sq_nonneg (a + b)]

/-- Six centres would give two close transverse projections. -/
theorem lens_mixed {N : ℕ} {P Q : E3} (p : Fin N → E3) (I : Finset (Fin N))
    (hr : 0.91 < dist P Q)
    (hx : ∀ i ∈ I, 0.948 ≤ dist (p i) P ∧ dist (p i) P ≤ 1.017)
    (hy : ∀ i ∈ I, 0.948 ≤ dist (p i) Q ∧ dist (p i) Q ≤ 1.017)
    (hm : ∀ i ∈ I, dist (p i) P ^ 2 + dist (p i) Q ^ 2 ≤ (0.995 : ℝ) ^ 2 + 1.017 ^ 2)
    (hs : ∀ i ∈ I, ∀ j ∈ I, i ≠ j → 0.91 < dist (p i) (p j)) : I.card ≤ 5 := by
  by_contra! h
  obtain ⟨f, hinj, hf⟩ := pick I h
  have hr0 : 0 < dist P Q := by linarith
  obtain ⟨a, z, hd, hP, hQ⟩ := axis (dist_pos.mp hr0)
  have hc (i : Fin 6) := lens_coords hr0 (k := 0.075) (by linarith only [hr])
    (hx _ (hf i)) (hy _ (hf i)) (hP (p (f i))) (hQ (p (f i)))
  have hz (i : Fin 6) : ‖z (p (f i))‖ ^ 2 ≤ 0.8052 := by
    have hr2 := pow_le_pow_left₀ (by norm_num) hr.le 2
    linarith only [hr2, (hc i).2, hm _ (hf i), sq_nonneg (a (p (f i)))]
  obtain ⟨i, j, hij, hclose⟩ := six (fun i => z (p (f i))) hz
  have sep := hs _ (hf i) _ (hf j) (hinj.ne hij)
  have sep2 := (sq_lt_sq₀ (by norm_num) dist_nonneg).mpr sep
  linarith only [sep2, hd (p (f i)) (p (f j)), hclose, lens_span (hc i).1 (hc j).1]

/- Double the three projections by including their negatives. The separation
   bounds for differences and sums then contradict the six-point disc bound. -/
private lemma lens_antipodes (z : Fin 3 → ℂ)
    (hz : ∀ i, ‖z i‖ ^ 2 ≤ 0.473)
    (hd : ∀ i j, i ≠ j → 0.473 < ‖z i - z j‖ ^ 2)
    (hs : ∀ i j, 0.473 < ‖z i + z j‖ ^ 2) : False := by
  let e : Fin 6 ≃ Fin 3 ⊕ Fin 3 := (finSumFinEquiv (m := 3) (n := 3)).symm
  let w : Fin 3 ⊕ Fin 3 → ℂ := Sum.elim z (fun i => -z i)
  have hw (i : Fin 3 ⊕ Fin 3) : ‖w i‖ ^ 2 ≤ 0.473 := by
    cases i with
    | inl i => exact hz i
    | inr i => simpa [w] using hz i
  have far (i j : Fin 3 ⊕ Fin 3) (h : i ≠ j) : 0.473 < ‖w i - w j‖ ^ 2 := by
    cases i with
    | inl i =>
      cases j with
      | inl j => exact hd i j (fun he => h (congrArg Sum.inl he))
      | inr j => simpa [w] using hs i j
    | inr i =>
      rw [norm_sub_rev]
      cases j with
      | inl j => simpa [w] using hs j i
      | inr j =>
        change 0.473 < ‖-z j - -z i‖ ^ 2
        rw [neg_sub_neg]
        exact hd i j (fun he => h (congrArg Sum.inr he))
  obtain ⟨i, j, hij, hclose⟩ := six (fun i => w (e i)) (fun i => hw (e i))
  exact (far _ _ (e.injective.ne hij)).not_ge hclose

/- The diameter estimate uses the full midpoint radii. Rounding their upper
   bound to 0.473 is only permissible after excluding distances above 1.375. -/
private lemma lens_diameter {a b : ℝ} {z w : ℂ}
    (hi : 4 * (a ^ 2 + ‖z‖ ^ 2) ≤ (1.375 : ℝ) ^ 2)
    (hj : 4 * (b ^ 2 + ‖w‖ ^ 2) ≤ (1.375 : ℝ) ^ 2) :
    (a - b) ^ 2 + ‖z - w‖ ^ 2 ≤ (1.375 : ℝ) ^ 2 := by
  linarith only [hi, hj, parallelogram_law_with_norm ℝ z w,
    sq_nonneg (a + b), sq_nonneg ‖z + w‖]

/-- On a long edge with the stated diameter and angle bounds, three mutually
    separated centres avoiding the middle distance interval are impossible. -/
theorem lens_two {N : ℕ} {P Q : E3} {B : ℝ} (p : Fin N → E3) (I : Finset (Fin N))
    (hr : 1.42 < dist P Q)
    (hdiam : 4 * B ^ 2 ≤ dist P Q ^ 2 + 1.375 ^ 2)
    (hx : ∀ i ∈ I, 0.948 ≤ dist (p i) P ∧ dist (p i) P ≤ 1.017)
    (hy : ∀ i ∈ I, 0.948 ≤ dist (p i) Q ∧ dist (p i) Q ≤ 1.017)
    (hm : ∀ i ∈ I, dist (p i) P ^ 2 + dist (p i) Q ^ 2 ≤ 2 * B ^ 2)
    (hf : ∀ i ∈ I, 2 * dist P Q ^ 2 ≤
      2.209058 * (dist (p i) P ^ 2 + dist (p i) Q ^ 2))
    (hs : ∀ i ∈ I, ∀ j ∈ I, i ≠ j → 0.91 < dist (p i) (p j) ∧
      (dist (p i) (p j) < 1.07 ∨ 1.375 < dist (p i) (p j))) : I.card ≤ 2 := by
  by_contra! h
  obtain ⟨f, hinj, hmem⟩ := pick I h
  have hr0 : 0 < dist P Q := by linarith only [hr]
  obtain ⟨a, z, hd, hP, hQ⟩ := axis (dist_pos.mp hr0)
  let u (i : Fin 3) := p (f i)
  have hc (i : Fin 3) := lens_coords hr0 (k := 0.05) (by linarith only [hr])
    (hx _ (hmem i)) (hy _ (hmem i)) (hP (u i)) (hQ (u i))
  have radius (i : Fin 3) : 4 * (a (u i) ^ 2 + ‖z (u i)‖ ^ 2) ≤ (1.375 : ℝ) ^ 2 := by
    linarith only [(hc i).2, hm _ (hmem i), hdiam]
  have lower (i : Fin 3) : 0.405 ≤ ‖z (u i)‖ ^ 2 := by
    have hr2 := pow_le_pow_left₀ (by norm_num) hr.le 2
    linarith only [hr2, hf _ (hmem i), (hc i).1, (hc i).2]
  have upper (i j : Fin 3) : ‖z (u i) - z (u j)‖ ^ 2 < (1.07 : ℝ) ^ 2 := by
    by_cases hij : i = j
    · subst j
      norm_num
    have hshort : dist (u i) (u j) < 1.07 := by
      refine (hs _ (hmem i) _ (hmem j) (hinj.ne hij)).2.resolve_right ?_
      intro hlong
      have hlong2 := (sq_lt_sq₀ (by norm_num) dist_nonneg).mpr hlong
      linarith only [hlong2, hd (u i) (u j), lens_diameter (radius i) (radius j)]
    have hshort2 := (sq_lt_sq₀ dist_nonneg (by norm_num)).mpr hshort
    linarith only [hshort2, hd (u i) (u j), sq_nonneg (a (u i) - a (u j))]
  apply lens_antipodes (fun i => z (u i))
  · intro i
    linarith only [radius i, sq_nonneg (a (u i))]
  · intro i j hij
    have sep := (hs _ (hmem i) _ (hmem j) (hinj.ne hij)).1
    have sep2 := (sq_lt_sq₀ (by norm_num) dist_nonneg).mpr sep
    linarith only [sep2, hd (u i) (u j), lens_span (hc i).1 (hc j).1]
  · intro i j
    linarith only [parallelogram_law_with_norm ℝ (z (u i)) (z (u j)),
      lower i, lower j, upper i j]

#print axioms lens_two
#print axioms lens_mixed

end WC
