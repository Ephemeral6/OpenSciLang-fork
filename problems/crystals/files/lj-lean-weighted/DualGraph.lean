import LJLean.Geometry

open LJ LJ.Shell Finset
open scoped RealInnerProductSpace Classical
namespace WC
variable {N : ℕ}

noncomputable def price (R L : Fin N → Fin N → Prop) (d f : ℕ) (u v : Fin N) : ℝ :=
  if u ≠ v ∧ R u v then
    if L u v then 1 / (2 * (1 + (d:ℝ) + f)) else 1 / (2 * (1 + (d:ℝ)))
  else 0

/-- A constant charge on each ordered edge counts the degree, ignoring loops. -/
private lemma edge_sum (R : Fin N → Fin N → Prop) (S : Finset (Fin N)) (i : Fin N)
    (c : ℝ) :
    (∑ j ∈ S, if i ≠ j ∧ R i j then c else 0) = (deg R S i : ℝ) * c := by
  rw [← sum_filter, sum_const, nsmul_eq_mul]
  simp only [deg, ne_comm]

/-- Caro–Wei with q = 1 + d, in ordered-pair form. -/
private lemma graph_bound (R : Fin N → Fin N → Prop) (hR : ∀ u v, R u v → R v u)
    (S : Finset (Fin N)) (d m : ℕ)
    (hm : ∀ I ⊆ S, (∀ u ∈ I, ∀ v ∈ I, u ≠ v → ¬ R u v) → I.card ≤ m) :
    (S.card:ℝ) ≤ (m:ℝ) * (2 + (d:ℝ)) / 2 + ∑ i ∈ S, ∑ j ∈ S,
      (if i ≠ j ∧ R i j then (1:ℝ)/(2*(1+(d:ℝ))) else 0) := by
  obtain ⟨I, hI, hind, hc⟩ := caro_wei' R hR S (1 + d)
  have hi : (I.card : ℝ) ≤ m := by exact_mod_cast hm I hI hind
  push_cast at hc
  have hb := hc.trans (mul_le_mul_of_nonneg_left hi (by positivity))
  simp only [edge_sum, mul_one_div, ← sum_div]
  rw [← sub_le_iff_le_add', le_div_iff₀ (by positivity)]
  linarith only [hb]

theorem graph_mix (R L : Fin N → Fin N → Prop)
    (hR : ∀ u v, R u v → R v u) (hL : ∀ u v, L u v → L v u)
    (S : Finset (Fin N)) (d f : ℕ)
    (h10 : ∀ I ⊆ S, (∀ u ∈ I, ∀ v ∈ I, u ≠ v → ¬ R u v) → I.card ≤ 10)
    (h14 : ∀ I ⊆ S, (∀ u ∈ I, ∀ v ∈ I, u ≠ v → ¬ (R u v ∧ ¬ L u v)) → I.card ≤ 14) :
    (S.card:ℝ) ≤ 10 + 5*(d:ℝ) + 2*(f:ℝ) + ∑ i ∈ S, ∑ j ∈ S, price R L d f i j := by
  obtain ⟨T,he⟩ : ∃ T : Fin N → Fin N → Prop, T = fun i j => R i j ∧ ¬ L i j :=
    ⟨_, rfl⟩
  have hT : ∀ i j, T i j → T j i := by
    rw [he]; exact fun i j h => ⟨hR i j h.1, fun h' => h.2 (hL j i h')⟩
  have ha := graph_bound R hR S d 10 h10
  have hb := graph_bound T hT S d 14 (by rw [he]; exact h14)
  norm_num only [Nat.cast_ofNat] at ha hb
  let q : ℝ := 1 + (d:ℝ)
  have hq : 0 < q := by unfold q; positivity
  -- Work before division by q + f. Ordinary edges occur in both sums.
  have hcost :
      (q + f) * (∑ i ∈ S, ∑ j ∈ S, price R L d f i j) =
      q * (∑ i ∈ S, ∑ j ∈ S, if i ≠ j ∧ R i j then (1:ℝ)/(2*q) else 0) +
      (f:ℝ) * (∑ i ∈ S, ∑ j ∈ S, if i ≠ j ∧ T i j then (1:ℝ)/(2*q) else 0) := by
    simp only [mul_sum, ← sum_add_distrib]
    refine sum_congr rfl fun i _ => sum_congr rfl fun j _ => ?_
    by_cases hij : i = j
    · simp [hij, price]
    by_cases hr : R i j
    · by_cases hl : L i j
      · simp [price, he, hij, hr, hl, q]
        field_simp
      · simp [price, he, hij, hr, hl, q, add_mul]
    · simp [price, he, hr]
  -- The slack in the constant term is 2 f (f - 1), including f = 0.
  have hf : 0 ≤ (f:ℝ) * (f - 1) := by
    rcases Nat.eq_zero_or_pos f with h | h
    · simp [h]
    · have h' : (1:ℝ) ≤ f := by exact_mod_cast h
      exact mul_nonneg (by positivity) (sub_nonneg.mpr h')
  apply le_of_mul_le_mul_left _ (show 0 < q + (f:ℝ) by positivity)
  rw [mul_add, hcost]
  have ha' := mul_le_mul_of_nonneg_left ha hq.le
  have hb' := mul_le_mul_of_nonneg_left hb (Nat.cast_nonneg (α := ℝ) f)
  unfold q at ha' ⊢
  linear_combination ha' + hb' + 2 * hf

theorem graph18 (R : Fin N → Fin N → Prop) (hR : ∀ u v, R u v → R v u)
    (S : Finset (Fin N)) (d : ℕ) (hd : 1 ≤ d)
    (h18 : ∀ I ⊆ S, (∀ u ∈ I, ∀ v ∈ I, u ≠ v → ¬ R u v) → I.card ≤ 18) :
    (S.card:ℝ)/6 ≤ (27/6 :ℝ)*d + ∑ i ∈ S, ∑ j ∈ S,
      (if i ≠ j ∧ R i j then (1:ℝ)/6/(2*(1+(d:ℝ))) else 0) := by
  have hb := graph_bound R hR S d 18 h18
  have hd' : (1:ℝ) ≤ d := by exact_mod_cast hd
  norm_num only [Nat.cast_ofNat] at hb
  simp only [edge_sum, ← sum_mul] at hb ⊢
  rw [div_right_comm (1:ℝ) 6, ← mul_div_assoc]
  linarith only [hb, hd']

#print axioms graph_mix
#print axioms graph18

end WC
