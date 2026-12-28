import Directions
import DualGraph
import Weight
open LJ LJ.Shell Finset
open scoped Classical
noncomputable section
namespace WC
variable {N : ℕ} {l : Layer}
def primary (l : Layer) (x : Fin N → E3) (i : Fin N) :=
  univ.filter fun j => l.pri (dist (x j) (x i))
def extra (l : Layer) (x : Fin N → E3) (i : Fin N) :=
  univ.filter fun j => l.sec (dist (x j) (x i))

lemma apart (hl : Good l) (x : Fin N → E3) (i : Fin N) :
    Disjoint (primary l x i) (extra l x i) := by
  refine disjoint_left.mpr fun j hj hk => ?_
  linarith only [((mem_filter.mp hj).2).2, ((mem_filter.mp hk).2).1, hl.hb]

lemma allowed (hl : Good l) (x : Fin N → E3) (i j : Fin N)
    (hj : j ∈ primary l x i ∪ extra l x i) :
    0.948 ≤ dist (x j) (x i) ∧ dist (x j) (x i) ≤ 1.017 := by
  rcases mem_union.mp hj with h | h
  · have ht := (mem_filter.mp h).2
    exact ⟨hl.ha.trans ht.1, ht.2.trans (hl.hb.trans (by norm_num))⟩
  · have ht := (mem_filter.mp h).2
    exact ⟨le_trans (by norm_num) ht.1.le, ht.2.le.trans hl.hy'⟩

lemma prize_eq (hl : Good l) (x : Fin N → E3) (i : Fin N) :
    (∑ j ∈ ({i}ᶜ : Finset (Fin N)), prize l (dist (x j) (x i)^2)) =
    (∑ j ∈ primary l x i, l.prob (dist (x j) (x i)^2)) + ((extra l x i).card : ℝ)/6 := by
  have haux (j : Fin N) : aux l (dist (x j) (x i)^2) ↔ l.sec (dist (x j) (x i)) :=
    and_congr (sq_lt_sq₀ (by norm_num) dist_nonneg)
      (sq_lt_sq₀ dist_nonneg (by linarith [hl.hy]))
  calc
    _ = ∑ j, prize l (dist (x j) (x i)^2) := by
      refine sum_subset (subset_univ _) fun j _ h => ?_
      have hj : j = i := by simpa using h
      subst j
      have hh : ¬ l.pri (dist (x i) (x i)) := by
        intro ha; linarith [ha.1, hl.ha, dist_self (x i)]
      rw [prize, prob_zero hl dist_nonneg hh, ite_eq_right, add_zero]
      rw [haux, Layer.sec, dist_self]
      norm_num
    _ = _ := by
      unfold prize
      rw [sum_add_distrib]
      congr 1
      · symm
        refine sum_subset (filter_subset _ _) fun j _ hj => prob_zero hl dist_nonneg ?_
        exact fun h => hj (mem_filter.mpr ⟨mem_univ _, h⟩)
      · simp_rw [haux]
        rw [← sum_filter, sum_const, nsmul_eq_mul, mul_one_div]
        rfl

lemma conflict_flip {a b t : ℝ} (h : conflict a b t) : conflict b a t := by
  unfold conflict small wide at *
  rcases h with h | ⟨h,k⟩
  · left; linarith
  · right; constructor <;> linarith

lemma pair_budget (hT : TenDirections) (hl : Good l) (x : Fin N → E3) (i : Fin N)
    (S : Finset (Fin N)) (hs : S ⊆ primary l x i ∪ extra l x i) :
    (S.card:ℝ) ≤ 10 + 5*(nd x i:ℝ) + 2*(nf x i:ℝ) + ∑ j ∈ S, ∑ k ∈ S,
      price (fun j k => conflict (dist (x j) (x i)) (dist (x k) (x i)) (dist (x j) (x k)^2))
        (fun j k => 1.42 < dist (x j) (x k)) (nd x i) (nf x i) j k := by
  apply graph_mix
  · intro j k h; rw [dist_comm (x k) (x j)]; exact conflict_flip h
  · intro j k h; rw [dist_comm (x k) (x j)]; exact h
  · intro I hI
    exact pack10 hT (x i) x I (fun j hj => allowed hl x i j (hs (hI hj)))
  · intro I hI
    exact pack14 (x i) x I (fun j hj => allowed hl x i j (hs (hI hj)))

lemma collect (P A : Finset (Fin N)) (hd : Disjoint P A) (c : Fin N → Fin N → ℝ)
    (hpos : ∀ j k, 0 ≤ c j k) (hs : ∀ j k, c j k = c k j) :
    (∑ j ∈ P, ∑ k ∈ P, c j k) + 2 * (∑ j ∈ P, ∑ k ∈ A, c j k) +
      (∑ j ∈ A, ∑ k ∈ A, c j k) ≤ ∑ j, ∑ k, c j k := by
  have hcomm : (∑ j ∈ A, ∑ k ∈ P, c j k) = ∑ j ∈ P, ∑ k ∈ A, c j k := by
    rw [sum_comm]; exact sum_congr rfl fun j _ => sum_congr rfl fun k _ => hs k j
  calc
    _ = ∑ j ∈ P ∪ A, ∑ k ∈ P ∪ A, c j k := by
      simp only [sum_union hd, sum_add_distrib, hcomm]
      ring
    _ ≤ _ := by
      apply le_trans (b := ∑ j ∈ P ∪ A, ∑ k, c j k)
      · exact sum_le_sum fun j _ => sum_le_sum_of_subset_of_nonneg (subset_univ _)
          fun k _ _ => hpos j k
      · exact sum_le_sum_of_subset_of_nonneg (subset_univ _)
          fun j _ _ => sum_nonneg fun k _ => hpos j k

#print axioms pair_budget
#print axioms prize_eq
end WC
end
