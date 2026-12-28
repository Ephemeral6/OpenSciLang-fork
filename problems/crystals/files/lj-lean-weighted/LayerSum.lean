import Discharge
import OneCentre
import Rows

open LJ LJ.Shell Finset
open scoped Classical
noncomputable section
namespace WC
variable {N : ℕ} {l : Layer}

lemma countCost (R : Fin N → Fin N → Prop) (c : ℝ) (i : Fin N) :
    (∑ j ∈ ({i}ᶜ : Finset (Fin N)), if R i j then c else 0) =
      c * (deg R univ i:ℝ) := by
  rw [← sum_filter, sum_const, nsmul_eq_mul, mul_comm]
  have he : ({i}ᶜ : Finset (Fin N)).filter (R i) =
      univ.filter (fun j => j ≠ i ∧ R i j) := by ext; simp
  rw [he]
  rfl

lemma sumPenalty (hl : Good l) (x : Fin N → E3) (j : Fin N) :
    19/2 * (nd x j:ℝ) + ∑ k, ∑ i, charge l x i j k ≤
    ∑ k ∈ ({j}ᶜ : Finset (Fin N)), l.pen (dist (x j) (x k)^2) := by
  have he : (∑ k ∈ ({j}ᶜ : Finset (Fin N)), ∑ i, charge l x i j k) =
      ∑ k, ∑ i, charge l x i j k := by
    refine sum_subset (subset_univ _) fun k _ hk => ?_
    have hkj : k = j := by simpa using hk
    simp [charge,hkj]
  rw [← he,nd,← countCost,← sum_add_distrib]
  refine sum_le_sum fun k hk => ?_
  have hkj : k ≠ j := by simpa using hk
  exact add_le_of_le_sub_left (discharge hl x j k hkj.symm)

theorem layerSum (hT : TenDirections) (hl : Good l) (x : Fin N → E3) :
    (∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)), l.g (dist (x i) (x j)^2)) ≤ 10 * N := by
  have h1 (i) :
      (∑ j ∈ ({i}ᶜ : Finset (Fin N)), l.g (dist (x i) (x j)^2)) ≤
        10 + 19/2*(nd x i:ℝ) + (∑ j, ∑ k, charge l x i j k) -
         ∑ j ∈ ({i}ᶜ : Finset (Fin N)), l.pen (dist (x i) (x j)^2) := by
    have h := oneCentre hT hl x i
    have hp : (∑ j ∈ ({i}ᶜ : Finset (Fin N)), prize l (dist (x j) (x i)^2)) =
        ∑ j ∈ ({i}ᶜ : Finset (Fin N)), prize l (dist (x i) (x j)^2) :=
      sum_congr rfl fun j _ => by rw [dist_comm]
    rw [hp] at h
    have he : (∑ j ∈ ({i}ᶜ : Finset (Fin N)), if mid (dist (x i) (x j)^2) then (2:ℝ) else 0) =
        2*(nf x i:ℝ) := countCost (midRel x) 2 i
    unfold Layer.g
    simp only [sum_sub_distrib,he]
    unfold prize at h
    linarith only [h]
  refine (sum_le_sum (s := univ) (fun i _ => h1 i)).trans ?_
  have h := sum_le_sum (s := univ) (fun j _ => sumPenalty hl x j)
  have hperm : (∑ i, ∑ j, ∑ k, charge l x i j k) = ∑ j, ∑ k, ∑ i, charge l x i j k := by
    rw [sum_comm]
    exact sum_congr rfl fun _ _ => sum_comm
  simp only [sum_sub_distrib, sum_add_distrib, sum_const, nsmul_eq_mul, card_univ,
    Fintype.card_fin, hperm] at h ⊢
  linarith only [h]

theorem layers_sum (hT : TenDirections) (x : Fin N → E3) (rows : List LayerData)
    (hr : ∀ r ∈ rows, Good r.layer ∧ 0 ≤ r.w) :
    (∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)), Gsum rows (dist (x i) (x j)^2)) ≤
      10 * (rows.map (fun r => (r.w:ℝ))).sum * N := by
  induction rows with
  | nil => simp [Gsum]
  | cons r rows ih =>
    obtain ⟨hl,hw⟩ := hr r (List.mem_cons_self ..)
    have hh := ih fun t ht => hr t (List.mem_cons_of_mem _ ht)
    have hg := mul_le_mul_of_nonneg_left (layerSum hT hl x) (show (0:ℝ) ≤ r.w by exact_mod_cast hw)
    unfold Gsum at hh ⊢
    simp only [List.map_cons, List.sum_cons, sum_add_distrib, ← mul_sum]
    linarith only [hh,hg]

#print axioms layerSum
#print axioms layers_sum
end WC
end
