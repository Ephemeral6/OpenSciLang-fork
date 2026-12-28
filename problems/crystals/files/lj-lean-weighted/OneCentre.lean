import Purse
import Charges
import Sample

open LJ LJ.Shell Finset
open scoped Classical
noncomputable section
namespace WC
variable {N : ℕ} {l : Layer}

lemma nearSymm (x : Fin N → E3) (j k : Fin N) (h : nearRel x j k) : nearRel x k j := by
  rwa [nearRel, dist_comm]

lemma priceSymm (x : Fin N → E3) (i j k : Fin N) : pairPrice x i j k = pairPrice x i k j := by
  have hc (a b t : ℝ) : conflict a b t ↔ conflict b a t := ⟨conflict_flip, conflict_flip⟩
  simp only [pairPrice, price]
  simp only [dist_comm (x k) (x j), hc (dist (x j) (x i)) (dist (x k) (x i)), ne_comm]

set_option maxHeartbeats 800000 in
theorem oneCentre (hT : TenDirections) (hl : Good l) (x : Fin N → E3) (i : Fin N) :
    (∑ j ∈ ({i}ᶜ : Finset (Fin N)), prize l (dist (x j) (x i)^2)) ≤
    10 + 19/2*(nd x i:ℝ) + 2*(nf x i:ℝ) + ∑ j, ∑ k, charge l x i j k := by
  rw [prize_eq hl]
  let P := primary l x i
  let A := extra l x i
  let p := fun j => l.prob (dist (x j) (x i)^2)
  let C := charge l x i
  let B : ℝ := 10 + 5*(nd x i:ℝ) + 2*(nf x i:ℝ)
  let c := pairPrice x i
  have hd := apart hl x i
  have hc := collect P A hd C (charge_nn hl x i) (charge_symm hl x i)
  have hp : ∀ j ∈ P, 0 ≤ p j ∧ p j ≤ 1 := fun j _ => prob_mem hl _
  have hcost : ∀ j k, 0 ≤ c j k := by
    intro j k
    unfold c pairPrice price
    split_ifs <;> positivity
  have hsym : ∀ j k, c j k = c k j := priceSymm x i
  have hdiag : ∀ j, c j j = 0 := by intro j; simp [c,pairPrice,price]
  have hpp : (∑ j ∈ P, ∑ k ∈ P, p j * p k * c j k) ≤ ∑ j ∈ P, ∑ k ∈ P, C j k :=
    sum_le_sum fun j hj => sum_le_sum fun k hk =>
      charge_pp hl x i j k (mem_filter.mp hj).2 (mem_filter.mp hk).2
  have hb : ∀ S ⊆ P ∪ A, (S.card : ℝ) ≤ B + ∑ j ∈ S, ∑ k ∈ S, c j k :=
    pair_budget hT hl x i
  have ha (j) (hj : j ∈ A) := allowed hl x i j (mem_union_right P hj)
  change (∑ j ∈ P, p j) + (A.card:ℝ)/6 ≤ _ + ∑ j, ∑ k, C j k
  rcases Nat.eq_zero_or_pos (nd x i) with h0 | h1
  · let bad := fun j k => j ≠ k ∧ small (dist (x j) (x i)) (dist (x k) (x i)) (dist (x j) (x k)^2)
    let short := fun j k => j ≠ k ∧ nearRel x j k
    have h := sample_aux P A p c B bad short hd hp hcost hsym hdiag hb
      (fun j _ k _ h => ⟨h.1.symm, nearSymm x j k h.2⟩)
      (fun _ _ h => h.1 rfl)
      (fun I hI hs => packColor (x i) x I (fun j hj => ha j (hI hj))
        (fun j hj k hk hjk => lt_of_not_ge (fun hh => hs j hj k hk ⟨hjk,hh⟩)))
    have hpa : (∑ j ∈ P, ∑ k ∈ A, p j / 6 * c j k) ≤ ∑ j ∈ P, ∑ k ∈ A, C j k :=
      sum_le_sum fun j hj => sum_le_sum fun k hk =>
        charge_pa hl x i j k (mem_filter.mp hj).2 (mem_filter.mp hk).2
    have haa : (∑ j ∈ A, ∑ k ∈ A, if short j k then (1:ℝ)/12
        else (if bad j k then 0 else 1/6 : ℝ) * c j k) ≤ ∑ j ∈ A, ∑ k ∈ A, C j k :=
      sum_le_sum fun j hj => sum_le_sum fun k hk =>
        charge_aa hl x i j k (mem_filter.mp hj).2 (mem_filter.mp hk).2 h0
    refine h.trans ?_
    refine (add_le_add (add_le_add (add_le_add le_rfl hpp)
      (mul_le_mul_of_nonneg_left hpa (by norm_num : (0:ℝ) ≤ 2))) haa).trans ?_
    unfold B
    linarith only [hc,Nat.cast_nonneg (α := ℝ) (nd x i)]
  · have h := sample_primary P p c B hp hsym hdiag
      (fun S hS => hb S (hS.trans (subset_union_left)))
    have hA := graph18 (nearRel x) (nearSymm x) A (nd x i) h1
      (fun I hI hs => pack18 (x i) x I (fun j hj => ha j (hI hj))
        (fun j hj k hk hjk => lt_of_not_ge (hs j hj k hk hjk)))
    have haa : (∑ j ∈ A, ∑ k ∈ A, if j ≠ k ∧ nearRel x j k then
        (1:ℝ)/6/(2*(1+(nd x i:ℝ))) else 0) ≤ ∑ j ∈ A, ∑ k ∈ A, C j k :=
      sum_le_sum fun j hj => sum_le_sum fun k hk =>
        charge18 hl x i j k (mem_filter.mp hj).2 (mem_filter.mp hk).2
    have hpa : 0 ≤ ∑ j ∈ P, ∑ k ∈ A, C j k :=
      sum_nonneg fun j _ => sum_nonneg fun k _ => charge_nn hl x i j k
    refine (add_le_add (h.trans (add_le_add le_rfl hpp))
      (hA.trans (add_le_add le_rfl haa))).trans ?_
    unfold B
    linarith only [hc,hpa]

#print axioms oneCentre
end WC
end
