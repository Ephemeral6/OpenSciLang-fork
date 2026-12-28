import DualGraph
import Joint
open LJ LJ.Shell Finset
open scoped RealInnerProductSpace Classical
namespace WC
variable {N : ℕ} {l : Layer}

noncomputable def pairPrice (x : Fin N → E3) (i : Fin N) : Fin N → Fin N → ℝ :=
  price (fun j k => conflict (dist (x j) (x i)) (dist (x k) (x i)) (dist (x j) (x k)^2))
    (fun j k => 1.42 < dist (x j) (x k)) (nd x i) (nf x i)

theorem charge_nn (hl : Good l) (x : Fin N → E3) (i j k : Fin N) :
    0 ≤ charge l x i j k := by
  unfold charge
  split
  · exact le_rfl
  · exact div_nonneg (joint_nn hl _ _ _) (by unfold denom; split <;> positivity)

private lemma sec_not_pri_charge (hl : Good l) {r : ℝ} (h : l.sec r) : ¬ l.pri r := by
  intro hp
  linarith only [hp.2, hl.hb, h.1]

private lemma joint_swap_charge (hl : Good l) (r s t : ℝ) :
    joint l r s t = joint l s r t := by
  have hw : wide s r t ↔ wide r s t := by
    unfold wide
    ring_nf
  have hc : conflict s r t ↔ conflict r s t := by
    unfold conflict small
    rw [hw]
    ring_nf
  by_cases hr : l.sec r
  · have hr' := sec_not_pri_charge hl hr
    by_cases hs : l.pri s
    · simp [joint, hr, hr', hs, hc]
    by_cases hsec : l.sec s <;> simp [joint, hr, hr', hs, hsec, hw]
  by_cases hs : l.sec s
  · have hs' := sec_not_pri_charge hl hs
    by_cases hp : l.pri r <;> simp [joint, hr, hs, hs', hp, hc]
  by_cases hp : l.pri r <;> by_cases hq : l.pri s <;>
    simp [joint, hp, hq, hr, hs, hc, mul_comm]

theorem charge_symm (hl : Good l) (x : Fin N → E3) (i j k : Fin N) :
    charge l x i j k = charge l x i k j := by
  by_cases h : j = k
  · subst k
    rfl
  simp only [charge, ite_eq_right h, ite_eq_right (Ne.symm h), dist_comm (x k) (x j),
    joint_swap_charge hl (dist (x k) (x i)) (dist (x j) (x i))]

/- On a distinct conflict pair, price is the reciprocal of the charge denominator.
   On every other pair its contribution vanishes. -/
private lemma charge_of_price (hl : Good l) (x : Fin N → E3) (i j k : Fin N) (w : ℝ)
    (hw : j ≠ k →
      conflict (dist (x j) (x i)) (dist (x k) (x i)) (dist (x j) (x k)^2) →
      joint l (dist (x j) (x i)) (dist (x k) (x i)) (dist (x j) (x k)^2) = w) :
    w * pairPrice x i j k ≤ charge l x i j k := by
  by_cases h : j ≠ k ∧ conflict (dist (x j) (x i)) (dist (x k) (x i)) (dist (x j) (x k)^2)
  · have he := hw h.1 h.2
    by_cases hlong : 1.42 < dist (x j) (x k) <;>
      simp [pairPrice, price, h.1, h.2, hlong, charge, he, denom, div_eq_mul_inv]
  · simpa only [pairPrice, price, ite_eq_right h, mul_zero] using charge_nn hl x i j k

theorem charge_pp (hl : Good l) (x : Fin N → E3) (i j k : Fin N)
    (hj : l.pri (dist (x j) (x i))) (hk : l.pri (dist (x k) (x i))) :
    l.prob (dist (x j) (x i)^2) * l.prob (dist (x k) (x i)^2) * pairPrice x i j k ≤
      charge l x i j k := by
  apply charge_of_price hl
  intro _ hc
  simp [joint, hj, hk, hc]

theorem charge_pa (hl : Good l) (x : Fin N → E3) (i j k : Fin N)
    (hj : l.pri (dist (x j) (x i))) (hk : l.sec (dist (x k) (x i))) :
    l.prob (dist (x j) (x i)^2) / 6 * pairPrice x i j k ≤ charge l x i j k := by
  apply charge_of_price hl
  intro _ hc
  simp [joint, hj, hk, sec_not_pri_charge hl hk, hc]

theorem charge18 (hl : Good l) (x : Fin N → E3) (i j k : Fin N)
    (hj : l.sec (dist (x j) (x i))) (hk : l.sec (dist (x k) (x i))) :
    (if j ≠ k ∧ nearRel x j k then (1:ℝ)/6/(2*(1+(nd x i:ℝ))) else 0) ≤ charge l x i j k := by
  split
  · rename_i h
    have hr : dist (x j) (x k) ≤ 0.91 := h.2
    have ht := pow_le_pow_left₀ dist_nonneg hr 2
    have hlong : ¬ 1.42 < dist (x j) (x k) := by linarith only [hr]
    simp [charge, h.1, joint, sec_not_pri_charge hl hj, sec_not_pri_charge hl hk,
      hj, hk, ht, denom, hlong]
  · exact charge_nn hl x i j k

theorem charge_aa (hl : Good l) (x : Fin N → E3) (i j k : Fin N)
    (hj : l.sec (dist (x j) (x i))) (hk : l.sec (dist (x k) (x i))) (hd : nd x i = 0) :
    (if j ≠ k ∧ nearRel x j k then (1 : ℝ) / 12
     else (if j ≠ k ∧ small (dist (x j) (x i)) (dist (x k) (x i)) (dist (x j) (x k)^2)
       then 0 else 1/6 : ℝ) * pairPrice x i j k) ≤ charge l x i j k := by
  split
  · rename_i hshort
    have h := charge18 hl x i j k hj hk
    rw [ite_eq_left hshort, hd] at h
    norm_num at h
    exact h
  · split
    · rw [zero_mul]
      exact charge_nn hl x i j k
    · rename_i hbad
      apply charge_of_price hl
      intro hjk hc
      have hw := hc.resolve_left (fun hs => hbad ⟨hjk, hs⟩)
      simp [joint, sec_not_pri_charge hl hj, sec_not_pri_charge hl hk, hj, hk, hw]

end WC

#print axioms WC.charge_nn
#print axioms WC.charge_symm
#print axioms WC.charge_pp
#print axioms WC.charge_pa
#print axioms WC.charge_aa
#print axioms WC.charge18
