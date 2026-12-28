import Edge
import Weight

/-! Local joint costs for weighted centres, §§3–5. Here t is a squared distance. -/

open LJ LJ.Shell Finset
open scoped RealInnerProductSpace
namespace WC
variable {l : Layer} {x y t : ℝ}

private lemma joint_cases (l : Layer) (x y t : ℝ) :
    joint l x y t = 0 ∨
    (l.pri x ∧ l.pri y ∧ conflict x y t ∧ joint l x y t = l.prob (x^2) * l.prob (y^2)) ∨
    (l.pri x ∧ l.sec y ∧ conflict x y t ∧ joint l x y t = l.prob (x^2)/6) ∨
    (l.sec x ∧ l.pri y ∧ conflict x y t ∧ joint l x y t = l.prob (y^2)/6) ∨
    (l.sec x ∧ l.sec y ∧ (t ≤ 0.91^2 ∨ wide x y t) ∧ joint l x y t = 1/6) := by
  unfold joint
  split
  · rename_i hx
    split
    · rename_i hy
      split
      · exact .inr (.inl ⟨hx, hy, by assumption, rfl⟩)
      · exact .inl rfl
    · split
      · rename_i h
        exact .inr (.inr (.inl ⟨hx, h.1, h.2, rfl⟩))
      · exact .inl rfl
  · split
    · rename_i hx
      split
      · rename_i hy
        split
        · exact .inr (.inr (.inr (.inl ⟨hx, hy, by assumption, rfl⟩)))
        · exact .inl rfl
      · split
        · rename_i h
          exact .inr (.inr (.inr (.inr ⟨hx, h.1, h.2, rfl⟩)))
        · exact .inl rfl
    · exact .inl rfl

theorem joint_nn (hl : Good l) (x y t : ℝ) : 0 ≤ joint l x y t := by
  have hx := (prob_mem hl (x^2)).1
  have hy := (prob_mem hl (y^2)).1
  unfold joint
  split_ifs <;> positivity

theorem joint_le (hl : Good l) (x y t : ℝ) : joint l x y t ≤ 1 := by
  obtain ⟨hx, hx'⟩ := prob_mem hl (x^2)
  obtain ⟨hy, hy'⟩ := prob_mem hl (y^2)
  have hp := mul_le_mul hx' hy' hy zero_le_one
  unfold joint
  split_ifs <;> linarith only [hx', hy', hp]

private lemma radius_bounds (hl : Good l) (h : l.pri x ∨ l.sec x) :
    0.948 ≤ x ∧ x ≤ l.y := by
  rcases h with hx | hx
  · exact ⟨hl.ha.trans hx.1, by linarith only [hx.2, hl.hb, hl.hy]⟩
  · exact ⟨by linarith only [hx.1], hx.2.le⟩

private lemma joint_radii (hl : Good l) (hp : 0 < joint l x y t) :
    (0.948 ≤ x ∧ x ≤ l.y) ∧ (0.948 ≤ y ∧ y ≤ l.y) := by
  rcases (joint_cases l x y t).resolve_left hp.ne' with
    ⟨hx,hy,_⟩ | ⟨hx,hy,_⟩ | ⟨hx,hy,_⟩ | ⟨hx,hy,_⟩
  all_goals
    constructor <;> apply radius_bounds hl <;> first | exact .inl (by assumption) | exact .inr (by assumption)

theorem joint_mem (hl : Good l) (hp : 0 < joint l x y t) :
    (0.948 ≤ x ∧ x ≤ 1.017) ∧ (0.948 ≤ y ∧ y ≤ 1.017) := by
  obtain ⟨⟨hx,hx'⟩,hy,hy'⟩ := joint_radii hl hp
  exact ⟨⟨hx,hx'.trans hl.hy'⟩, hy,hy'.trans hl.hy'⟩

private lemma pri_sq_upper (hl : Good l) (hx : l.pri x) : x^2 ≤ 0.995^2 :=
  pow_le_pow_left₀ (by linarith only [hl.ha, hx.1]) (hx.2.trans hl.hb) 2

private lemma sec_sq_lower (hx : l.sec x) : 1.007^2 ≤ x^2 :=
  pow_le_pow_left₀ (by norm_num) hx.1.le 2

private lemma wide_lower (hw : wide x y t) : 1.092018*(x^2+y^2) ≤ 2*t := by
  linarith only [hw.1, sq_nonneg (x-y)]

theorem joint_mixed (hl : Good l) (hp : 0 < joint l x y t) (h : 0.91^2 < t) (h' : t < 1) :
    x^2 + y^2 ≤ (0.995:ℝ)^2 + 1.017^2 := by
  obtain ⟨⟨hx,hx'⟩,hy,hy'⟩ := joint_mem hl hp
  have hxs := pow_le_pow_left₀ (by linarith only [hx]) hx' 2
  have hys := pow_le_pow_left₀ (by linarith only [hy]) hy' 2
  rcases (joint_cases l x y t).resolve_left hp.ne' with
    ⟨ha,_,_⟩ | ⟨ha,_,_⟩ | ⟨_,hb,_⟩ | ⟨ha,hb,hw,_⟩
  · exact add_le_add (pri_sq_upper hl ha) hys
  · exact add_le_add (pri_sq_upper hl ha) hys
  · rw [add_comm (x^2)]
    exact add_le_add (pri_sq_upper hl hb) hxs
  · linarith only [wide_lower (hw.resolve_left h.not_ge), sec_sq_lower ha, sec_sq_lower hb, h']

theorem joint_far (hl : Good l) (hp : 0 < joint l x y t) (h : 1.42^2 < t) :
    2*t ≤ 2.209058 * (x^2+y^2) := by
  have hc : conflict x y t := by
    rcases (joint_cases l x y t).resolve_left hp.ne' with
      ⟨_,_,hc,_⟩ | ⟨_,_,hc,_⟩ | ⟨_,_,hc,_⟩ | ⟨_,_,hw,_⟩
    · exact hc
    · exact hc
    · exact hc
    · exact .inr (hw.resolve_left (by linarith only [h]))
  rcases hc with hs | hw
  · obtain ⟨⟨hx,_⟩,hy,_⟩ := joint_mem hl hp
    have hxy : 0 ≤ x*y := mul_nonneg (by linarith only [hx]) (by linarith only [hy])
    unfold small at hs
    linarith only [hs, hxy, sq_nonneg x, sq_nonneg y]
  · linarith only [hw.2, sq_nonneg (x-y)]

theorem joint_zero (hl : Good l) (h : 2.209058*l.y^2 < t) : joint l x y t = 0 := by
  symm
  refine (joint_nn hl x y t).eq_or_lt.resolve_right fun hp => ?_
  obtain ⟨⟨hx,hx'⟩,hy,hy'⟩ := joint_radii hl hp
  have ht : 1.42^2 < t := by linarith only [h, pow_le_pow_left₀ (by norm_num) hl.hy.le 2]
  linarith only [joint_far hl hp ht, h, pow_le_pow_left₀ (by linarith only [hx]) hx' 2,
    pow_le_pow_left₀ (by linarith only [hy]) hy' 2]

/- All cases involving an auxiliary neighbour cost at most one sixth.
In particular the auxiliary pair uses a single colour draw. -/
private lemma primary_or_sixth (hl : Good l) (hp : 0 < joint l x y t) :
    (l.pri x ∧ l.pri y ∧ joint l x y t = l.prob (x^2) * l.prob (y^2)) ∨
    joint l x y t ≤ 1/6 := by
  rcases (joint_cases l x y t).resolve_left hp.ne' with
    ⟨hx,hy,_,he⟩ | ⟨_,_,_,he⟩ | ⟨_,_,_,he⟩ | ⟨_,_,_,he⟩
  · exact .inl ⟨hx, hy, he⟩
  · exact .inr (he.le.trans (div_le_div_of_nonneg_right (prob_mem hl _).2 (by norm_num)))
  · exact .inr (he.le.trans (div_le_div_of_nonneg_right (prob_mem hl _).2 (by norm_num)))
  · exact .inr he.le

theorem joint_half (hl : Good l) (hp : 0 < joint l x y t) (h : 2*0.987^2 ≤ x^2+y^2) :
    joint l x y t ≤ 1/2 := by
  rcases primary_or_sixth hl hp with ⟨hx,hy,he⟩ | hs
  · exact he.le.trans (pri_tail hl hx hy h)
  · exact hs.trans (by norm_num)

theorem joint_sixth (hl : Good l) (hp : 0 < joint l x y t) (h : 2*0.995^2 < x^2+y^2) :
    joint l x y t ≤ 1/6 := by
  rcases primary_or_sixth hl hp with ⟨hx,hy,_⟩ | hs
  · linarith only [pri_sq_upper hl hx, pri_sq_upper hl hy, h]
  · exact hs

theorem far_nn (l : Layer) (t : ℝ) : 0 ≤ l.far t := sq_nonneg _

theorem joint_max (hl : Good l) (hp : 0 < joint l x y t) (h : 1.42^2 < t) :
    joint l x y t ≤ 5/6 * l.far t + 1/6 := by
  rcases primary_or_sixth hl hp with ⟨hx,hy,he⟩ | hs
  · have hf := he.le.trans (pri_far hl hx hy (joint_far hl hp h))
    linarith only [hf, joint_le hl x y t]
  · linarith only [hs, far_nn l t]

private lemma mixed_nn (hl : Good l) (t : ℝ) : 0 ≤ l.mixed t := by
  have hm : 0 ≤ l.m := by linarith only [hl.ha, hl.ham]
  have hmz : l.M < l.Z := pow_lt_pow_left₀ hl.hmb hm (by decide : 2 ≠ 0)
  exact div_nonneg (up_mem hmz _).1 (by norm_num)

theorem short_sum_nn (hl : Good l) (t : ℝ) : 0 ≤ l.short t + l.ordinary t + l.mixed t :=
  add_nonneg (add_nonneg (sq_nonneg _) (sq_nonneg _)) (mixed_nn hl t)

theorem pen_nn (hl : Good l) (t : ℝ) (h : 0.91^2 < t) : 0 ≤ l.pen t := by
  have hs := short_sum_nn hl t
  have hf := far_nn l t
  rw [Layer.pen, ite_eq_right h.not_ge]
  split_ifs <;> positivity

theorem joint_ordinary (hl : Good l) (hp : 0 < joint l x y t) (h : 0.91^2 < t) :
    joint l x y t ≤ l.short t + l.ordinary t + l.mixed t := by
  have hs : 0 ≤ l.short t := sq_nonneg _
  have ho : 0 ≤ l.ordinary t := sq_nonneg _
  have hm := mixed_nn hl t
  -- With an auxiliary radius, the lower wide-angle cutoff forces dn = 1.
  have aux_wide (hw : wide x y t) (ha : 0.948^2 + 1.007^2 ≤ x^2 + y^2) :
      joint l x y t ≤ l.short t + l.ordinary t + l.mixed t := by
    have ht : l.M ≤ t / 1.092018 := by
      apply (le_div_iff₀ (by norm_num : (0:ℝ) < 1.092018)).2
      linarith only [wide_lower hw, ha, hl.hmid]
    have hone : l.ordinary t = 1 := by rw [Layer.ordinary, dn, ite_eq_left ht, one_pow]
    linarith only [joint_le hl x y t, hs, hone, hm]
  obtain ⟨⟨hx,_⟩,hy,_⟩ := joint_mem hl hp
  have hxs := pow_le_pow_left₀ (by norm_num) hx 2
  have hys := pow_le_pow_left₀ (by norm_num) hy 2
  rcases (joint_cases l x y t).resolve_left hp.ne' with
    ⟨ha,hb,hc,he⟩ | ⟨ha,hb,hc,he⟩ | ⟨ha,hb,hc,he⟩ | ⟨_,hb,hc,_⟩
  · rcases hc with hsmall | hw
    · unfold small at hsmall
      have hu := he.le.trans (pri_short hl ha hb hsmall.le)
      linarith only [hu, ho, hm]
    · have hu := he.le.trans (pri_ordinary hl ha hb (wide_lower hw))
      linarith only [hu, hs, hm]
  · rcases hc with hsmall | hw
    · unfold small at hsmall
      have hu := he.le.trans (mix_short hl ha hb hsmall.le)
      linarith only [hu, hs, ho]
    · exact aux_wide hw (add_le_add hxs (sec_sq_lower hb))
  · rcases hc with hsmall | hw
    · unfold small at hsmall
      have ht : t ≤ y^2 + x^2 - 2*0.544639*y*x := by linarith only [hsmall]
      have hu := he.le.trans (mix_short hl hb ha ht)
      linarith only [hu, hs, ho]
    · exact aux_wide hw (by linarith only [hys, sec_sq_lower ha])
  · exact aux_wide (hc.resolve_left h.not_ge) (add_le_add hxs (sec_sq_lower hb))

end WC

#print axioms WC.joint_nn
#print axioms WC.joint_le
#print axioms WC.joint_mem
#print axioms WC.joint_mixed
#print axioms WC.joint_far
#print axioms WC.joint_zero
#print axioms WC.joint_half
#print axioms WC.joint_sixth
#print axioms WC.joint_max
#print axioms WC.far_nn
#print axioms WC.short_sum_nn
#print axioms WC.pen_nn
#print axioms WC.joint_ordinary
