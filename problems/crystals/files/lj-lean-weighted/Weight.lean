import Basic

/-! Scalar probability bounds for the weighted-centre estimate, §§3 and 5.
All arguments of the weight functions are squared distances. -/

open LJ LJ.Shell Finset
open scoped RealInnerProductSpace
noncomputable section
namespace WC

private lemma sq_limits {l : Layer} (hl : Good l) :
    l.A < l.M ∧ l.M < l.Z := by
  have ha : 0 < l.a := by linarith [hl.ha]
  exact ⟨pow_lt_pow_left₀ hl.ham ha.le (by decide : 2 ≠ 0),
    pow_lt_pow_left₀ hl.hmb (ha.trans hl.ham).le (by decide : 2 ≠ 0)⟩

private lemma pri_limits {l : Layer} (hl : Good l) {x : ℝ} (hx : l.pri x) :
    l.A ≤ x^2 ∧ x^2 ≤ l.Z := by
  have ha : 0 ≤ l.a := by linarith [hl.ha]
  exact ⟨pow_le_pow_left₀ ha hx.1 2, pow_le_pow_left₀ (ha.trans hx.1) hx.2 2⟩

private lemma quad_mem {d w : ℝ} (hp : 0 < w) (hd : 0 < d) (hw : d < w) :
    0 ≤ 1 - (d/w)^2 ∧ 1 - (d/w)^2 ≤ 1 := by
  have h : d/w ≤ 1 := (div_le_one hp).2 hw.le
  exact ⟨sub_nonneg.mpr (by simpa using pow_le_pow_left₀ (div_pos hd hp).le h 2),
    sub_le_self _ (sq_nonneg _)⟩

theorem up_mem {m z : ℝ} (hmz : m < z) (t : ℝ) : 0 ≤ up m z t ∧ up m z t ≤ 1 := by
  unfold up
  split_ifs with h k
  · norm_num
  · norm_num
  · exact quad_mem (sub_pos.mpr hmz) (sub_pos.mpr (lt_of_not_ge h)) (sub_lt_sub_right (lt_of_not_ge k) _)

theorem dn_mem {a m : ℝ} (ham : a < m) (t : ℝ) : 0 ≤ dn a m t ∧ dn a m t ≤ 1 := by
  unfold dn
  split_ifs with h k
  · norm_num
  · norm_num
  · exact quad_mem (sub_pos.mpr ham) (sub_pos.mpr (lt_of_not_ge h)) (sub_lt_sub_left (lt_of_not_ge k) _)

theorem prob_mem {l : Layer} (hl : Good l) (t : ℝ) : 0 ≤ l.prob t ∧ l.prob t ≤ 1 := by
  obtain ⟨ham, hmz⟩ := sq_limits hl
  unfold Layer.prob
  split
  · exact dn_mem ham t
  · exact up_mem hmz t

theorem prob_zero {l : Layer} (hl : Good l) {x : ℝ} (hx : 0 ≤ x) (h : ¬ l.pri x) :
    l.prob (x^2) = 0 := by
  obtain ⟨ham, hmz⟩ := sq_limits hl
  by_cases hax : l.a ≤ x
  · have hbx : l.b < x := lt_of_not_ge fun hxb => h ⟨hax, hxb⟩
    have hb : 0 ≤ l.b := by linarith [hl.ha, hl.ham, hl.hmb]
    have hxz : l.Z ≤ x^2 := pow_le_pow_left₀ hb hbx.le 2
    rw [Layer.prob, ite_eq_right (hmz.trans_le hxz).not_ge, up,
      ite_eq_right (hmz.trans_le hxz).not_ge, ite_eq_left hxz]
  · have hxa : x^2 ≤ l.A := pow_le_pow_left₀ hx (le_of_not_ge hax) 2
    rw [Layer.prob, ite_eq_left (hxa.trans ham.le), dn,
      ite_eq_right (hxa.trans_lt ham).not_ge, ite_eq_left hxa]

/- The two quadratic pieces include their outer endpoints. -/
private lemma up_quad {m z t : ℝ} (hmz : m < z) (h : m ≤ t) (k : t ≤ z) :
    up m z t = 1 - (1/(z-m)^2)*(t-m)^2 := by
  rcases h.eq_or_lt with rfl | h'
  · simp [up]
  rcases k.eq_or_lt with rfl | k'
  · have hn := (sub_pos.mpr hmz).ne'
    rw [up, ite_eq_right h'.not_ge, ite_eq_left le_rfl, one_div, inv_mul_cancel₀ (pow_ne_zero 2 hn),
      sub_self]
  rw [up, ite_eq_right h'.not_ge, ite_eq_right k'.not_ge, div_pow]
  ring

private lemma dn_quad {a m t : ℝ} (ham : a < m) (h : a ≤ t) (k : t ≤ m) :
    dn a m t = 1 - (1/(m-a)^2)*(m-t)^2 := by
  rcases k.eq_or_lt with rfl | k'
  · simp [dn]
  rcases h.eq_or_lt with rfl | h'
  · have hn := (sub_pos.mpr ham).ne'
    rw [dn, ite_eq_right k'.not_ge, ite_eq_left le_rfl, one_div, inv_mul_cancel₀ (pow_ne_zero 2 hn),
      sub_self]
  rw [dn, ite_eq_right k'.not_ge, ite_eq_right h'.not_ge, div_pow]
  ring

/- Distances d are measured from the peak, with sign chosen to face
the relevant flank. The curvature e works on both flanks, c on d ≥ 0. -/
private def flank (e c d p : ℝ) : Prop :=
  p ≤ 1 - e*d^2 ∧ (0 ≤ d → p ≤ 1 - c*d^2)

private def eta (l : Layer) := 1 / (max (l.M - l.A) (l.Z - l.M))^2

private lemma eta_bounds {l : Layer} (hl : Good l) :
    0 ≤ eta l ∧ eta l ≤ 1 / (l.M - l.A)^2 ∧ eta l ≤ 1 / (l.Z - l.M)^2 := by
  obtain ⟨ha, hz⟩ := sq_limits hl
  have hu := sub_pos.mpr ha
  have hv := sub_pos.mpr hz
  unfold eta
  exact ⟨by positivity,
    one_div_le_one_div_of_le (by positivity) (pow_le_pow_left₀ hu.le (le_max_left _ _) 2),
    one_div_le_one_div_of_le (by positivity) (pow_le_pow_left₀ hv.le (le_max_right _ _) 2)⟩

private lemma prob_flanks {l : Layer} (hl : Good l) {x : ℝ} (hx : l.pri x) :
    flank (eta l) (1 / (l.Z-l.M)^2) (x^2-l.M) (l.prob (x^2)) ∧
    flank (eta l) (1 / (l.M-l.A)^2) (l.M-x^2) (l.prob (x^2)) := by
  obtain ⟨ha, hz⟩ := sq_limits hl
  obtain ⟨hax, hxz⟩ := pri_limits hl hx
  obtain ⟨_, hu, hv⟩ := eta_bounds hl
  rcases lt_trichotomy (x^2) l.M with h | h | h
  · rw [Layer.prob, ite_eq_left h.le, dn_quad ha hax h.le]
    have he := sub_le_sub_left (mul_le_mul_of_nonneg_right hu (sq_nonneg (l.M-x^2))) (1 : ℝ)
    exact ⟨⟨by rwa [sub_sq_comm (x^2) l.M], fun h' => False.elim (h.not_ge (sub_nonneg.mp h'))⟩,
      ⟨he, fun _ => le_rfl⟩⟩
  · simp [h, flank, Layer.prob, dn]
  · rw [Layer.prob, ite_eq_right h.not_ge, up_quad hz h.le hxz]
    have he := sub_le_sub_left (mul_le_mul_of_nonneg_right hv (sq_nonneg (x^2-l.M))) (1 : ℝ)
    exact ⟨⟨he, fun _ => le_rfl⟩,
      ⟨by rwa [sub_sq_comm l.M (x^2)], fun h' => False.elim (h.not_ge (sub_nonneg.mp h'))⟩⟩

/-- The tangent at r has a quadratic remainder even across the peak. -/
private lemma support_quad {e c d p r : ℝ} (h : flank e c d p)
    (he : e ≤ c) (hr : 0 ≤ r) :
    p ≤ 1 - c*r^2 - 2*c*r*(d-r) - e*(d-r)^2 := by
  rcases le_total 0 d with hd | hd
  · linarith only [h.2 hd, mul_nonneg (sub_nonneg.mpr he) (sq_nonneg (d-r))]
  · have hrd : 0 ≤ r - 2*d := by linarith
    linarith only [h.1, mul_nonneg (sub_nonneg.mpr he) (mul_nonneg hr hrd)]

private lemma average_sq {p q b : ℝ} (hp : 0 ≤ p) (hq : 0 ≤ q)
    (h : (p+q)/2 ≤ b) : p*q ≤ b^2 := by
  refine le_trans ?_ (pow_le_pow_left₀ (by positivity) h 2)
  linarith only [sq_nonneg (p-q)]

/-- Enough of the quadratic remainder survives averaging to move the evaluation
point r past the mean by at most w * e * ((u-v)/2)^2 / 2. -/
private lemma shifted_mean {e w u v p q r : ℝ} (hw : 0 < w) (he : 0 ≤ e)
    (hc : e ≤ 1/w^2) (hp : flank e (1/w^2) u p) (hq : flank e (1/w^2) v q)
    (hr : 0 ≤ r) (hrw : r ≤ w)
    (h : 2*r - (u+v) ≤ w * (e * ((u-v)/2)^2)) :
    (p+q)/2 ≤ 1 - (1/w^2)*r^2 := by
  have hlin : (1/w^2)*r*(2*r-(u+v)) ≤ e * ((u-v)/2)^2 := by
    calc
      _ ≤ (1/w^2)*r*(w*(e*((u-v)/2)^2)) :=
        mul_le_mul_of_nonneg_left h (by positivity)
      _ ≤ (1/w^2)*w*(w*(e*((u-v)/2)^2)) :=
        mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hrw (by positivity)) (by positivity)
      _ = _ := by field_simp
  linarith only [support_quad hp hc hr, support_quad hq hc hr, hlin,
    mul_nonneg he (sq_nonneg ((u+v)/2-r))]

private lemma up_mean {l : Layer} (hl : Good l) {x y T : ℝ}
    (hx : l.pri x) (hy : l.pri y)
    (h : 2*T - (x^2+y^2) ≤ (l.Z-l.M) * (eta l * ((x^2-y^2)/2)^2)) :
    (l.prob (x^2) + l.prob (y^2))/2 ≤ up l.M l.Z T := by
  have hz := (sq_limits hl).2
  by_cases ht : T ≤ l.M
  · rw [up, ite_eq_left ht]
    linarith only [(prob_mem hl (x^2)).2, (prob_mem hl (y^2)).2]
  let S := min T l.Z
  have hm : l.M ≤ S := le_min (le_of_not_ge ht) hz.le
  have hs : S ≤ l.Z := min_le_right _ _
  have hu : up l.M l.Z T = up l.M l.Z S := by
    rcases le_total T l.Z with k | k
    · rw [show S = T from min_eq_left k]
    rw [show S = l.Z from min_eq_right k, up, ite_eq_right ht, ite_eq_left k, up,
      ite_eq_right hz.not_ge, ite_eq_left le_rfl]
  rw [hu, up_quad hz hm hs]
  apply shifted_mean (sub_pos.mpr hz) (eta_bounds hl).1 (eta_bounds hl).2.2
    (prob_flanks hl hx).1 (prob_flanks hl hy).1 (sub_nonneg.mpr hm) (sub_le_sub_right hs _)
  linarith only [h, show S ≤ T from min_le_left _ _]

private lemma up_product {l : Layer} (hl : Good l) {x y T : ℝ}
    (hx : l.pri x) (hy : l.pri y) (h : 2*T ≤ x^2+y^2) :
    l.prob (x^2) * l.prob (y^2) ≤ up l.M l.Z T ^ 2 := by
  apply average_sq (prob_mem hl _).1 (prob_mem hl _).1
  exact up_mean hl hx hy ((sub_nonpos.mpr h).trans
    (mul_nonneg (sub_nonneg.mpr (sq_limits hl).2.le)
      (mul_nonneg (eta_bounds hl).1 (sq_nonneg _))))

theorem pri_far {l : Layer} (hl : Good l) {x y t : ℝ} (hx : l.pri x) (hy : l.pri y)
    (ht : 2*t ≤ 2.209058*(x^2 + y^2)) : l.prob (x^2) * l.prob (y^2) ≤ l.far t := by
  unfold Layer.far
  apply up_product hl hx hy
  rw [← mul_div_assoc, div_le_iff₀ (by norm_num : (0:ℝ) < 2.209058), mul_comm (x^2+y^2)]
  exact ht

theorem pri_tail {l : Layer} (hl : Good l) {x y : ℝ} (hx : l.pri x) (hy : l.pri y)
    (ht : 2*0.987^2 ≤ x^2 + y^2) : l.prob (x^2) * l.prob (y^2) ≤ (1:ℝ)/2 := by
  refine (up_product hl hx hy ht).trans ?_
  have hm : l.M < 0.987^2 :=
    pow_lt_pow_left₀ hl.hm (by linarith [hl.ha, hl.ham]) (by decide : 2 ≠ 0)
  have hu : up l.M l.Z (0.987^2) ≤ 1 - 0.55^2 := by
    rw [up, ite_eq_right hm.not_ge]
    split
    · norm_num
    · exact sub_le_sub_left (pow_le_pow_left₀ (by norm_num) hl.htail 2) _
  exact (pow_le_pow_left₀ (up_mem (sq_limits hl).2 _).1 hu 2).trans (by norm_num)

theorem pri_ordinary {l : Layer} (hl : Good l) {x y t : ℝ} (hx : l.pri x) (hy : l.pri y)
    (ht : 1.092018*(x^2 + y^2) ≤ 2*t) : l.prob (x^2) * l.prob (y^2) ≤ l.ordinary t := by
  unfold Layer.ordinary
  apply average_sq (prob_mem hl _).1 (prob_mem hl _).1
  let T := t / 1.092018
  have hv : x^2+y^2 ≤ 2*T := by
    unfold T
    rw [← mul_div_assoc, le_div_iff₀ (by norm_num : (0:ℝ) < 1.092018), mul_comm (x^2+y^2)]
    exact ht
  by_cases hm : l.M ≤ T
  · rw [dn, ite_eq_left hm]
    linarith only [(prob_mem hl (x^2)).2, (prob_mem hl (y^2)).2]
  have ha : l.A ≤ T := by linarith only [hv, (pri_limits hl hx).1, (pri_limits hl hy).1]
  have ha' := (sq_limits hl).1
  rw [dn_quad ha' ha (le_of_not_ge hm)]
  apply shifted_mean (sub_pos.mpr ha') (eta_bounds hl).1 (eta_bounds hl).2.1
    (prob_flanks hl hx).2 (prob_flanks hl hy).2 (sub_nonneg.mpr (le_of_not_ge hm))
    (sub_le_sub_left ha _)
  refine le_trans ?_ (mul_nonneg (sub_pos.mpr ha').le (mul_nonneg (eta_bounds hl).1 (sq_nonneg _)))
  linarith only [hv]

/- For short edges the argument t/J may exceed the mean. Use
d² = ((x+y)/2)² (x-y)² ≥ A (x-y)² to absorb the excess. -/
private lemma asym_coeff {l : Layer} (hl : Good l) :
    2*0.544639/0.910722 ≤ (l.Z-l.M) * eta l * l.A := by
  have hw : 0 < max (l.M-l.A) (l.Z-l.M) :=
    (sub_pos.mpr (sq_limits hl).2).trans_le (le_max_right _ _)
  unfold eta
  rw [← mul_div_assoc, div_mul_eq_mul_div, le_div_iff₀ (pow_pos hw 2)]
  linarith only [hl.hasym]

theorem pri_short {l : Layer} (hl : Good l) {x y t : ℝ} (hx : l.pri x) (hy : l.pri y)
    (ht : t ≤ x^2 + y^2 - 2*0.544639*x*y) : l.prob (x^2) * l.prob (y^2) ≤ l.short t := by
  unfold Layer.short
  apply average_sq (prob_mem hl _).1 (prob_mem hl _).1
  apply up_mean hl hx hy
  have hxy : l.a ≤ (x+y)/2 := by linarith only [hx.1, hy.1]
  have hd : l.A * (x-y)^2 ≤ ((x^2-y^2)/2)^2 := by
    have h := pow_le_pow_left₀ (by linarith [hl.ha] : 0 ≤ l.a) hxy 2
    unfold Layer.A
    linarith only [mul_le_mul_of_nonneg_right h (sq_nonneg (x-y))]
  have hv := sub_pos.mpr (sq_limits hl).2
  calc
    _ ≤ 2*0.544639/0.910722 * (x-y)^2 := by
      have hj : (0:ℝ) < 0.910722 := by norm_num
      rw [← mul_div_assoc, div_mul_eq_mul_div, sub_le_iff_le_add, div_le_iff₀ hj,
        add_mul, div_mul_cancel₀ _ hj.ne']
      linarith only [ht]
    _ ≤ (l.Z-l.M) * eta l * l.A * (x-y)^2 :=
      mul_le_mul_of_nonneg_right (asym_coeff hl) (sq_nonneg _)
    _ = (l.Z-l.M) * eta l * (l.A * (x-y)^2) := by ring
    _ ≤ (l.Z-l.M) * eta l * ((x^2-y^2)/2)^2 :=
      mul_le_mul_of_nonneg_left hd (mul_nonneg hv.le (eta_bounds hl).1)
    _ = _ := by ring

/-- On [m,b], the gap below the secant in X = z² is k (z-m) (b-z). -/
private lemma mix_secant {l : Layer} (hl : Good l) {z : ℝ} (hm : l.m ≤ z) (hb : z ≤ l.b) :
    z^2 + l.y^2 - 2*0.544639*z*l.y ≤ l.o + l.s*z^2 := by
  have hmb : 0 < l.m + l.b := by linarith only [hl.ha, hl.ham, hl.hmb]
  have hk : 0 ≤ l.k := div_nonneg (by linarith only [hl.hy]) hmb.le
  have he : l.k * (l.m+l.b) = 2*0.544639*l.y := div_mul_cancel₀ _ hmb.ne'
  unfold Layer.o Layer.s
  linarith only [mul_nonneg hk (mul_nonneg (sub_nonneg.mpr hm) (sub_nonneg.mpr hb)),
    congrArg (fun r : ℝ => r*z) he]

theorem mix_short {l : Layer} (hl : Good l) {x y t : ℝ} (hx : l.pri x) (hy : l.sec y)
    (ht : t ≤ x^2 + y^2 - 2*0.544639*x*y) : l.prob (x^2)/6 ≤ l.mixed t := by
  let z := max x l.m
  have hxz : x ≤ z := le_max_left _ _
  have hmz : l.m ≤ z := le_max_right _ _
  have hzb : z ≤ l.b := max_le hx.2 hl.hmb.le
  have hy' : 0 ≤ l.y + y - 2*0.544639*x := by
    linarith only [hy.1, hl.hy, hx.2, hl.hb]
  have hz' : 0 ≤ z + x - 2*0.544639*l.y := by
    linarith only [hxz, hx.1, hl.ha, hl.hy']
  have hub : (t-l.o)/l.s ≤ z^2 := by
    apply (div_le_iff₀ hl.hs).2
    linarith only [ht, mul_nonneg (sub_nonneg.mpr hy.2.le) hy',
      mul_nonneg (sub_nonneg.mpr hxz) hz', mix_secant hl hmz hzb]
  unfold Layer.mixed
  apply div_le_div_of_nonneg_right _ (by norm_num : (0:ℝ) ≤ 6)
  rcases le_total x l.m with h | h
  · rw [show z = l.m from max_eq_right h] at hub
    rw [up, ite_eq_left (show (t-l.o)/l.s ≤ l.M from hub)]
    exact (prob_mem hl _).2
  · rw [show z = x from max_eq_left h] at hub
    have hm := up_mean (T := (t-l.o)/l.s) hl hx hx (by
      rw [sub_self, zero_div, zero_pow (by decide : 2 ≠ 0), mul_zero, mul_zero]
      linarith only [hub])
    linarith only [hm]

end WC
end

#print axioms WC.up_mem
#print axioms WC.dn_mem
#print axioms WC.prob_mem
#print axioms WC.prob_zero
#print axioms WC.pri_short
#print axioms WC.pri_ordinary
#print axioms WC.pri_far
#print axioms WC.pri_tail
#print axioms WC.mix_short

