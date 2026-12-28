import Rows

/-! Exact evaluation of a list of weighted layers on a singleton, an open
interval, or an open ray in the physical variable t. The checker performs
only integer arithmetic. A failed comparison means that the branch cannot
be certified throughout the given domain. -/
namespace WC
open LJ LJ.Shell Finset
open scoped RealInnerProductSpace
namespace QCheck

structure F where
  n : ℤ
  d : ℤ

noncomputable def F.val (u : F) : ℝ := (u.n : ℝ) / u.d

def F.Ok (u : F) (x : ℝ) : Prop := 0 < u.d ∧ u.val = x

def F.mul (u v : F) : F := ⟨u.n * v.n, u.d * v.d⟩
def F.add (u v : F) : F := ⟨u.n * v.d + v.n * u.d, u.d * v.d⟩
def F.sub (u v : F) : F := ⟨u.n * v.d - v.n * u.d, u.d * v.d⟩
def F.sq (u : F) : F := u.mul u

variable {u v : F} {x y t : ℝ}

theorem F.Ok.mul (hu : u.Ok x) (hv : v.Ok y) : (u.mul v).Ok (x*y) := by
  refine ⟨mul_pos hu.1 hv.1, ?_⟩
  rw [← hu.2, ← hv.2]
  simp [F.val, F.mul, div_mul_div_comm]

theorem F.Ok.add (hu : u.Ok x) (hv : v.Ok y) : (u.add v).Ok (x+y) := by
  refine ⟨mul_pos hu.1 hv.1, ?_⟩
  rw [← hu.2, ← hv.2]
  have a : (0 : ℝ) < u.d := by exact_mod_cast hu.1
  have b : (0 : ℝ) < v.d := by exact_mod_cast hv.1
  simp only [F.val, F.add, Int.cast_add, Int.cast_mul]
  field_simp

theorem F.Ok.sub (hu : u.Ok x) (hv : v.Ok y) : (u.sub v).Ok (x-y) := by
  refine ⟨mul_pos hu.1 hv.1, ?_⟩
  rw [← hu.2, ← hv.2]
  have a : (0 : ℝ) < u.d := by exact_mod_cast hu.1
  have b : (0 : ℝ) < v.d := by exact_mod_cast hv.1
  simp only [F.val, F.sub, Int.cast_sub, Int.cast_mul]
  field_simp

theorem F.Ok.sq (hu : u.Ok x) : u.sq.Ok (x^2) := by
  rw [pow_two]
  exact hu.mul hu

theorem le_iff (hu : u.Ok x) (hv : v.Ok y) :
    u.n * v.d ≤ v.n * u.d ↔ x ≤ y := by
  rw [← hu.2, ← hv.2, F.val, F.val, div_le_div_iff₀
    (show (0 : ℝ) < u.d by exact_mod_cast hu.1) (show (0 : ℝ) < v.d by exact_mod_cast hv.1)]
  norm_cast

inductive Span where
  | point (l : F)
  | gap (l h : F)
  | ray (l : F)

def Span.Covers (s : Span) (t : ℝ) : Prop :=
  match s with
  | .point l => l.Ok t
  | .gap l h => l.Ok l.val ∧ h.Ok h.val ∧ l.val < t ∧ t < h.val
  | .ray l => l.Ok l.val ∧ l.val < t

abbrev Calc := Option P4

/-- Every constructed denominator is propagated multiplicatively.
A zero denominator forces rejection at the last step. -/
def Models (t : ℝ) (p : Calc) (x : ℝ) : Prop :=
  ∀ q, p = some q → q.d ≠ 0 → q.val t = x

theorem missing (t x : ℝ) : Models t none x := by intro q h; cases h

def pick (s : Span) (u : F) (strict : Bool) (a b : Calc) : Calc :=
  match s with
  | .point l =>
    if strict then (if u.n*l.d ≤ l.n*u.d then b else a)
    else (if l.n*u.d ≤ u.n*l.d then a else b)
  | .gap l h =>
    if h.n*u.d ≤ u.n*h.d then a else if u.n*l.d ≤ l.n*u.d then b else none
  | .ray l => if u.n*l.d ≤ l.n*u.d then b else none

variable {s : Span} {a b : Calc} {z : ℝ}

theorem pick_le (hs : s.Covers t) (hu : u.Ok z)
    (ha : Models t a x) (hb : Models t b y) :
    Models t (pick s u false a b) (if t ≤ z then x else y) := by
  cases s with
  | point l =>
    simp only [pick, Bool.false_eq_true, ite_false, le_iff hs hu]
    split <;> assumption
  | gap l h =>
    obtain ⟨hl, hh, hlt, hth⟩ := hs
    simp only [pick, le_iff hh hu, le_iff hu hl]
    split
    · next he => rw [ite_eq_left (hth.le.trans he)]; exact ha
    · split
      · next he => rw [ite_eq_right (not_le.mpr (he.trans_lt hlt))]; exact hb
      · exact missing _ _
  | ray l =>
    obtain ⟨hl, hlt⟩ := hs
    simp only [pick, le_iff hu hl]
    split
    · next he => rw [ite_eq_right (not_le.mpr (he.trans_lt hlt))]; exact hb
    · exact missing _ _

theorem pick_lt (hs : s.Covers t) (hu : u.Ok z)
    (ha : Models t a x) (hb : Models t b y) :
    Models t (pick s u true a b) (if t < z then x else y) := by
  cases s with
  | point l =>
    simp only [pick, ite_true, le_iff hu hs, ← not_lt (a := t) (b := z), ite_not]
    split <;> assumption
  | gap l h =>
    obtain ⟨hl, hh, hlt, hth⟩ := hs
    simp only [pick, le_iff hh hu, le_iff hu hl]
    split
    · next he => rw [ite_eq_left (hth.trans_le he)]; exact ha
    · split
      · next he => rw [ite_eq_right (not_lt.mpr (he.trans hlt.le))]; exact hb
      · exact missing _ _
  | ray l =>
    obtain ⟨hl, hlt⟩ := hs
    simp only [pick, le_iff hu hl]
    split
    · next he => rw [ite_eq_right (not_lt.mpr (he.trans hlt.le))]; exact hb
    · exact missing _ _

theorem pick_ge (hs : s.Covers t) (hu : u.Ok z)
    (ha : Models t a x) (hb : Models t b y) :
    Models t (pick s u true b a) (if z ≤ t then x else y) := by
  simp only [← not_lt (a := t) (b := z), ite_not]
  exact pick_lt hs hu hb ha

def num (n d : ℤ) : Calc := some ⟨n, 0, 0, 0, 0, d⟩

def plus (p q : Calc) : Calc :=
  match p, q with
  | some a, some b =>
    some ⟨a.n0*b.d + b.n0*a.d, a.n1*b.d + b.n1*a.d, a.n2*b.d + b.n2*a.d,
          a.n3*b.d + b.n3*a.d, a.n4*b.d + b.n4*a.d, a.d*b.d⟩
  | _, _ => none

def times (n d : ℤ) (p : Calc) : Calc :=
  match p with
  | some a => some ⟨n*a.n0, n*a.n1, n*a.n2, n*a.n3, n*a.n4, d*a.d⟩
  | none => none

theorem num_ok (n d : ℤ) (t : ℝ) : Models t (num n d) ((n : ℝ)/d) := by
  intro q he _
  cases he
  simp [P4.val]

theorem zero_ok (t : ℝ) : Models t (num 0 1) 0 := by simpa using num_ok 0 1 t
theorem one_ok (t : ℝ) : Models t (num 1 1) 1 := by simpa using num_ok 1 1 t

theorem Models.plus (ha : Models t a x) (hb : Models t b y) :
    Models t (plus a b) (x+y) := by
  cases a with
  | none => exact missing _ _
  | some p =>
    cases b with
    | none => exact missing _ _
    | some q =>
      intro r he
      cases he
      intro hd
      change p.d*q.d ≠ 0 at hd
      obtain ⟨hp,hq⟩ := mul_ne_zero_iff.mp hd
      rw [← ha p rfl hp, ← hb q rfl hq]
      have hp' : (p.d : ℝ) ≠ 0 := by exact_mod_cast hp
      have hq' : (q.d : ℝ) ≠ 0 := by exact_mod_cast hq
      simp only [P4.val, Int.cast_mul, Int.cast_add]
      field_simp
      ring

theorem Models.times (n d : ℤ) (ha : Models t a x) :
    Models t (times n d a) ((n : ℝ)/d*x) := by
  cases a with
  | none => exact missing _ _
  | some p =>
    intro r he
    cases he
    intro hd
    change d*p.d ≠ 0 at hd
    obtain ⟨_,hp⟩ := mul_ne_zero_iff.mp hd
    rw [← ha p rfl hp]
    simp only [P4.val, Int.cast_mul, div_mul_div_comm]
    ring

theorem Models.minus (ha : Models t a x) (hb : Models t b y) :
    Models t (QCheck.plus a (QCheck.times (-1) 1 b)) (x-y) := by
  simpa [sub_eq_add_neg] using ha.plus (hb.times (-1) 1)

/-- Square only a known quadratic. All five coefficients are retained. -/
def quad (sqrd : Bool) (a b c d : ℤ) : Calc :=
  if sqrd then some ⟨a*a, 2*a*b, b*b+2*a*c, 2*b*c, c*c, d*d⟩
  else some ⟨a, b, c, 0, 0, d⟩

noncomputable def power (sqrd : Bool) (x : ℝ) : ℝ := if sqrd then x^2 else x

theorem quad_ok (sqrd : Bool) (a b c d : ℤ) (t : ℝ) :
    Models t (quad sqrd a b c d)
      (power sqrd (((a : ℝ) + b*t + c*t^2)/d)) := by
  cases sqrd <;> intro q he <;> cases he <;> intro _
  · simp [power, P4.val]
  · simp only [power, ite_true, P4.val, Int.cast_add, Int.cast_mul, Int.cast_ofNat, div_pow]
    ring

def ramp (sqrd : Bool) (u v : F) : Calc :=
  let a := -u.n*v.d
  let b := u.d*v.d
  let d := v.n*u.d - u.n*v.d
  if d = 0 then none else quad sqrd (d*d - a*a) (-2*a*b) (-(b*b)) (d*d)

theorem curve_eq (a b d : ℤ) (hd : d ≠ 0) (t : ℝ) :
    (((↑(d*d-a*a : ℤ) : ℝ) + ↑(-2*a*b : ℤ)*t + ↑(-(b*b) : ℤ)*t^2) /
      ↑(d*d : ℤ)) = 1 - (((a : ℝ) + b*t)/d)^2 := by
  have hd' : (d : ℝ) ≠ 0 := by exact_mod_cast hd
  push_cast
  field_simp
  ring

theorem line_eq (hu : u.Ok x) (hv : v.Ok y) (t : ℝ) :
    ((↑(-u.n*v.d : ℤ) : ℝ) + ↑(u.d*v.d : ℤ)*t) / ↑(v.n*u.d - u.n*v.d : ℤ)
      = (t-x)/(y-x) := by
  have a : (0 : ℝ) < u.d := by exact_mod_cast hu.1
  have b : (0 : ℝ) < v.d := by exact_mod_cast hv.1
  rw [← hu.2, ← hv.2, F.val, F.val]
  push_cast
  rw [← mul_div_mul_right (t - (u.n : ℝ)/u.d)
    ((v.n : ℝ)/v.d - (u.n : ℝ)/u.d) (mul_pos a b).ne']
  congr 1 <;> field_simp
  ring

theorem ramp_ok (hu : u.Ok x) (hv : v.Ok y) (sqrd : Bool) (t : ℝ) :
    Models t (ramp sqrd u v) (power sqrd (1 - ((t-x)/(y-x))^2)) := by
  unfold ramp
  dsimp only
  split
  · exact missing _ _
  next hd =>
    rw [← line_eq hu hv t, ← curve_eq _ _ _ hd]
    exact quad_ok _ _ _ _ _ _

def rise (s : Span) (sqrd : Bool) (u v : F) : Calc :=
  pick s u true (pick s v false (num 0 1) (ramp sqrd u v)) (num 1 1)

def fall (s : Span) (sqrd : Bool) (u v : F) : Calc :=
  pick s u false (num 1 1) (pick s v true (ramp sqrd u v) (num 0 1))

theorem fall_ok (hs : s.Covers t) (hu : u.Ok x) (hv : v.Ok y) (sqrd : Bool) :
    Models t (fall s sqrd u v) (power sqrd (up x y t)) := by
  have h := pick_le hs hu (one_ok t)
    (pick_ge hs hv (zero_ok t) (ramp_ok hu hv sqrd t))
  unfold fall up
  split <;> rename_i h₁
  · simpa [h₁, power] using h
  · split <;> rename_i h₂ <;> simpa [h₁, h₂, power] using h

theorem rise_ok (hs : s.Covers t) (hu : u.Ok x) (hv : v.Ok y) (sqrd : Bool) :
    Models t (rise s sqrd u v) (power sqrd (dn y x t)) := by
  have h := pick_ge hs hu (one_ok t)
    (pick_le hs hv (zero_ok t) (ramp_ok hu hv sqrd t))
  have he : (x-t)/(x-y) = (t-x)/(y-x) := by
    rw [← neg_sub t x, ← neg_sub y x, neg_div_neg_eq]
  unfold rise dn
  rw [he]
  split <;> rename_i h₁
  · simpa [h₁, power] using h
  · split <;> rename_i h₂ <;> simpa [h₁, h₂, power] using h

theorem up_affine (m z t o c : ℝ) (hc : 0 < c) :
    up m z ((t-o)/c) = up (o+c*m) (o+c*z) t := by
  have h₁ : (t-o)/c ≤ m ↔ t ≤ o+c*m := by
    rw [div_le_iff₀ hc, mul_comm m, sub_le_iff_le_add, add_comm (c*m)]
  have h₂ : z ≤ (t-o)/c ↔ o+c*z ≤ t := by
    rw [le_div_iff₀ hc, mul_comm z, le_sub_iff_add_le, add_comm (c*z)]
  have h₃ : ((t-o)/c-m)/(z-m) = (t-(o+c*m))/(o+c*z-(o+c*m)) := by
    rw [← mul_div_mul_left _ _ hc.ne']
    congr 1 <;> field_simp <;> ring
  simp only [up, h₁, h₂, h₃]

theorem dn_scale (a m t c : ℝ) (hc : 0 < c) :
    dn a m (t/c) = dn (c*a) (c*m) t := by
  have he : (m-t/c)/(m-a) = (c*m-t)/(c*m-c*a) := by
    rw [← mul_div_mul_left _ _ hc.ne']
    congr 1 <;> field_simp
  simp only [dn, le_div_iff₀ hc, div_le_iff₀ hc, he, mul_comm m c, mul_comm a c]

theorem up_scale (m z t c : ℝ) (hc : 0 < c) :
    up m z (t/c) = up (c*m) (c*z) t := by
  simpa using up_affine m z t 0 c hc

def rad (n : ℤ) : F := ⟨n, 10000⟩
def J : F := ⟨910722, 1000000⟩
def K : F := ⟨1092018, 1000000⟩
def H : F := ⟨2209058, 1000000⟩

theorem rad_ok (n : ℤ) : (rad n).Ok ((n : ℝ) / 10000) := by
  norm_num [F.Ok, F.val, rad]

theorem J_ok : J.Ok 0.910722 := by norm_num [F.Ok, F.val, J]
theorem K_ok : K.Ok 1.092018 := by norm_num [F.Ok, F.val, K]
theorem H_ok : H.Ok 2.209058 := by norm_num [F.Ok, F.val, H]

variable (r : LayerData)

def A := (rad r.a).sq
def M := (rad r.m).sq
def Z := (rad r.b).sq
def Y := (rad r.y).sq
def ratio : F := ⟨1089278*r.y, 1000000*(r.m+r.b)⟩
def slope := F.sub ⟨1, 1⟩ (ratio r)
def offset := (Y r).sub (((ratio r).mul (rad r.m)).mul (rad r.b))

theorem A_ok : (A r).Ok r.layer.A := (rad_ok r.a).sq
theorem M_ok : (M r).Ok r.layer.M := (rad_ok r.m).sq
theorem Z_ok : (Z r).Ok r.layer.Z := (rad_ok r.b).sq
theorem Y_ok : (Y r).Ok (r.layer.y^2) := (rad_ok r.y).sq

theorem ratio_ok (h : 0 < r.m + r.b) : (ratio r).Ok r.layer.k := by
  refine ⟨mul_pos (by decide : (0 : ℤ) < 1000000) h, ?_⟩
  have hp : (0 : ℝ) < (r.m : ℝ) + r.b := by exact_mod_cast h
  norm_num [F.val, ratio, Layer.k, LayerData.layer, ← add_div]
  field_simp
  ring

theorem slope_ok (h : 0 < r.m + r.b) : (slope r).Ok r.layer.s :=
  F.Ok.sub (show F.Ok ⟨1,1⟩ 1 by norm_num [F.Ok, F.val]) (ratio_ok r h)

theorem offset_ok (h : 0 < r.m + r.b) : (offset r).Ok r.layer.o :=
  (Y_ok r).sub (((ratio_ok r h).mul (rad_ok r.m)).mul (rad_ok r.b))

def probPoly (s : Span) : Calc :=
  pick s (M r) false (rise s false (M r) (A r)) (fall s false (M r) (Z r))

theorem prob_ok (hs : s.Covers t) :
    Models t (probPoly r s) (r.layer.prob t) :=
  pick_le hs (M_ok r) (rise_ok hs (M_ok r) (A_ok r) false)
    (fall_ok hs (M_ok r) (Z_ok r) false)

def shortPoly (s : Span) : Calc := fall s true (J.mul (M r)) (J.mul (Z r))
def ordinaryPoly (s : Span) : Calc := rise s true (K.mul (M r)) (K.mul (A r))
def farPoly (s : Span) : Calc := fall s true (H.mul (M r)) (H.mul (Z r))

theorem short_ok (hs : s.Covers t) :
    Models t (shortPoly r s) (r.layer.short t) := by
  rw [Layer.short, up_scale _ _ _ 0.910722 (by norm_num)]
  exact fall_ok hs (J_ok.mul (M_ok r)) (J_ok.mul (Z_ok r)) true

theorem ordinary_ok (hs : s.Covers t) :
    Models t (ordinaryPoly r s) (r.layer.ordinary t) := by
  rw [Layer.ordinary, dn_scale _ _ _ 1.092018 (by norm_num)]
  exact rise_ok hs (K_ok.mul (M_ok r)) (K_ok.mul (A_ok r)) true

theorem far_ok (hs : s.Covers t) :
    Models t (farPoly r s) (r.layer.far t) := by
  rw [Layer.far, up_scale _ _ _ 2.209058 (by norm_num)]
  exact fall_ok hs (H_ok.mul (M_ok r)) (H_ok.mul (Z_ok r)) true

def mixedPoly (s : Span) : Calc :=
  if 0 < r.m + r.b ∧ 0 < (slope r).n then
    times 1 6 (fall s false ((offset r).add ((slope r).mul (M r)))
      ((offset r).add ((slope r).mul (Z r))))
  else none

theorem mixed_ok (hs : s.Covers t) :
    Models t (mixedPoly r s) (r.layer.mixed t) := by
  unfold mixedPoly
  split
  next h =>
    have hv := slope_ok r h.1
    have ho := offset_ok r h.1
    have hp : 0 < r.layer.s := by
      rw [← hv.2, F.val]
      exact div_pos (by exact_mod_cast h.2) (by exact_mod_cast hv.1)
    rw [Layer.mixed, up_affine _ _ _ _ _ hp, div_eq_inv_mul]
    simpa only [Int.cast_one, Int.cast_ofNat, one_div, power, Bool.false_eq_true, ite_false]
      using (fall_ok hs (ho.add (hv.mul (M_ok r))) (ho.add (hv.mul (Z_ok r))) false).times 1 6
  · exact missing _ _

def earlyPoly (s : Span) : Calc :=
  times 5 2 (plus (plus (shortPoly r s) (ordinaryPoly r s)) (mixedPoly r s))

def latePoly (s : Span) : Calc :=
  plus (times 5 6 (farPoly r s)) (num 1 3)

theorem early_ok (hs : s.Covers t) : Models t (earlyPoly r s)
    (5/2 * (r.layer.short t + r.layer.ordinary t + r.layer.mixed t)) := by
  unfold earlyPoly
  simpa only [Int.cast_ofNat] using
    (((short_ok r hs).plus (ordinary_ok r hs)).plus (mixed_ok r hs)).times 5 2

theorem late_ok (hs : s.Covers t) : Models t (latePoly r s)
    (5/6 * r.layer.far t + 1/3) := by
  unfold latePoly
  simpa only [Int.cast_one, Int.cast_ofNat] using
    ((far_ok r hs).times 5 6).plus (num_ok 1 3 t)

def penPoly (s : Span) : Calc :=
  pick s ⟨8281,10000⟩ false (num 37 2) (
  pick s ⟨18225,10000⟩ false (earlyPoly r s) (
  pick s ⟨20164,10000⟩ false (num 2 1) (
  pick s ⟨20736,10000⟩ false (num 3 2) (
  pick s ⟨225,100⟩ false (latePoly r s) (
  pick s (H.mul (Y r)) false (num 1 6) (num 0 1))))))

theorem sixth_ok (t : ℝ) : Models t (num 1 6) (1/6) := by
  simpa only [Int.cast_one, Int.cast_ofNat] using num_ok 1 6 t

theorem two_ok (t : ℝ) : Models t (num 2 1) 2 := by simpa using num_ok 2 1 t

theorem pen_ok (hs : s.Covers t) : Models t (penPoly r s) (r.layer.pen t) := by
  unfold penPoly Layer.pen
  refine pick_le hs ?_ ?_ (pick_le hs ?_ (early_ok r hs)
    (pick_le hs ?_ (two_ok t) (pick_le hs ?_ ?_ (pick_le hs ?_ (late_ok r hs)
    (pick_le hs (H_ok.mul (Y_ok r)) (sixth_ok t) (zero_ok t))))))
  · norm_num [F.Ok, F.val]
  · simpa only [Int.cast_ofNat] using num_ok 37 2 t
  · norm_num [F.Ok, F.val]
  · norm_num [F.Ok, F.val]
  · norm_num [F.Ok, F.val]
  · simpa only [Int.cast_ofNat] using num_ok 3 2 t
  · norm_num [F.Ok, F.val]

def auxPoly (s : Span) : Calc :=
  pick s ⟨1014049,1000000⟩ false (num 0 1) (pick s (Y r) true (num 1 6) (num 0 1))

def midPoly (s : Span) : Calc :=
  pick s ⟨11449,10000⟩ true (num 0 1) (pick s ⟨1890625,1000000⟩ false (num 2 1) (num 0 1))

open scoped Classical in
theorem aux_ok (hs : s.Covers t) : Models t (auxPoly r s) (if aux r.layer t then 1/6 else 0) := by
  unfold auxPoly
  have h := pick_le hs (show F.Ok ⟨1014049,1000000⟩ (1.007^2) by norm_num [F.Ok, F.val])
    (zero_ok t) (pick_lt hs (Y_ok r) (sixth_ok t) (zero_ok t))
  by_cases h₁ : t ≤ 1.007^2
  · simpa [aux, h₁, not_lt.mpr h₁] using h
  · simpa [aux, h₁, lt_of_not_ge h₁] using h

open scoped Classical in
theorem mid_ok (hs : s.Covers t) : Models t (midPoly s) (if mid t then 2 else 0) := by
  unfold midPoly
  have h := pick_ge hs (show F.Ok ⟨11449,10000⟩ (1.07^2) by norm_num [F.Ok, F.val])
    (pick_le hs (show F.Ok ⟨1890625,1000000⟩ (1.375^2) by norm_num [F.Ok, F.val])
      (two_ok t) (zero_ok t)) (zero_ok t)
  by_cases h₁ : 1.07^2 ≤ t <;> simpa [mid, h₁] using h

def rowPoly (s : Span) : Calc :=
  times r.w 1 (plus (plus (plus (probPoly r s) (auxPoly r s))
    (times (-1) 1 (midPoly s))) (times (-1) 1 (penPoly r s)))

theorem row_ok (hs : s.Covers t) : Models t (rowPoly r s) ((r.w : ℝ) * r.layer.g t) := by
  unfold rowPoly Layer.g
  simpa only [Int.cast_one, div_one] using
    ((((prob_ok r hs).plus (aux_ok r hs)).minus (mid_ok hs)).minus (pen_ok r hs)).times r.w 1

def total (s : Span) : List LayerData → Calc
  | [] => num 0 1
  | r :: rs => plus (rowPoly r s) (total s rs)

theorem total_ok (hs : s.Covers t) (rows : List LayerData) :
    Models t (total s rows) (Gsum rows t) := by
  induction rows with
  | nil => simpa [total, Gsum] using zero_ok t
  | cons r rs ih =>
    simpa only [total, Gsum, List.map_cons, List.sum_cons] using (row_ok r hs).plus ih

/-- Compare by cross multiplication, so certificates can use reduced coefficients. -/
def same (q p : P4) : Bool :=
  decide (0 < q.d ∧ 0 < p.d ∧
    q.n0*p.d = p.n0*q.d ∧ q.n1*p.d = p.n1*q.d ∧ q.n2*p.d = p.n2*q.d ∧
    q.n3*p.d = p.n3*q.d ∧ q.n4*p.d = p.n4*q.d)

theorem same_ok {q p : P4} (he : same q p = true) (t : ℝ) :
    p.d ≠ 0 ∧ q.val t = p.val t := by
  obtain ⟨hq,hp,h0,h1,h2,h3,h4⟩ := of_decide_eq_true he
  refine ⟨hp.ne', ?_⟩
  have hq' : (0 : ℝ) < q.d := by exact_mod_cast hq
  have hp' : (0 : ℝ) < p.d := by exact_mod_cast hp
  rw [P4.val, P4.val, div_eq_div_iff hq'.ne' hp'.ne']
  have h0' : (q.n0 : ℝ)*p.d = p.n0*(q.d : ℝ) := by exact_mod_cast h0
  have h1' : (q.n1 : ℝ)*p.d = p.n1*(q.d : ℝ) := by exact_mod_cast h1
  have h2' : (q.n2 : ℝ)*p.d = p.n2*(q.d : ℝ) := by exact_mod_cast h2
  have h3' : (q.n3 : ℝ)*p.d = p.n3*(q.d : ℝ) := by exact_mod_cast h3
  have h4' : (q.n4 : ℝ)*p.d = p.n4*(q.d : ℝ) := by exact_mod_cast h4
  linear_combination h0' + t*h1' + t^2*h2' + t^3*h3' + t^4*h4'

def check (s : Span) (rows : List LayerData) (q : P4) : Bool :=
  match total s rows with
  | some p => same q p
  | none => false

theorem sound {rows : List LayerData} {q : P4} (hs : s.Covers t)
    (h : check s rows q = true) : q.val t = Gsum rows t := by
  unfold check at h
  split at h
  next p he =>
    obtain ⟨hp, hq⟩ := same_ok h t
    exact hq.trans (total_ok hs rows p he hp)
  · contradiction

end QCheck

def quarticCheck (rows : List LayerData) (q : P4) (L C H D : ℤ) : Bool :=
  decide (0 < C ∧ 0 < D) && QCheck.check (.gap ⟨L,C⟩ ⟨H,D⟩) rows q

def quarticTail (rows : List LayerData) (q : P4) (L C : ℤ) : Bool :=
  decide (0 < C) && QCheck.check (.ray ⟨L,C⟩) rows q

def quarticPoint (rows : List LayerData) (q : P4) (L C : ℤ) : Bool :=
  decide (0 < C) && QCheck.check (.point ⟨L,C⟩) rows q

theorem quartic_sound {rows : List LayerData} {q : P4} {L C H D : ℤ}
    (h : quarticCheck rows q L C H D = true) {t : ℝ}
    (hl : (L : ℝ) / C < t) (hh : t < (H : ℝ) / D) :
    q.val t = Gsum rows t := by
  simp only [quarticCheck, Bool.and_eq_true, decide_eq_true_eq] at h
  exact QCheck.sound (s := .gap ⟨L,C⟩ ⟨H,D⟩)
    ⟨⟨h.1.1, rfl⟩, ⟨h.1.2, rfl⟩, hl, hh⟩ h.2

theorem quartic_tail_sound {rows : List LayerData} {q : P4} {L C : ℤ}
    (h : quarticTail rows q L C = true) {t : ℝ} (hl : (L : ℝ) / C < t) :
    q.val t = Gsum rows t := by
  simp only [quarticTail, Bool.and_eq_true, decide_eq_true_eq] at h
  exact QCheck.sound (s := .ray ⟨L,C⟩) ⟨⟨h.1, rfl⟩, hl⟩ h.2

theorem quartic_point_sound {rows : List LayerData} {q : P4} {L C : ℤ}
    (h : quarticPoint rows q L C = true) {t : ℝ} (he : t = (L : ℝ) / C) :
    q.val t = Gsum rows t := by
  simp only [quarticPoint, Bool.and_eq_true, decide_eq_true_eq] at h
  exact QCheck.sound (s := .point ⟨L,C⟩) ⟨h.1, he.symm⟩ h.2

#print axioms quartic_sound
#print axioms quartic_tail_sound
#print axioms quartic_point_sound

end WC
