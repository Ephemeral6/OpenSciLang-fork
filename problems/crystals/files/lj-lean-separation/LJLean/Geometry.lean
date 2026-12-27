import LJLean.TwoPoint
import Mathlib.Algebra.BigOperators.Field
import Mathlib.Tactic
import Mathlib.Analysis.SpecialFunctions.Complex.Arg
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds
import Mathlib.MeasureTheory.Measure.Lebesgue.VolumeOfBalls
import Mathlib.Algebra.BigOperators.Intervals


section
/- Source module LJLean.Energy -/


/-!
# Lower bounds for the energy from a positive definite function and local corrections

This generalises `LJStability/Stability.lean` of H. Pérez-Sánchez (MIT License) from one fixed
certificate to an arbitrary coefficient list, scale `2`, and an additional pair function `G` whose
sum over all ordered pairs is at most `K N`.
-/

open MeasureTheory Set Real
open scoped RealInnerProductSpace

namespace LJ.Lower

/-- Radial weight `k² p(k) e^{-k}` for the coefficient list `p`. -/
noncomputable def W (p : List ℤ) (k : ℝ) : ℝ := ev (0 :: 0 :: p) k * exp (-k)

variable {p : List ℤ}

lemma W_continuous : Continuous (W p) := by
  unfold W; exact (ev_continuous _).mul (by fun_prop)

lemma W_nonneg (hp : ∀ k, 0 ≤ k → 0 ≤ ev p k) {k : ℝ} (hk : 0 ≤ k) : 0 ≤ W p k := by
  have h : ev (0 :: 0 :: p) k = k ^ 2 * ev p k := by simp; ring
  unfold W; rw [h]
  have := hp k hk
  positivity

lemma W_int (m : ℕ) : IntegrableOn (fun k => k ^ m * W p k) (Ioi 0) := by
  refine (int_list (0 :: 0 :: p) m (f := fun _ => 1) continuous_const (by simp)).congr_fun
    (fun k _ => ?_) measurableSet_Ioi
  simp only [W]; ring

noncomputable def H (p : List ℤ) (x : E3) : ℝ := ∫ ξ : E3, W p ‖ξ‖ * cos ⟪x, ξ⟫

lemma W_integrable : Integrable (fun ξ : E3 => W p ‖ξ‖) := by
  rw [integrable_fun_norm_addHaar (volume : Measure E3)]
  simpa using W_int (p := p) 2

lemma H_zero : H p 0 = 4 * π * orig (0 :: 0 :: p) 0 := by
  have h := integral_fun_norm_addHaar (volume : Measure E3) (W p)
  have hb : (volume : Measure E3).real (Metric.ball 0 1) = π * 4 / 3 := by
    simp [Measure.real, EuclideanSpace.volume_ball_fin_three]
    positivity
  have hm := orig_list (0 :: 0 :: p) 0
  simp only [H, inner_zero_left, cos_zero, mul_one]
  rw [h, hb]
  simp only [finrank_euclideanSpace, Fintype.card_fin, smul_eq_mul, nsmul_eq_mul]
  have : ∫ y in Ioi (0:ℝ), y ^ (3 - 1) * W p y = orig (0 :: 0 :: p) 0 := by
    rw [← hm]
    refine integral_congr_ae (Filter.Eventually.of_forall fun k => ?_)
    simp only [W]; ring
  rw [this]; push_cast; ring

/-- `H(x) (1 + |x|²)^m = 4 π T(|x|²)`. -/
lemma H_closed {x : E3} (hx : x ≠ 0) :
    H p x * (1 + ‖x‖ ^ 2) ^ (p.length + 3) = 4 * π * ev (sumG (0 :: 0 :: p) 0) (‖x‖ ^ 2) := by
  have hr : 0 < ‖x‖ := norm_pos_iff.2 hx
  have h := radial_fourier (W p) W_continuous (by simpa using W_int (p := p) 1) (W_int 2) hx
  rw [H, h]
  have hI : ∫ k in Ioi 0, k * sin (‖x‖ * k) * W p k
      = ∫ k in Ioi 0, k ^ (0 + 1) * ev (0 :: 0 :: p) k * exp (-k) * sin (‖x‖ * k) :=
    integral_congr_ae (Filter.Eventually.of_forall fun k => by simp only [W]; ring)
  have hs := sin_list ‖x‖ (0 :: 0 :: p) 0
  rw [← hI] at hs
  have e : 0 + (0 :: 0 :: p).length + 1 = p.length + 3 := by simp
  rw [e] at hs
  rw [mul_assoc, hs]; field_simp

lemma H_integrable (x : E3) : Integrable (fun ξ : E3 => W p ‖ξ‖ * cos ⟪x, ξ⟫) :=
  W_integrable.mul_bdd (c := 1)
    (by fun_prop : Continuous fun ξ : E3 => cos ⟪x, ξ⟫).aestronglyMeasurable
    (Filter.Eventually.of_forall fun _ => by simpa using abs_cos_le_one _)

lemma H_posdef (hp : ∀ k, 0 ≤ k → 0 ≤ ev p k) {N : ℕ} (y : Fin N → E3) :
    0 ≤ ∑ i, ∑ j, H p (y i - y j) := by
  have e : ∑ i, ∑ j, H p (y i - y j)
      = ∫ ξ : E3, W p ‖ξ‖ * ((∑ i, cos ⟪y i, ξ⟫) ^ 2 + (∑ i, sin ⟪y i, ξ⟫) ^ 2) := by
    simp only [H]
    have h1 : ∀ i, ∑ j, ∫ ξ : E3, W p ‖ξ‖ * cos ⟪y i - y j, ξ⟫
        = ∫ ξ : E3, ∑ j, W p ‖ξ‖ * cos ⟪y i - y j, ξ⟫ := fun i =>
      (integral_finsetSum _ fun j _ => H_integrable (y i - y j)).symm
    simp_rw [h1]
    rw [← integral_finsetSum _ fun i _ =>
      integrable_finsetSum _ fun j _ => H_integrable (y i - y j)]
    refine integral_congr_ae (Filter.Eventually.of_forall fun ξ => ?_)
    simp only [inner_sub_left, cos_sub, ← Finset.mul_sum, Finset.sum_add_distrib, sq,
      Finset.sum_mul_sum]
  rw [e]
  exact integral_nonneg fun ξ => mul_nonneg (W_nonneg hp (norm_nonneg _)) (by positivity)

/-- **Energy bound.** `hB` is the pair inequality in the variable `y = (r/2)²`. -/
theorem energy_bound (hp : ∀ k, 0 ≤ k → 0 ≤ ev p k) {den : ℝ} (hden : 0 < den) {G : ℝ → ℝ} {K : ℝ}
    {N : ℕ} (x : Fin N → E3) (hx : Function.Injective x)
    (hB : ∀ r : ℝ, 0 < r → ev (sumG (0 :: 0 :: p) 0) ((r / 2) ^ 2)
      ≤ den * (V r + G r) * (1 + (r / 2) ^ 2) ^ (p.length + 3))
    (hG : ∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)), G (dist (x i) (x j)) ≤ K * N) :
    -((orig (0 :: 0 :: p) 0 : ℝ) / (2 * den) + K / 2) * N
      ≤ ∑ i, ∑ j ∈ Finset.Ioi i, V (dist (x i) (x j)) := by
  set y : Fin N → E3 := fun i => (1 / 2 : ℝ) • x i with hy
  have hpair : ∀ i j, i ≠ j →
      H p (y i - y j) ≤ 4 * π * den * (V (dist (x i) (x j)) + G (dist (x i) (x j))) := by
    intro i j hij
    have hne : y i - y j ≠ 0 := by
      rw [hy, ← smul_sub]
      exact smul_ne_zero (by norm_num) (sub_ne_zero.2 (hx.ne hij))
    have hn : ‖y i - y j‖ = dist (x i) (x j) / 2 := by
      rw [hy, ← smul_sub, norm_smul, dist_eq_norm, Real.norm_of_nonneg (by norm_num)]
      ring
    have h1 := H_closed (p := p) hne
    have h2 := hB (dist (x i) (x j)) (dist_pos.2 (hx.ne hij))
    rw [hn] at h1
    have hP : 0 < (1 + (dist (x i) (x j) / 2) ^ 2) ^ (p.length + 3) := by positivity
    refine le_of_mul_le_mul_right ?_ hP
    rw [h1]
    calc _ ≤ 4 * π * (den * (V (dist (x i) (x j)) + G (dist (x i) (x j)))
          * (1 + (dist (x i) (x j) / 2) ^ 2) ^ (p.length + 3)) := by gcongr
      _ = _ := by ring
  have hdiag : ∑ i, ∑ j, H p (y i - y j)
      = N * H p 0 + ∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)), H p (y i - y j) := by
    have : ∀ i, ∑ j, H p (y i - y j)
        = H p 0 + ∑ j ∈ ({i}ᶜ : Finset (Fin N)), H p (y i - y j) := by
      intro i
      rw [← Finset.sum_add_sum_compl ({i} : Finset (Fin N))]; simp
    simp_rw [this, Finset.sum_add_distrib]; simp
  have hoff : ∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)), H p (y i - y j)
      ≤ ∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)),
        4 * π * den * (V (dist (x i) (x j)) + G (dist (x i) (x j))) :=
    Finset.sum_le_sum fun i _ => Finset.sum_le_sum fun j hj =>
      hpair i j (by simpa [eq_comm] using hj)
  have hsym : ∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)), V (dist (x i) (x j))
      = 2 * ∑ i, ∑ j ∈ Finset.Ioi i, V (dist (x i) (x j)) := by
    have := (Finset.sum_sum_Ioi_add_eq_sum_sum_off_diag
      (fun i j => V (dist (x j) (x i)))).symm
    simp only [Finset.mul_sum]
    first | rw [← this] | rw [this] | skip
    refine Finset.sum_congr rfl fun i _ => ?_
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [dist_comm (x j) (x i)]; ring
  have hpos := H_posdef hp y
  rw [hdiag, H_zero] at hpos
  have hsplit : ∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)),
        4 * π * den * (V (dist (x i) (x j)) + G (dist (x i) (x j)))
      = 4 * π * den * (2 * ∑ i, ∑ j ∈ Finset.Ioi i, V (dist (x i) (x j))
        + ∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)), G (dist (x i) (x j))) := by
    rw [← hsym, ← Finset.sum_add_distrib, Finset.mul_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [← Finset.sum_add_distrib, Finset.mul_sum]
  rw [hsplit] at hoff
  set E := ∑ i, ∑ j ∈ Finset.Ioi i, V (dist (x i) (x j))
  set g := ∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)), G (dist (x i) (x j))
  have h1 : 0 ≤ 4 * π * den * (N * (orig (0 :: 0 :: p) 0 / den) + 2 * E + g) := by
    have e : 4 * π * den * (N * ((orig (0 :: 0 :: p) 0 : ℝ) / den) + 2 * E + g)
        = N * (4 * π * orig (0 :: 0 :: p) 0) + 4 * π * den * (2 * E + g) := by
      field_simp; ring
    rw [e]; linarith
  have h2 := nonneg_of_mul_nonneg_right h1 (by positivity)
  have e : (orig (0 :: 0 :: p) 0 : ℝ) / (2 * den) = orig (0 :: 0 :: p) 0 / den / 2 := by
    field_simp
  rw [e]; linarith

end LJ.Lower

end

section
/- Source module LJLean.Fast -/


/-!
# A fast version of the interval test

`testIv p A C B E` asks whether all coefficients of the homogenised polynomial
`Σ aᵢ (A + B u)ⁱ (C + E u)ⁿ⁻ⁱ` are nonnegative. The value at `u = β`, for `β` larger than twice
the sum of the absolute values of the coefficients, contains all of them as digits in base `β`.
So one integer evaluation and `n` divisions suffice.
-/

namespace LJ.Fast

open LJ

def evZ : List ℤ → ℤ → ℤ
  | [], _ => 0
  | a :: l, x => a + x * evZ l x

def ab : List ℤ → ℤ
  | [] => 0
  | a :: l => |a| + ab l

lemma ab_nonneg (p : List ℤ) : 0 ≤ ab p := by
  induction p with
  | nil => exact le_rfl
  | cons a l ih => exact add_nonneg (abs_nonneg a) ih

lemma evZ_add (p q : List ℤ) (x : ℤ) : evZ (add p q) x = evZ p x + evZ q x := by
  induction p generalizing q with
  | nil => simp [add, evZ]
  | cons a p ih =>
    cases q with
    | nil => simp [add, evZ]
    | cons b q => simp only [add, evZ, ih]; ring

lemma evZ_smul (c : ℤ) (p : List ℤ) (x : ℤ) : evZ (smul c p) x = c * evZ p x := by
  induction p with
  | nil => simp [smul, evZ]
  | cons a p ih => simp only [smul, evZ, ih]; ring

lemma evZ_mul (p q : List ℤ) (x : ℤ) : evZ (mul p q) x = evZ p x * evZ q x := by
  induction p with
  | nil => simp [mul, evZ]
  | cons a p ih => simp only [mul, evZ, evZ_add, evZ_smul, ih]; ring

lemma ab_add (p q : List ℤ) : ab (add p q) ≤ ab p + ab q := by
  induction p generalizing q with
  | nil => simp [add, ab]
  | cons a p ih =>
    cases q with
    | nil => simp [add, ab]
    | cons b q =>
      simp only [add, ab]
      linarith [ih q, abs_add_le a b]

lemma ab_smul (c : ℤ) (p : List ℤ) : ab (smul c p) = |c| * ab p := by
  induction p with
  | nil => simp [smul, ab]
  | cons a p ih => simp only [smul, ab, ih, abs_mul]; ring

lemma ab_mul (p q : List ℤ) : ab (mul p q) ≤ ab p * ab q := by
  induction p with
  | nil => simp [mul, ab]
  | cons a p ih =>
    simp only [mul, ab]
    have h1 := ab_add (smul a q) (0 :: mul p q)
    rw [ab_smul] at h1
    simp only [ab, abs_zero, zero_add] at h1
    linarith

/-- `Σ aᵢ nⁱ dᵐ⁻ⁱ`, where `m` is the length of the list. -/
def hF (n : ℤ) (d : ℕ) : List ℤ → ℤ
  | [] => 0
  | a :: l => Int.add (Int.mul a (Int.ofNat (Nat.pow d (Nat.succ l.length)))) (Int.mul n (hF n d l))

def hA (n : ℤ) (d : ℕ) : List ℤ → ℤ
  | [] => 0
  | a :: l => Int.add (Int.mul (Int.ofNat a.natAbs) (Int.ofNat (Nat.pow d (Nat.succ l.length))))
      (Int.mul n (hA n d l))

lemma hF_cons (n : ℤ) (d : ℕ) (a : ℤ) (l : List ℤ) :
    hF n d (a :: l) = a * (d:ℤ) ^ (l.length + 1) + n * hF n d l := by
  show a * ((d ^ (l.length + 1) : ℕ) : ℤ) + n * hF n d l = _
  push_cast; rfl

lemma hA_cons (n : ℤ) (d : ℕ) (a : ℤ) (l : List ℤ) :
    hA n d (a :: l) = |a| * (d:ℤ) ^ (l.length + 1) + n * hA n d l := by
  show ((a.natAbs : ℕ) : ℤ) * ((d ^ (l.length + 1) : ℕ) : ℤ) + n * hA n d l = _
  push_cast; rfl

lemma hom_ev (num den l : List ℤ) (x n : ℤ) (d : ℕ) (hn : evZ num x = n) (hd : evZ den x = d) :
    evZ (hom num den l).2 x = (d:ℤ) ^ l.length ∧ evZ (hom num den l).1 x = hF n d l := by
  induction l with
  | nil => simp [hom, evZ, hF]
  | cons a l ih =>
    obtain ⟨h1, h2⟩ := ih
    refine ⟨?_, ?_⟩
    · simp only [hom, evZ_mul, h1, hd, List.length_cons]; ring
    · simp only [hom, evZ_add, evZ_smul, evZ_mul, h1, h2, hd, hn, hF_cons]; ring

lemma hom_ab (num den l : List ℤ) (n : ℤ) (d : ℕ) (hn : ab num = n) (hd : ab den = d) :
    ab (hom num den l).2 ≤ (d:ℤ) ^ l.length ∧ ab (hom num den l).1 ≤ hA n d l := by
  have hn0 : 0 ≤ n := hn ▸ ab_nonneg num
  have hd0 : (0:ℤ) ≤ d := Int.natCast_nonneg d
  induction l with
  | nil => simp [hom, ab, hA]
  | cons a l ih =>
    obtain ⟨h1, h2⟩ := ih
    have k : ab (mul den (hom num den l).2) ≤ (d:ℤ) ^ (l.length + 1) := by
      refine (ab_mul _ _).trans ?_
      rw [hd, pow_succ']
      exact mul_le_mul_of_nonneg_left h1 hd0
    refine ⟨k, ?_⟩
    simp only [hom, hA_cons]
    refine (ab_add _ _).trans (add_le_add ?_ ?_)
    · rw [ab_smul]; exact mul_le_mul_of_nonneg_left k (abs_nonneg a)
    · refine (ab_mul _ _).trans ?_
      rw [hn]; exact mul_le_mul_of_nonneg_left h2 hn0

/-- All digits of `N` in base `β` are at most `H`. -/
def dig (β H : ℕ) : ℕ → ℕ → Bool
  | 0, N => Nat.beq N 0
  | f + 1, N => Nat.ble (Nat.mod N β) H && dig β H f (Nat.div N β)

lemma dig_sound {β H : ℕ} (hβ : 2 * H < β) {e : List ℤ} (he : ab e ≤ H) {f N : ℕ}
    (hN : (N:ℤ) = evZ e β) (h : dig β H f N = true) : nonneg e = true := by
  induction e generalizing f N with
  | nil => rfl
  | cons a e ih =>
    simp only [ab] at he
    have h0 := ab_nonneg e
    have ha : |a| ≤ H := by linarith
    have hb : (0:ℤ) < β := by exact_mod_cast (by omega : 0 < β)
    have hβ' : 2 * (H:ℤ) < β := by exact_mod_cast hβ
    have hm : N % β ≤ H ∧ dig β H (f - 1) (N / β) = true := by
      cases f with
      | zero =>
        have : N = 0 := Nat.eq_of_beq_eq_true h
        subst this
        simp [dig]
      | succ f =>
        simp only [dig, Bool.and_eq_true] at h
        exact ⟨Nat.le_of_ble_eq_true h.1, h.2⟩
    have e1 : ((N % β : ℕ) : ℤ) + β * ((N / β : ℕ) : ℤ) = a + β * evZ e β := by
      rw [show a + β * evZ e β = evZ (a :: e) β from rfl, ← hN]
      exact_mod_cast Nat.mod_add_div N β
    have r0 : (0:ℤ) ≤ ((N % β : ℕ) : ℤ) := Int.natCast_nonneg _
    have r1 : ((N % β : ℕ) : ℤ) ≤ H := by exact_mod_cast hm.1
    obtain ⟨a1, a2⟩ := abs_le.1 ha
    have q : ((N / β : ℕ) : ℤ) = evZ e β := by
      have : (β:ℤ) * (((N / β : ℕ) : ℤ) - evZ e β) = a - ((N % β : ℕ) : ℤ) := by linarith
      by_contra hne
      rcases lt_or_gt_of_ne hne with g | g
      · have : ((N / β : ℕ) : ℤ) - evZ e β ≤ -1 := by linarith [Int.add_one_le_iff.2 g]
        nlinarith
      · have : 1 ≤ ((N / β : ℕ) : ℤ) - evZ e β := by linarith [Int.add_one_le_iff.2 g]
        nlinarith
    rw [q] at e1
    simp only [nonneg, Bool.and_eq_true, decide_eq_true_eq]
    exact ⟨by linarith, ih (by linarith [abs_nonneg a]) q hm.2⟩

/-- Digits of `N`, with the bound `M`, in base `2 ^ K`. -/
def digK (K f : ℕ) (M N : ℤ) : Bool :=
  decide (0 ≤ N) && Nat.ble (Int.toNat M) (Nat.pow 2 K)
    && dig (Nat.pow 2 (Nat.add K 2)) (Nat.pow 2 K) f (Int.toNat N)

def testF (K : ℕ) (p : List ℤ) (A C B E : ℕ) : Bool :=
  digK K (Nat.succ p.length) (hA (Int.ofNat (Nat.add A B)) (Nat.add C E) p)
    (hF (Int.ofNat (Nat.add A (Nat.mul (Nat.pow 2 (Nat.add K 2)) B)))
      (Nat.add C (Nat.mul (Nat.pow 2 (Nat.add K 2)) E)) p)

lemma testF_sound {K : ℕ} {p : List ℤ} {A C B E : ℕ} (h : testF K p A C B E = true) :
    testIv p A C B E = true := by
  simp only [testF, digK, Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨⟨h0, hM⟩, hd⟩ := h
  have hM := Nat.le_of_ble_eq_true hM
  have k1 := (hom_ab [(A:ℤ), B] [(C:ℤ), E] p (Int.ofNat (Nat.add A B)) (Nat.add C E)
    (by simp [ab]) (by simp [ab])).2
  have k2 := (hom_ev [(A:ℤ), B] [(C:ℤ), E] p ((2 ^ (K + 2) : ℕ) : ℤ)
    (Int.ofNat (Nat.add A (Nat.mul (Nat.pow 2 (Nat.add K 2)) B)))
    (Nat.add C (Nat.mul (Nat.pow 2 (Nat.add K 2)) E))
    (by simp [evZ]) (by simp [evZ])).2
  refine dig_sound (β := 2 ^ (K + 2)) (H := 2 ^ K) ?_ ?_ ?_ hd
  · have : 0 < 2 ^ K := by positivity
    rw [pow_add]; omega
  · refine k1.trans ?_
    exact (Int.self_le_toNat _).trans (by exact_mod_cast hM)
  · rw [k2]; exact Int.toNat_of_nonneg h0

end LJ.Fast

namespace LJ.Fast

open LJ

def testG (K : ℕ) (p : List ℤ) (A C B E : ℤ) : Bool :=
  decide (0 ≤ A) && decide (0 ≤ C) && decide (0 ≤ B) && decide (0 ≤ E)
    && testF K p (Int.toNat A) (Int.toNat C) (Int.toNat B) (Int.toNat E)

lemma testG_sound {K : ℕ} {p : List ℤ} {A C B E : ℤ} (h : testG K p A C B E = true) :
    testIv p A C B E = true := by
  simp only [testG, Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨⟨⟨⟨hA, hC⟩, hB⟩, hE⟩, h⟩ := h
  have := testF_sound h
  rwa [Int.toNat_of_nonneg hA, Int.toNat_of_nonneg hB, Int.toNat_of_nonneg hC,
    Int.toNat_of_nonneg hE] at this

def checkF (K : ℕ) (p : List ℤ) (A C : ℤ) : List (ℤ × ℤ) → Bool
  | [] => decide (0 < C) && testG K p A C 1 0
  | (B, E) :: l => decide (0 < C) && decide (0 < E) && testG K p A C B E && checkF K p B E l

lemma checkF_sound {K : ℕ} {p : List ℤ} {l : List (ℤ × ℤ)} {A C : ℤ}
    (h : checkF K p A C l = true) : check p A C l = true := by
  induction l generalizing A C with
  | nil =>
    simp only [checkF, check, Bool.and_eq_true] at h ⊢
    exact ⟨h.1, testG_sound h.2⟩
  | cons b l ih =>
    simp only [checkF, check, Bool.and_eq_true] at h ⊢
    exact ⟨⟨h.1.1, testG_sound h.1.2⟩, ih h.2⟩

end LJ.Fast

end

section
/- Source module LJLean.CaroWei -/



/-! # The Caro–Wei bound for a finite graph given by a relation -/

open Finset

namespace LJ.Shell

variable {ι : Type*} [DecidableEq ι]

/-- Degree inside a finite set. -/
noncomputable def deg (R : ι → ι → Prop) (S : Finset ι) (v : ι) : ℕ := by
  classical exact #{w ∈ S | w ≠ v ∧ R v w}

lemma deg_mono (R : ι → ι → Prop) {S T : Finset ι} (h : S ⊆ T) (v : ι) : deg R S v ≤ deg R T v := by
  classical
  unfold deg
  exact card_le_card (filter_subset_filter _ h)

theorem caro_wei (R : ι → ι → Prop) (hR : ∀ u v, R u v → R v u) (S : Finset ι) :
    ∃ I ⊆ S, (∀ u ∈ I, ∀ v ∈ I, u ≠ v → ¬ R u v) ∧
      ∑ v ∈ S, (1:ℝ) / (1 + deg R S v) ≤ #I := by
  classical
  induction S using Finset.strongInduction with
  | H S ih =>
    rcases S.eq_empty_or_nonempty with rfl | hne
    · exact ⟨∅, by simp, by simp, by simp⟩
    obtain ⟨v, hv, hmin⟩ := S.exists_min_image (deg R S) hne
    set M := S.filter fun w => w = v ∨ R v w with hM
    have hvM : v ∈ M := by simp [hM, hv]
    have hMS : M ⊆ S := filter_subset _ _
    have hss : S \ M ⊂ S := by
      refine Finset.ssubset_iff_subset_ne.2 ⟨sdiff_subset, fun h => ?_⟩
      have : v ∈ S \ M := (Finset.ext_iff.1 h v).2 hv
      exact (mem_sdiff.1 this).2 hvM
    obtain ⟨I, hI, hind, hsum⟩ := ih _ hss
    have hvI : v ∉ I := fun h => (mem_sdiff.1 (hI h)).2 hvM
    refine ⟨insert v I, ?_, ?_, ?_⟩
    · exact insert_subset hv (hI.trans sdiff_subset)
    · have hvw : ∀ w ∈ I, ¬ R v w := fun w hw h =>
        (mem_sdiff.1 (hI hw)).2 (by simp [hM, (mem_sdiff.1 (hI hw)).1, h])
      intro a ha b hb hab
      rcases mem_insert.1 ha with hav | ha'
      · subst hav
        rcases mem_insert.1 hb with rfl | hb
        · exact absurd rfl hab
        · exact hvw b hb
      · have ha := ha'
        rcases mem_insert.1 hb with rfl | hb
        · exact fun h => hvw _ ha' (hR _ _ h)
        · exact hind a ha b hb hab
    · rw [card_insert_of_notMem hvI, ← sum_sdiff hMS]
      have hcard : #M = deg R S v + 1 := by
        have : M = insert v (S.filter fun w => w ≠ v ∧ R v w) := by
          ext w
          simp only [hM, mem_filter, mem_insert]
          constructor
          · rintro ⟨h1, h2 | h2⟩
            · exact .inl h2
            · by_cases h : w = v
              · exact .inl h
              · exact .inr ⟨h1, h, h2⟩
          · rintro (rfl | ⟨h1, _, h2⟩)
            · exact ⟨hv, .inl rfl⟩
            · exact ⟨h1, .inr h2⟩
        rw [this, card_insert_of_notMem (by simp)]
        unfold deg; congr
      have h1 : ∑ w ∈ M, (1:ℝ) / (1 + deg R S w) ≤ 1 := by
        calc _ ≤ ∑ _w ∈ M, (1:ℝ) / (1 + deg R S v) := by
              refine sum_le_sum fun w hw => ?_
              have : (deg R S v : ℝ) ≤ deg R S w := by exact_mod_cast hmin w (hMS hw)
              gcongr
          _ = 1 := by
              rw [sum_const, hcard, nsmul_eq_mul]; push_cast
              have : (0:ℝ) < 1 + deg R S v := by positivity
              field_simp; ring
      have h2 : ∑ w ∈ S \ M, (1:ℝ) / (1 + deg R S w)
          ≤ ∑ w ∈ S \ M, (1:ℝ) / (1 + deg R (S \ M) w) := by
        refine sum_le_sum fun w _ => ?_
        have : (deg R (S \ M) w : ℝ) ≤ deg R S w := by exact_mod_cast deg_mono R sdiff_subset w
        gcongr
      push_cast
      linarith

/-- The consequence used for the shells: `2 q n - Σ deg ≤ q (q+1) #I`. -/
theorem caro_wei' (R : ι → ι → Prop) (hR : ∀ u v, R u v → R v u) (S : Finset ι) (q : ℕ) :
    ∃ I ⊆ S, (∀ u ∈ I, ∀ v ∈ I, u ≠ v → ¬ R u v) ∧
      2 * (q:ℝ) * #S - ∑ v ∈ S, (deg R S v : ℝ) ≤ q * (q + 1) * #I := by
  obtain ⟨I, h1, h2, h3⟩ := caro_wei R hR S
  refine ⟨I, h1, h2, ?_⟩
  have : ∀ v ∈ S, 2 * (q:ℝ) - deg R S v ≤ q * (q + 1) * (1 / (1 + deg R S v)) := by
    intro v _
    generalize deg R S v = t
    have hk : (0:ℝ) ≤ ((t:ℝ) - q) * (t - q + 1) := by
      rcases le_or_gt q t with h | h
      · have : (q:ℝ) ≤ t := by exact_mod_cast h
        exact mul_nonneg (by linarith) (by linarith)
      · have : (t:ℝ) + 1 ≤ q := by exact_mod_cast h
        exact mul_nonneg_of_nonpos_of_nonpos (by linarith) (by linarith)
    have hp : (0:ℝ) < 1 + t := by positivity
    rw [mul_one_div, le_div_iff₀ hp]
    nlinarith
  calc 2 * (q:ℝ) * #S - ∑ v ∈ S, (deg R S v : ℝ) = ∑ v ∈ S, (2 * (q:ℝ) - deg R S v) := by
        rw [sum_sub_distrib, sum_const, nsmul_eq_mul]; ring
    _ ≤ ∑ v ∈ S, (q:ℝ) * (q + 1) * (1 / (1 + deg R S v)) := sum_le_sum this
    _ = (q:ℝ) * (q + 1) * ∑ v ∈ S, (1:ℝ) / (1 + deg R S v) := by rw [mul_sum]
    _ ≤ _ := by gcongr

end LJ.Shell

end

section
/- Source module LJLean.Planar -/




/-! # Close pairs among five or six points of a disc -/

open Real Finset

namespace LJ.Shell

/-- Among `n ≥ 3` directions in the plane, two differ by at most `2π/n`. -/
lemma close_angles {n : ℕ} (hn : 3 ≤ n) (z : Fin n → ℂ) :
    ∃ i j, i ≠ j ∧ ‖z i‖ * ‖z j‖ * cos (2 * π / n) ≤ (z i * (starRingEnd ℂ) (z j)).re := by
  have hn0 : (0:ℝ) < n := by exact_mod_cast (by omega : 0 < n)
  have hpi := pi_pos
  set o : Fin n := ⟨0, by omega⟩
  set α : ℝ := 2 * π / n with hα
  have hα0 : 0 < α := by positivity
  have hn3 : (3:ℝ) ≤ n := by exact_mod_cast hn
  have hαπ : α ≤ π := by
    rw [hα, div_le_iff₀ hn0]; nlinarith
  have hnα : n * α = 2 * π := by rw [hα]; field_simp
  -- angles relative to the first direction, in `[0, 2π)`
  let θ : Fin n → ℝ := fun i => toIcoMod (by positivity : (0:ℝ) < 2 * π) 0 ((z i).arg - (z o).arg)
  have hθ0 : ∀ i, 0 ≤ θ i := fun i => (toIcoMod_mem_Ico _ 0 _).1
  have hθ1 : ∀ i, θ i < 2 * π := fun i => by simpa using (toIcoMod_mem_Ico (by positivity : (0:ℝ) < 2 * π) 0 ((z i).arg - (z o).arg)).2
  have hθo : θ o = 0 := by simp [θ, toIcoMod_apply_left]
  have hz : ∀ i j, (z i * (starRingEnd ℂ) (z j)).re = ‖z i‖ * ‖z j‖ * cos (θ i - θ j) := by
    intro i j
    have hc : cos (θ i - θ j) = cos ((z i).arg - (z j).arg) := by
      simp only [θ, toIcoMod, zsmul_eq_mul]
      have : ((z i).arg - (z o).arg - (toIcoDiv (by positivity : (0:ℝ) < 2 * π) 0 ((z i).arg - (z o).arg) : ℝ) * (2 * π)
          - ((z j).arg - (z o).arg - (toIcoDiv (by positivity : (0:ℝ) < 2 * π) 0 ((z j).arg - (z o).arg) : ℝ) * (2 * π)))
          = ((z i).arg - (z j).arg)
            - ((toIcoDiv (by positivity : (0:ℝ) < 2 * π) 0 ((z i).arg - (z o).arg)
              - toIcoDiv (by positivity : (0:ℝ) < 2 * π) 0 ((z j).arg - (z o).arg) : ℤ) : ℝ) * (2 * π) := by
        push_cast; ring
      rw [this, cos_sub_int_mul_two_pi]
    rw [hc, cos_sub]
    have h1 := Complex.norm_mul_cos_arg (z i)
    have h2 := Complex.norm_mul_sin_arg (z i)
    have h3 := Complex.norm_mul_cos_arg (z j)
    have h4 := Complex.norm_mul_sin_arg (z j)
    simp only [Complex.mul_re, Complex.conj_re, Complex.conj_im]
    rw [← h1, ← h2, ← h3, ← h4]; ring
  have fin : ∀ i j, i ≠ j → |θ i - θ j| ≤ α → ∃ i j, i ≠ j ∧
      ‖z i‖ * ‖z j‖ * cos α ≤ (z i * (starRingEnd ℂ) (z j)).re := by
    intro i j hij h
    refine ⟨i, j, hij, ?_⟩
    rw [hz, ← cos_abs (θ i - θ j)]
    have := cos_le_cos_of_nonneg_of_le_pi (abs_nonneg _) hαπ h
    exact mul_le_mul_of_nonneg_left this (by positivity)
  by_cases h1 : ∃ i, i ≠ o ∧ θ i ≤ α
  · obtain ⟨i, hi, h⟩ := h1
    exact fin i o hi (by rw [hθo, sub_zero, abs_of_nonneg (hθ0 i)]; exact h)
  by_cases h2 : ∃ i, i ≠ o ∧ 2 * π - α ≤ θ i
  · obtain ⟨i, hi, h⟩ := h2
    refine ⟨i, o, hi, ?_⟩
    rw [hz, hθo, sub_zero, ← cos_two_pi_sub (θ i)]
    have := cos_le_cos_of_nonneg_of_le_pi (by linarith [hθ1 i] : 0 ≤ 2 * π - θ i) hαπ
      (by linarith)
    exact mul_le_mul_of_nonneg_left this (by positivity)
  push Not at h1 h2
  -- the remaining `n - 1` angles lie in `n - 2` sectors
  have hmaps : ∀ i ∈ univ.erase o, ⌊θ i / α⌋₊ ∈ Ico 1 (n - 1) := by
    intro i hi
    have hi := ne_of_mem_erase hi
    rw [mem_Ico]
    constructor
    · exact Nat.le_floor (by rw [Nat.cast_one, le_div_iff₀ hα0, one_mul]; exact (h1 i hi).le)
    · rw [Nat.floor_lt (div_nonneg (hθ0 i) hα0.le), div_lt_iff₀ hα0, Nat.cast_sub (by omega)]
      have := h2 i hi
      push_cast
      nlinarith
  obtain ⟨i, hi, j, hj, hij, he⟩ := exists_ne_map_eq_of_card_lt_of_maps_to
    (by rw [card_erase_of_mem (mem_univ o), Nat.card_Ico, card_univ, Fintype.card_fin]; omega) hmaps
  refine fin i j hij ?_
  have a1 := Nat.floor_le (div_nonneg (hθ0 i) hα0.le)
  have a2 := Nat.lt_floor_add_one (θ i / α)
  have b1 := Nat.floor_le (div_nonneg (hθ0 j) hα0.le)
  have b2 := Nat.lt_floor_add_one (θ j / α)
  have he' : ((⌊θ i / α⌋₊ : ℕ) : ℝ) = ⌊θ j / α⌋₊ := by exact_mod_cast he
  rw [he'] at a1 a2
  have : |θ i / α - θ j / α| ≤ 1 := by rw [abs_le]; constructor <;> linarith
  rw [← sub_div, abs_div, abs_of_pos hα0, div_le_one hα0] at this
  exact this

lemma cos_two_fifths : (0.309:ℝ) ≤ cos (2 * π / (5:ℕ)) := by
  have h : 2 * π / (5:ℕ) = 2 * (π / 5) := by push_cast; ring
  rw [h, cos_two_mul, cos_pi_div_five]
  have h5 : (2.236:ℝ) ≤ √5 := Real.le_sqrt_of_sq_le (by norm_num)
  nlinarith [Real.sq_sqrt (show (0:ℝ) ≤ 5 by norm_num)]

lemma dist_sq (z w : ℂ) : ‖z - w‖ ^ 2 = ‖z‖ ^ 2 + ‖w‖ ^ 2 - 2 * (z * (starRingEnd ℂ) w).re := by
  rw [← Complex.normSq_eq_norm_sq, ← Complex.normSq_eq_norm_sq, ← Complex.normSq_eq_norm_sq,
    Complex.normSq_sub]

/-- Six points of a disc of squared radius `Q` contain two at squared distance at most `Q`. -/
lemma six {Q : ℝ} (z : Fin 6 → ℂ) (h : ∀ i, ‖z i‖ ^ 2 ≤ Q) :
    ∃ i j, i ≠ j ∧ ‖z i - z j‖ ^ 2 ≤ Q := by
  obtain ⟨i, j, hij, hc⟩ := close_angles (by norm_num) z
  refine ⟨i, j, hij, ?_⟩
  have h3 : 2 * π / ((6:ℕ):ℝ) = π / 3 := by push_cast; ring
  rw [h3, cos_pi_div_three] at hc
  rw [dist_sq]
  have hi := h i
  have hj := h j
  have p := norm_nonneg (z i)
  have q := norm_nonneg (z j)
  rcases le_total ‖z i‖ ‖z j‖ with hl | hl
  · nlinarith [mul_nonneg p (sub_nonneg.2 hl)]
  · nlinarith [mul_nonneg q (sub_nonneg.2 hl)]

/-- Five points of a disc of squared radius `Q` contain two at squared distance at most
`1.382 Q`. -/
lemma five {Q : ℝ} (z : Fin 5 → ℂ) (h : ∀ i, ‖z i‖ ^ 2 ≤ Q) :
    ∃ i j, i ≠ j ∧ ‖z i - z j‖ ^ 2 ≤ 1.382 * Q := by
  obtain ⟨i, j, hij, hc⟩ := close_angles (by norm_num) z
  refine ⟨i, j, hij, ?_⟩
  have h5 := mul_le_mul_of_nonneg_left cos_two_fifths (mul_nonneg (norm_nonneg (z i)) (norm_nonneg (z j)))
  rw [dist_sq]
  have hi := h i
  have hj := h j
  have p := norm_nonneg (z i)
  have q := norm_nonneg (z j)
  rcases le_total ‖z i‖ ‖z j‖ with hl | hl
  · nlinarith [mul_nonneg p (sub_nonneg.2 hl), mul_self_nonneg (‖z i‖ - ‖z j‖)]
  · nlinarith [mul_nonneg q (sub_nonneg.2 hl), mul_self_nonneg (‖z i‖ - ‖z j‖)]

end LJ.Shell

end

section
/- Source module LJLean.ShellGeom -/




/-! # Separated points near one point or near two points -/

open MeasureTheory Metric Finset
open scoped RealInnerProductSpace

namespace LJ.Shell

/-- At most 32 points with mutual distances at least `0.91` lie within distance `1.0042` of a
point. The proof compares volumes of balls. -/
lemma packing {n : ℕ} (o : E3) (p : Fin n → E3) (hp : ∀ i, dist (p i) o ≤ 1.0042)
    (hs : ∀ i j, i ≠ j → (0.91:ℝ) ≤ dist (p i) (p j)) : n ≤ 32 := by
  have hd : Pairwise (Function.onFun Disjoint fun i => ball (p i) 0.455) := by
    intro i j hij
    exact ball_disjoint_ball (by linarith [hs i j hij])
  have hsub : (⋃ i, ball (p i) 0.455) ⊆ ball o 1.4593 := by
    refine Set.iUnion_subset fun i => ball_subset_ball' ?_
    linarith [hp i]
  have hm := measure_mono (μ := (volume : Measure E3)) hsub
  rw [measure_iUnion hd fun i => measurableSet_ball] at hm
  have hv : ∀ (x : E3) (r : ℝ), 0 ≤ r → volume (ball x r) = ENNReal.ofReal (r ^ 3 * (Real.pi * 4 / 3)) := by
    intro x r hr
    rw [EuclideanSpace.volume_ball_fin_three, ← ENNReal.ofReal_pow hr, ← ENNReal.ofReal_mul (by positivity)]
  simp only [hv _ _ (by norm_num : (0:ℝ) ≤ 0.455), hv _ _ (by norm_num : (0:ℝ) ≤ 1.4593),
    tsum_fintype, sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul] at hm
  rw [← ENNReal.ofReal_natCast, ← ENNReal.ofReal_mul (by positivity),
    ENNReal.ofReal_le_ofReal_iff (by positivity)] at hm
  have hpi := Real.pi_pos
  have h2 : (n:ℝ) * 0.455 ^ 3 ≤ 1.4593 ^ 3 := by
    have : (n:ℝ) * 0.455 ^ 3 * (Real.pi * 4 / 3) ≤ 1.4593 ^ 3 * (Real.pi * 4 / 3) := by linarith
    exact le_of_mul_le_mul_right this (by positivity)
  have h3 : (n:ℝ) < 33 := by
    by_contra h
    push Not at h
    norm_num at h2
    linarith
  exact_mod_cast (Nat.lt_succ_iff.1 (by exact_mod_cast h3 : n < 33))

/-- Coordinates with respect to an axis `P Q`: an axial coordinate and a complex number. -/
lemma axis {P Q : E3} (hPQ : P ≠ Q) : ∃ (α : E3 → ℝ) (z : E3 → ℂ),
    (∀ x y, dist x y ^ 2 = (α x - α y) ^ 2 + ‖z x - z y‖ ^ 2) ∧
    (∀ x, dist x P ^ 2 = (α x + dist P Q / 2) ^ 2 + ‖z x‖ ^ 2) ∧
    (∀ x, dist x Q ^ 2 = (α x - dist P Q / 2) ^ 2 + ‖z x‖ ^ 2) := by
  have hr : 0 < dist P Q := dist_pos.2 hPQ
  set r := dist P Q with hrdef
  have hu : ‖(1 / r) • (Q - P)‖ = 1 := by
    rw [norm_smul, ← dist_eq_norm, dist_comm, ← hrdef, Real.norm_of_nonneg (by positivity)]
    field_simp
  have ho : Orthonormal ℝ (Set.domRestrict {(0 : Fin 3)} fun _ : Fin 3 => (1 / r) • (Q - P)) := by
    refine ⟨fun i => by simp only [Set.domRestrict]; exact hu, fun i j hij => ?_⟩
    exact absurd (Subsingleton.elim i j) hij
  obtain ⟨e, he⟩ := ho.exists_orthonormalBasis_extension_of_card_eq (by simp)
  have h0 : e 0 = (1 / r) • (Q - P) := he 0 (by simp)
  let M : E3 := (1 / 2 : ℝ) • (P + Q)
  have hn : ∀ x : E3, ‖x‖ ^ 2 = ⟪e 0, x⟫ ^ 2 + ⟪e 1, x⟫ ^ 2 + ⟪e 2, x⟫ ^ 2 := by
    intro x
    have := e.sum_sq_norm_inner_right x
    rw [Fin.sum_univ_three] at this
    simp only [Real.norm_eq_abs, sq_abs] at this
    exact this.symm
  let α : E3 → ℝ := fun x => ⟪e 0, x - M⟫
  let z : E3 → ℂ := fun x => ⟨⟪e 1, x - M⟫, ⟪e 2, x - M⟫⟩
  have hd : ∀ x y, dist x y ^ 2 = (α x - α y) ^ 2 + ‖z x - z y‖ ^ 2 := by
    intro x y
    have hxy : x - y = (x - M) - (y - M) := by abel
    rw [dist_eq_norm, hn, ← Complex.normSq_eq_norm_sq, Complex.normSq_apply, hxy]
    simp only [inner_sub_right, α, z, Complex.sub_re, Complex.sub_im]
    ring
  have hPM : P - M = (-(r / 2)) • e 0 := by
    rw [h0, smul_smul]
    have : -(r / 2) * (1 / r) = -(1 / 2) := by field_simp
    rw [this]; simp only [M]; module
  have hQM : Q - M = (r / 2) • e 0 := by
    rw [h0, smul_smul]
    have : (r / 2) * (1 / r) = 1 / 2 := by field_simp
    rw [this]; simp only [M]; module
  have o00 : ⟪e 0, e 0⟫ = (1:ℝ) := by simp
  have o10 : ⟪e 1, e 0⟫ = (0:ℝ) := e.orthonormal.2 (by decide)
  have o20 : ⟪e 2, e 0⟫ = (0:ℝ) := e.orthonormal.2 (by decide)
  have aP : α P = -(r / 2) := by simp only [α, hPM, real_inner_smul_right, o00]; ring
  have aQ : α Q = r / 2 := by simp only [α, hQM, real_inner_smul_right, o00]; ring
  have zP : z P = 0 := by
    simp only [z, hPM, real_inner_smul_right, o10, o20, mul_zero]; rfl
  have zQ : z Q = 0 := by
    simp only [z, hQM, real_inner_smul_right, o10, o20, mul_zero]; rfl
  refine ⟨α, z, hd, fun x => ?_, fun x => ?_⟩
  · rw [hd, aP, zP, sub_zero]; ring
  · rw [hd, aQ, zQ, sub_zero]

/-- Two centres of a shell `[a, b]` around both `P` and `Q`: closeness in the transverse plane
bounds their distance. -/
lemma centres {n : ℕ} {P Q : E3} {a b ρ κ : ℝ} (ha : 0 < a) (hρ : 0 < ρ)
    (hPQ : ρ ≤ dist P Q) (hκ : 0 ≤ κ)
    (hnum : κ * (b ^ 2 - ρ ^ 2 / 4) + ((b ^ 2 - a ^ 2) / ρ) ^ 2 < 0.91 ^ 2)
    (plane : ∀ (R : ℝ) (z : Fin n → ℂ), (∀ i, ‖z i‖ ^ 2 ≤ R) → ∃ i j, i ≠ j ∧ ‖z i - z j‖ ^ 2 ≤ κ * R)
    (p : Fin n → E3) (h1 : ∀ i, a ≤ dist (p i) P ∧ dist (p i) P ≤ b)
    (h2 : ∀ i, a ≤ dist (p i) Q ∧ dist (p i) Q ≤ b)
    (hs : ∀ i j, i ≠ j → (0.91:ℝ) ≤ dist (p i) (p j)) : False := by
  have hr : 0 < dist P Q := hρ.trans_le hPQ
  obtain ⟨α, z, hd, hP, hQ⟩ := axis (dist_pos.1 hr)
  set r := dist P Q
  have sq : ∀ {x : ℝ}, a ≤ x ∧ x ≤ b → a ^ 2 ≤ x ^ 2 ∧ x ^ 2 ≤ b ^ 2 := fun h =>
    ⟨by nlinarith [h.1], by nlinarith [h.1, h.2]⟩
  have hz : ∀ i, ‖z (p i)‖ ^ 2 ≤ b ^ 2 - r ^ 2 / 4 := by
    intro i
    have e1 := hP (p i); have e2 := hQ (p i)
    have := (sq (h1 i)).2; have := (sq (h2 i)).2
    nlinarith [sq_nonneg (α (p i))]
  have hα : ∀ i, |α (p i)| ≤ (b ^ 2 - a ^ 2) / (2 * r) := by
    intro i
    have e1 := hP (p i); have e2 := hQ (p i)
    have := sq (h1 i); have := sq (h2 i)
    rw [abs_le, le_div_iff₀ (by positivity), ← neg_div, div_le_iff₀ (by positivity)]
    constructor <;> nlinarith
  obtain ⟨i, j, hij, hc⟩ := plane _ (fun i => z (p i)) hz
  have h3 : (α (p i) - α (p j)) ^ 2 ≤ ((b ^ 2 - a ^ 2) / r) ^ 2 := by
    rw [sq_le_sq]
    have hB : 0 ≤ (b ^ 2 - a ^ 2) / r := by
      have := (abs_nonneg _).trans (hα i)
      have e : (b ^ 2 - a ^ 2) / r = 2 * ((b ^ 2 - a ^ 2) / (2 * r)) := by field_simp
      rw [e]; linarith
    rw [abs_of_nonneg hB]
    calc _ ≤ |α (p i)| + |α (p j)| := abs_sub _ _
      _ ≤ (b ^ 2 - a ^ 2) / (2 * r) + (b ^ 2 - a ^ 2) / (2 * r) := add_le_add (hα i) (hα j)
      _ = _ := by field_simp; ring
  have h4 : ((b ^ 2 - a ^ 2) / r) ^ 2 ≤ ((b ^ 2 - a ^ 2) / ρ) ^ 2 := by
    rw [div_pow, div_pow]
    gcongr
  have h5 : κ * (b ^ 2 - r ^ 2 / 4) ≤ κ * (b ^ 2 - ρ ^ 2 / 4) := by
    gcongr
  have h6 := hs i j hij
  have h7 := hd (p i) (p j)
  nlinarith

end LJ.Shell

end

section
/- Source module LJLean.Gram -/


/-!
# Positive semidefinite kernels attached to unit vectors in `ℝ³`

For unit vectors `x i` write `t i j = ⟪x i, x j⟫`. For a pivot `r`, the components of `x i` and
`x j` orthogonal to `x r` lie in a plane. This gives the two kernels `K₁`, `K₂` used in the
three-point certificates.
-/

open Finset
open scoped RealInnerProductSpace

namespace LJ.Dirs

variable (x : ℕ → E3)

/-- Inner products. -/
noncomputable def t (i j : ℕ) : ℝ := ⟪x i, x j⟫

lemma t_comm (i j : ℕ) : t x i j = t x j i := real_inner_comm _ _

variable {x}

lemma t_self (hx : ∀ i, ‖x i‖ = 1) (i : ℕ) : t x i i = 1 := by
  simp [t, hx i]

lemma t_ge (hx : ∀ i, ‖x i‖ = 1) (i j : ℕ) : -1 ≤ t x i j := by
  have := abs_real_inner_le_norm (x i) (x j)
  rw [hx, hx] at this
  have := (abs_le.1 this).1
  simpa [t] using this

lemma sq_sum (s : Finset ℕ) (v : ℕ → ℝ) : 0 ≤ ∑ i ∈ s, ∑ j ∈ s, v i * v j := by
  rw [← Finset.sum_mul_sum]; exact mul_self_nonneg _

lemma gram (s : Finset ℕ) (v : ℕ → ℝ) : 0 ≤ ∑ i ∈ s, ∑ j ∈ s, v i * v j * t x i j := by
  have : ∑ i ∈ s, ∑ j ∈ s, v i * v j * t x i j = ⟪∑ i ∈ s, v i • x i, ∑ i ∈ s, v i • x i⟫ := by
    simp only [sum_inner, inner_sum, real_inner_smul_left, real_inner_smul_right, t]
    refine sum_congr rfl fun i _ => sum_congr rfl fun j _ => ?_
    rw [real_inner_comm]; ring
  rw [this]; exact real_inner_self_nonneg

/-- Coordinates of the projections to the plane orthogonal to `x r`. -/
lemma frame (hx : ∀ i, ‖x i‖ = 1) (r : ℕ) :
    ∃ a b : ℕ → ℝ, ∀ i j, t x i j - t x r i * t x r j = a i * a j + b i * b j := by
  have ho : Orthonormal ℝ (Set.domRestrict {(0 : Fin 3)} fun _ : Fin 3 => x r) := by
    refine ⟨fun i => by simp [Set.domRestrict, hx], fun i j hij => ?_⟩
    exact absurd (Subsingleton.elim i j) hij
  obtain ⟨e, he⟩ := ho.exists_orthonormalBasis_extension_of_card_eq (by simp)
  have h0 : e 0 = x r := he 0 (by simp)
  refine ⟨fun i => ⟪x i, e 1⟫, fun i => ⟪x i, e 2⟫, fun i j => ?_⟩
  have h := e.sum_inner_mul_inner (x i) (x j)
  rw [Fin.sum_univ_three, h0] at h
  simp only [t]
  rw [← h, real_inner_comm (x j) (e 1), real_inner_comm (x j) (e 2), real_inner_comm (x i) (x r)]
  ring

noncomputable def K1 (x : ℕ → E3) (r i j : ℕ) : ℝ := t x i j - t x r i * t x r j

noncomputable def K2 (x : ℕ → E3) (r i j : ℕ) : ℝ :=
  2 * (t x i j - t x r i * t x r j) ^ 2 - (1 - t x r i ^ 2) * (1 - t x r j ^ 2)

lemma K1_psd (hx : ∀ i, ‖x i‖ = 1) (r : ℕ) (s : Finset ℕ) (w : ℕ → ℝ) :
    0 ≤ ∑ i ∈ s, ∑ j ∈ s, w i * w j * K1 x r i j := by
  obtain ⟨a, b, h⟩ := frame hx r
  have : ∑ i ∈ s, ∑ j ∈ s, w i * w j * K1 x r i j
      = (∑ i ∈ s, w i * a i) * (∑ i ∈ s, w i * a i) + (∑ i ∈ s, w i * b i) * (∑ i ∈ s, w i * b i) := by
    simp only [Finset.sum_mul_sum, ← Finset.sum_add_distrib, K1, h]
    refine sum_congr rfl fun i _ => sum_congr rfl fun j _ => ?_
    ring
  rw [this]; exact add_nonneg (mul_self_nonneg _) (mul_self_nonneg _)

lemma K2_psd (hx : ∀ i, ‖x i‖ = 1) (r : ℕ) (s : Finset ℕ) (w : ℕ → ℝ) :
    0 ≤ ∑ i ∈ s, ∑ j ∈ s, w i * w j * K2 x r i j := by
  obtain ⟨a, b, h⟩ := frame hx r
  have hd : ∀ i, 1 - t x r i ^ 2 = a i ^ 2 + b i ^ 2 := by
    intro i
    have := h i i
    rw [t_self hx] at this
    linarith
  have : ∑ i ∈ s, ∑ j ∈ s, w i * w j * K2 x r i j
      = (∑ i ∈ s, w i * (a i ^ 2 - b i ^ 2)) * (∑ i ∈ s, w i * (a i ^ 2 - b i ^ 2))
        + (∑ i ∈ s, w i * (2 * a i * b i)) * (∑ i ∈ s, w i * (2 * a i * b i)) := by
    simp only [Finset.sum_mul_sum, ← Finset.sum_add_distrib, K2, h, hd]
    refine sum_congr rfl fun i _ => sum_congr rfl fun j _ => ?_
    ring
  rw [this]; exact add_nonneg (mul_self_nonneg _) (mul_self_nonneg _)

/-- The Gram determinant of three unit vectors is nonnegative. -/
lemma det_nonneg (hx : ∀ i, ‖x i‖ = 1) (r i j : ℕ) :
    0 ≤ 1 + 2 * t x r i * t x r j * t x i j - t x r i ^ 2 - t x r j ^ 2 - t x i j ^ 2 := by
  obtain ⟨a, b, h⟩ := frame hx r
  have h1 := h i i
  have h2 := h j j
  have h3 := h i j
  rw [t_self hx] at h1 h2
  have : 1 + 2 * t x r i * t x r j * t x i j - t x r i ^ 2 - t x r j ^ 2 - t x i j ^ 2
      = (a i * b j - b i * a j) ^ 2 := by
    have e : 1 + 2 * t x r i * t x r j * t x i j - t x r i ^ 2 - t x r j ^ 2 - t x i j ^ 2
      = (1 - t x r i * t x r i) * (1 - t x r j * t x r j) - (t x i j - t x r i * t x r j) ^ 2 := by
      ring
    rw [e, h1, h2, h3]; ring
  rw [this]; positivity

end LJ.Dirs

end

section
/- Source module LJLean.Regroup -/



/-! # Regrouping sums over ordered triples by unordered triples and pairs -/

open Finset

namespace LJ.Dirs

/-- Sum over `a < b < c < k`. -/
def T3 (k : ℕ) (f : ℕ → ℕ → ℕ → ℝ) : ℝ := ∑ c ∈ range k, ∑ b ∈ range c, ∑ a ∈ range b, f a b c

/-- Sum over `a < b < k`. -/
def T2 (k : ℕ) (f : ℕ → ℕ → ℝ) : ℝ := ∑ b ∈ range k, ∑ a ∈ range b, f a b

lemma two (k : ℕ) (f : ℕ → ℕ → ℝ) :
    ∑ i ∈ range k, ∑ j ∈ range k, f i j = T2 k (fun a b => f a b + f b a) + ∑ i ∈ range k, f i i := by
  induction k with
  | zero => simp [T2]
  | succ n ih =>
    simp only [T2, sum_range_succ, sum_add_distrib] at ih ⊢
    linarith

lemma three (k : ℕ) (f : ℕ → ℕ → ℕ → ℝ) :
    ∑ r ∈ range k, ∑ i ∈ range k, ∑ j ∈ range k, f r i j
      = T3 k (fun a b c => f a b c + f a c b + f b a c + f b c a + f c a b + f c b a)
        + T2 k (fun a b => f a b b + f b a b + f b b a + f b a a + f a b a + f a a b)
        + ∑ i ∈ range k, f i i i := by
  induction k with
  | zero => simp [T2, T3]
  | succ n ih =>
    have h1 := two n (fun i j => f n i j)
    have h2 := two n (fun i j => f i n j)
    have h3 := two n (fun i j => f i j n)
    simp only [T2, T3, sum_range_succ, sum_add_distrib] at ih h1 h2 h3 ⊢
    linarith

end LJ.Dirs

end

section
/- Source module LJLean.Tensor -/


/-!
# Upper bounds for polynomials of degree at most three in each of three variables

`V α` holds four coefficients, so `V (V (V ℤ))` holds the 64 coefficients of a polynomial. The
bound uses Bernstein coefficients on a box and repeated halving. All programs are integer programs
that the Lean kernel can run.
-/

namespace LJ.Dirs

structure V (α : Type) where
  a : α
  b : α
  c : α
  d : α

namespace V
variable {α β : Type}

@[simp] def map (f : α → β) (v : V α) : V β := ⟨f v.a, f v.b, f v.c, f v.d⟩
@[simp] def zip (f : α → α → α) (v w : V α) : V α := ⟨f v.a w.a, f v.b w.b, f v.c w.c, f v.d w.d⟩

end V

/-- Integer linear operations, kept as explicit data. -/
structure Ops (α : Type) where
  add : α → α → α
  mul : ℤ → α → α

def oZ : Ops ℤ := ⟨Int.add, Int.mul⟩
def oV {α : Type} (o : Ops α) : Ops (V α) := ⟨V.zip o.add, fun c => V.map (o.mul c)⟩
def oV1 : Ops (V ℤ) := oV oZ
def oV2 : Ops (V (V ℤ)) := oV oV1

/-- A real-valued evaluation compatible with the operations. -/
structure Lin {α : Type} (o : Ops α) (e : α → ℝ) : Prop where
  add : ∀ x y, e (o.add x y) = e x + e y
  mul : ∀ (c : ℤ) x, e (o.mul c x) = c * e x

/-- Evaluation of monomial coefficients. -/
def mo {α : Type} (e : α → ℝ) (x : ℝ) (v : V α) : ℝ :=
  e v.a + e v.b * x + e v.c * x ^ 2 + e v.d * x ^ 3

/-- Evaluation of Bernstein coefficients. -/
def be {α : Type} (e : α → ℝ) (s : ℝ) (v : V α) : ℝ :=
  e v.a * (1 - s) ^ 3 + e v.b * (3 * s * (1 - s) ^ 2) + e v.c * (3 * s ^ 2 * (1 - s))
    + e v.d * s ^ 3

section
variable {α : Type} {o : Ops α} {e : α → ℝ}

lemma lin_Z : Lin oZ (fun z : ℤ => (z : ℝ)) :=
  ⟨fun x y => by show ((x + y : ℤ) : ℝ) = _; push_cast; ring,
   fun x y => by show ((x * y : ℤ) : ℝ) = _; push_cast; ring⟩

lemma lin_mo (h : Lin o e) (x : ℝ) : Lin (oV o) (mo e x) :=
  ⟨fun v w => by simp [oV, mo, h.add]; ring, fun c v => by simp [oV, mo, h.mul]; ring⟩

lemma lin_be (h : Lin o e) (x : ℝ) : Lin (oV o) (be e x) :=
  ⟨fun v w => by simp [oV, be, h.add]; ring, fun c v => by simp [oV, be, h.mul]; ring⟩

/-- `p₀ v.a + p₁ v.b + p₂ v.c + p₃ v.d`. -/
def comb (o : Ops α) (p q r s : ℤ) (v : V α) : α :=
  o.add (o.add (o.mul p v.a) (o.mul q v.b)) (o.add (o.mul r v.c) (o.mul s v.d))

lemma comb_eq (h : Lin o e) (p q r s : ℤ) (v : V α) :
    e (comb o p q r s v) = p * e v.a + q * e v.b + r * e v.c + s * e v.d := by
  simp [comb, h.add, h.mul]; ring

/-- Bernstein coefficients on `[l/D, h/D]`, multiplied by `3 D³`. -/
def bern (o : Ops α) (D l h : ℤ) (v : V α) : V α :=
  ⟨comb o (3 * D ^ 3) (3 * D ^ 2 * l) (3 * D * l ^ 2) (3 * l ^ 3) v,
   comb o (3 * D ^ 3) (D ^ 2 * (2 * l + h)) (D * (l ^ 2 + 2 * l * h)) (3 * l ^ 2 * h) v,
   comb o (3 * D ^ 3) (D ^ 2 * (l + 2 * h)) (D * (2 * l * h + h ^ 2)) (3 * l * h ^ 2) v,
   comb o (3 * D ^ 3) (3 * D ^ 2 * h) (3 * D * h ^ 2) (3 * h ^ 3) v⟩

lemma bern_eq (hl : Lin o e) (D l h : ℤ) (v : V α) (x s : ℝ) (hx : x * D = l * (1 - s) + h * s) :
    be e s (bern o D l h v) = 3 * D ^ 3 * mo e x v := by
  have e1 : (D:ℝ) ^ 3 * mo e x v = e v.a * D ^ 3 + e v.b * (D ^ 2 * (x * D))
      + e v.c * (D * (x * D) ^ 2) + e v.d * (x * D) ^ 3 := by simp only [mo]; ring
  rw [mul_assoc, e1, hx]
  simp only [be, bern, comb_eq hl]
  push_cast
  ring

lemma be_map {β : Type} (f : β → α) (v : V β) (s : ℝ) :
    be e s (v.map f) = be (fun b => e (f b)) s v := rfl

lemma be_smul (f : α → ℝ) (c s : ℝ) (v : V α) : be (fun b => c * f b) s v = c * be f s v := by
  simp only [be]; ring

lemma mo_smul (f : α → ℝ) (c s : ℝ) (v : V α) : mo (fun b => c * f b) s v = c * mo f s v := by
  simp only [mo]; ring

end

abbrev P3 := V (V (V ℤ))

noncomputable def m1 (z : ℝ) : V ℤ → ℝ := mo (fun n : ℤ => (n : ℝ)) z
noncomputable def m2 (y z : ℝ) : V (V ℤ) → ℝ := mo (m1 z) y
noncomputable def m3 (x y z : ℝ) : P3 → ℝ := mo (m2 y z) x
noncomputable def b1 (z : ℝ) : V ℤ → ℝ := be (fun n : ℤ => (n : ℝ)) z
noncomputable def b2 (y z : ℝ) : V (V ℤ) → ℝ := be (b1 z) y
noncomputable def b3 (x y z : ℝ) : P3 → ℝ := be (b2 y z) x

lemma lin_b1 (z : ℝ) : Lin oV1 (b1 z) := lin_be lin_Z z
lemma lin_b2 (y z : ℝ) : Lin oV2 (b2 y z) := lin_be (lin_b1 z) y

/-- Bernstein coefficients on a box, multiplied by `27 D⁹`. -/
def box (D l₁ h₁ l₂ h₂ l₃ h₃ : ℤ) (p : P3) : P3 :=
  bern oV2 D l₁ h₁ (p.map fun q => bern oV1 D l₂ h₂ (q.map (bern oZ D l₃ h₃)))

lemma box_eq (D l₁ h₁ l₂ h₂ l₃ h₃ : ℤ) (p : P3) (x y z s₁ s₂ s₃ : ℝ)
    (e₁ : x * D = l₁ * (1 - s₁) + h₁ * s₁) (e₂ : y * D = l₂ * (1 - s₂) + h₂ * s₂)
    (e₃ : z * D = l₃ * (1 - s₃) + h₃ * s₃) :
    b3 s₁ s₂ s₃ (box D l₁ h₁ l₂ h₂ l₃ h₃ p) = 27 * D ^ 9 * m3 x y z p := by
  have a1 : (fun q : V ℤ => b1 s₃ (bern oZ D l₃ h₃ q)) = fun q => (3 * (D:ℝ) ^ 3) * m1 z q :=
    funext fun q => bern_eq lin_Z D l₃ h₃ q z s₃ e₃
  have a2 : (fun q : V (V ℤ) => b2 s₂ s₃ (bern oV1 D l₂ h₂ (q.map (bern oZ D l₃ h₃))))
      = fun q => (9 * (D:ℝ) ^ 6) * m2 y z q := by
    funext q
    rw [b2, bern_eq (lin_b1 s₃) D l₂ h₂ _ y s₂ e₂]
    have : mo (b1 s₃) y (q.map (bern oZ D l₃ h₃)) = mo (fun q => b1 s₃ (bern oZ D l₃ h₃ q)) y q := rfl
    rw [this, a1, mo_smul, m2]; ring
  rw [b3, box, bern_eq (lin_b2 s₂ s₃) D l₁ h₁ _ x s₁ e₁]
  have : mo (b2 s₂ s₃) x (p.map fun q => bern oV1 D l₂ h₂ (q.map (bern oZ D l₃ h₃)))
      = mo (fun q => b2 s₂ s₃ (bern oV1 D l₂ h₂ (q.map (bern oZ D l₃ h₃)))) x p := rfl
  rw [this, a2, mo_smul, m3]; ring

/-- Subdivision tree. A leaf carries a nonnegative multiplier for the determinant. -/
inductive Tr
  | L (c : ℕ)
  | X (l r : Tr)
  | Y (l r : Tr)
  | Z (l r : Tr)

lemma be_le {α : Type} {e f : α → ℝ} {c u s : ℝ} (h0 : 0 ≤ s) (h1 : s ≤ 1) {p d : V α}
    (ha : e p.a + c * f d.a ≤ u) (hb : e p.b + c * f d.b ≤ u) (hc : e p.c + c * f d.c ≤ u)
    (hd : e p.d + c * f d.d ≤ u) : be e s p + c * be f s d ≤ u := by
  have h2 : 0 ≤ 1 - s := by linarith
  have k1 := mul_le_mul_of_nonneg_right ha (by positivity : 0 ≤ (1 - s) ^ 3)
  have k2 := mul_le_mul_of_nonneg_right hb (by positivity : 0 ≤ 3 * s * (1 - s) ^ 2)
  have k3 := mul_le_mul_of_nonneg_right hc (by positivity : 0 ≤ 3 * s ^ 2 * (1 - s))
  have k4 := mul_le_mul_of_nonneg_right hd (by positivity : 0 ≤ s ^ 3)
  simp only [be]
  nlinarith [k1, k2, k3, k4]

lemma half {s : ℝ} (h0 : 0 ≤ s) (h1 : s ≤ 1) :
    (∃ r, 0 ≤ r ∧ r ≤ 1 ∧ s = r / 2) ∨ (∃ r, 0 ≤ r ∧ r ≤ 1 ∧ s = (1 + r) / 2) := by
  rcases le_total s (1 / 2) with h | h
  · exact .inl ⟨2 * s, by linarith, by linarith, by ring⟩
  · exact .inr ⟨2 * s - 1, by linarith, by linarith, by ring⟩

/-! ### Subdivision with natural numbers

The entries are shifted to be nonnegative, so that halving uses only natural number arithmetic,
which the kernel evaluates quickly. -/

abbrev N3 := V (V (V ℕ))

/-- Integer entries of a natural number tensor. -/
def up (p : N3) : P3 := p.map (V.map (V.map fun n : ℕ => (n : ℤ)))

structure OpsN (α : Type) where
  add : α → α → α
  mul : ℕ → α → α

def nZ : OpsN ℕ := ⟨Nat.add, Nat.mul⟩
def nV {α : Type} (o : OpsN α) : OpsN (V α) :=
  ⟨fun v w => ⟨o.add v.a w.a, o.add v.b w.b, o.add v.c w.c, o.add v.d w.d⟩,
   fun c v => ⟨o.mul c v.a, o.mul c v.b, o.mul c v.c, o.mul c v.d⟩⟩
def nV1 : OpsN (V ℕ) := nV nZ
def nV2 : OpsN (V (V ℕ)) := nV nV1

def lftN {α : Type} (o : OpsN α) (v : V α) : V α :=
  let ab := o.add v.a v.b; let bc := o.add v.b v.c; let cd := o.add v.c v.d
  let abc := o.add ab bc; let bcd := o.add bc cd
  ⟨o.mul 8 v.a, o.mul 4 ab, o.mul 2 abc, o.add abc bcd⟩

def rgtN {α : Type} (o : OpsN α) (v : V α) : V α :=
  let ab := o.add v.a v.b; let bc := o.add v.b v.c; let cd := o.add v.c v.d
  let abc := o.add ab bc; let bcd := o.add bc cd
  ⟨o.add abc bcd, o.mul 2 bcd, o.mul 4 cd, o.mul 8 v.d⟩

def mp {α β : Type} (f : α → β) (v : V α) : V β := ⟨f v.a, f v.b, f v.c, f v.d⟩

def leN (c u p d : ℕ) : Bool := Nat.ble (Nat.add p (Nat.mul c d)) u
def leN1 (c u : ℕ) (p d : V ℕ) : Bool :=
  leN c u p.a d.a && (leN c u p.b d.b && (leN c u p.c d.c && leN c u p.d d.d))
def leN2 (c u : ℕ) (p d : V (V ℕ)) : Bool :=
  leN1 c u p.a d.a && (leN1 c u p.b d.b && (leN1 c u p.c d.c && leN1 c u p.d d.d))
def leN3 (c u : ℕ) (p d : N3) : Bool :=
  leN2 c u p.a d.a && (leN2 c u p.b d.b && (leN2 c u p.c d.c && leN2 c u p.d d.d))

def chkN (u m : ℕ) (p d : N3) : Tr → Bool
  | .L c => leN3 c (Nat.add u (Nat.mul c m)) p d
  | .X l r => chkN (Nat.mul 8 u) (Nat.mul 8 m) (lftN nV2 p) (lftN nV2 d) l
      && chkN (Nat.mul 8 u) (Nat.mul 8 m) (rgtN nV2 p) (rgtN nV2 d) r
  | .Y l r => chkN (Nat.mul 8 u) (Nat.mul 8 m) (mp (lftN nV1) p) (mp (lftN nV1) d) l
      && chkN (Nat.mul 8 u) (Nat.mul 8 m) (mp (rgtN nV1) p) (mp (rgtN nV1) d) r
  | .Z l r => chkN (Nat.mul 8 u) (Nat.mul 8 m) (mp (mp (lftN nZ)) p) (mp (mp (lftN nZ)) d) l
      && chkN (Nat.mul 8 u) (Nat.mul 8 m) (mp (mp (rgtN nZ)) p) (mp (mp (rgtN nZ)) d) r

/-- Compatibility of the natural number operations with evaluation. -/
structure LinN {α : Type} (o : OpsN α) (e : α → ℝ) : Prop where
  add : ∀ x y, e (o.add x y) = e x + e y
  mul : ∀ (c : ℕ) x, e (o.mul c x) = c * e x

section
variable {α : Type} {o : OpsN α} {e : α → ℝ}

lemma linN_Z : LinN nZ (fun z : ℕ => (z : ℝ)) :=
  ⟨fun x y => by show ((x + y : ℕ) : ℝ) = _; push_cast; ring,
   fun x y => by show ((x * y : ℕ) : ℝ) = _; push_cast; ring⟩

lemma linN_be (h : LinN o e) (x : ℝ) : LinN (nV o) (be e x) :=
  ⟨fun v w => by simp [nV, be, h.add]; ring, fun c v => by simp [nV, be, h.mul]; ring⟩

lemma lftN_eq (h : LinN o e) (v : V α) (s : ℝ) : be e s (lftN o v) = 8 * be e (s / 2) v := by
  simp only [be, lftN, h.add, h.mul]; push_cast; ring

lemma rgtN_eq (h : LinN o e) (v : V α) (s : ℝ) :
    be e s (rgtN o v) = 8 * be e ((1 + s) / 2) v := by
  simp only [be, rgtN, h.add, h.mul]; push_cast; ring

lemma be_mp {β : Type} (f : β → α) (v : V β) (s : ℝ) :
    be e s (mp f v) = be (fun b => e (f b)) s v := rfl

end

noncomputable def n1 (z : ℝ) : V ℕ → ℝ := be (fun n : ℕ => (n : ℝ)) z
noncomputable def n2 (y z : ℝ) : V (V ℕ) → ℝ := be (n1 z) y
noncomputable def n3 (x y z : ℝ) : N3 → ℝ := be (n2 y z) x

lemma linN_1 (z : ℝ) : LinN nV1 (n1 z) := linN_be linN_Z z
lemma linN_2 (y z : ℝ) : LinN nV2 (n2 y z) := linN_be (linN_1 z) y

lemma lftNY (x y z : ℝ) (p : N3) : n3 x y z (mp (lftN nV1) p) = 8 * n3 x (y / 2) z p := by
  have : (fun q => n2 y z (lftN nV1 q)) = fun q => 8 * n2 (y / 2) z q :=
    funext fun q => lftN_eq (linN_1 z) q y
  rw [n3, be_mp, this, be_smul]; rfl
lemma rgtNY (x y z : ℝ) (p : N3) : n3 x y z (mp (rgtN nV1) p) = 8 * n3 x ((1 + y) / 2) z p := by
  have : (fun q => n2 y z (rgtN nV1 q)) = fun q => 8 * n2 ((1 + y) / 2) z q :=
    funext fun q => rgtN_eq (linN_1 z) q y
  rw [n3, be_mp, this, be_smul]; rfl
lemma lftNZ (x y z : ℝ) (p : N3) : n3 x y z (mp (mp (lftN nZ)) p) = 8 * n3 x y (z / 2) p := by
  have h1 : (fun q => n1 z (lftN nZ q)) = fun q => 8 * n1 (z / 2) q :=
    funext fun q => lftN_eq linN_Z q z
  have h2 : (fun q => n2 y z (mp (lftN nZ) q)) = fun q => 8 * n2 y (z / 2) q := by
    funext q; rw [n2, be_mp, h1, be_smul]; rfl
  rw [n3, be_mp, h2, be_smul]; rfl
lemma rgtNZ (x y z : ℝ) (p : N3) :
    n3 x y z (mp (mp (rgtN nZ)) p) = 8 * n3 x y ((1 + z) / 2) p := by
  have h1 : (fun q => n1 z (rgtN nZ q)) = fun q => 8 * n1 ((1 + z) / 2) q :=
    funext fun q => rgtN_eq linN_Z q z
  have h2 : (fun q => n2 y z (mp (rgtN nZ) q)) = fun q => 8 * n2 y ((1 + z) / 2) q := by
    funext q; rw [n2, be_mp, h1, be_smul]; rfl
  rw [n3, be_mp, h2, be_smul]; rfl

lemma leN_sound {c u p d : ℕ} (h : leN c u p d = true) : (p:ℝ) + (c:ℝ) * d ≤ (u:ℝ) := by
  have : p + c * d ≤ u := Nat.le_of_ble_eq_true h
  exact_mod_cast this

lemma leN3_sound {c u : ℕ} {p d : N3} (h : leN3 c u p d = true) {x y z : ℝ} (x0 : 0 ≤ x)
    (x1 : x ≤ 1) (y0 : 0 ≤ y) (y1 : y ≤ 1) (z0 : 0 ≤ z) (z1 : z ≤ 1) :
    n3 x y z p + c * n3 x y z d ≤ u := by
  have h1 : ∀ {p d : V ℕ}, leN1 c u p d = true → n1 z p + c * n1 z d ≤ u := by
    intro p d h
    simp only [leN1, Bool.and_eq_true] at h
    obtain ⟨a, b, c', d'⟩ := h
    exact be_le z0 z1 (leN_sound a) (leN_sound b) (leN_sound c') (leN_sound d')
  have h2 : ∀ {p d : V (V ℕ)}, leN2 c u p d = true → n2 y z p + c * n2 y z d ≤ u := by
    intro p d h
    simp only [leN2, Bool.and_eq_true] at h
    obtain ⟨a, b, c', d'⟩ := h
    exact be_le y0 y1 (h1 a) (h1 b) (h1 c') (h1 d')
  simp only [leN3, Bool.and_eq_true] at h
  obtain ⟨a, b, c', d'⟩ := h
  exact be_le x0 x1 (h2 a) (h2 b) (h2 c') (h2 d')

theorem chkN_sound (T : Tr) {u m : ℕ} {p d : N3} (h : chkN u m p d T = true) {x y z : ℝ}
    (x0 : 0 ≤ x) (x1 : x ≤ 1) (y0 : 0 ≤ y) (y1 : y ≤ 1) (z0 : 0 ≤ z) (z1 : z ≤ 1)
    (hd : (m:ℝ) ≤ n3 x y z d) : n3 x y z p ≤ u := by
  have c8 : ∀ n : ℕ, ((Nat.mul 8 n : ℕ) : ℝ) = 8 * n := fun n => by
    show ((8 * n : ℕ) : ℝ) = _; push_cast; ring
  induction T generalizing u m p d x y z with
  | L c =>
    have := leN3_sound h x0 x1 y0 y1 z0 z1
    have h3 : ((Nat.add u (Nat.mul c m) : ℕ) : ℝ) = u + c * m := by
      show ((u + c * m : ℕ) : ℝ) = _; push_cast; ring
    rw [h3] at this
    have h2 := mul_le_mul_of_nonneg_left hd (Nat.cast_nonneg (α := ℝ) c)
    linarith
  | X l r hl hr =>
    simp only [chkN, Bool.and_eq_true] at h
    rcases half x0 x1 with ⟨s, s0, s1, rfl⟩ | ⟨s, s0, s1, rfl⟩
    · have e := fun q => lftN_eq (linN_2 y z) q s
      have := hl h.1 s0 s1 y0 y1 z0 z1 (by rw [n3, e, c8]; exact mul_le_mul_of_nonneg_left hd (by norm_num))
      rw [n3, e, c8] at this; rw [n3]; linarith
    · have e := fun q => rgtN_eq (linN_2 y z) q s
      have := hr h.2 s0 s1 y0 y1 z0 z1 (by rw [n3, e, c8]; exact mul_le_mul_of_nonneg_left hd (by norm_num))
      rw [n3, e, c8] at this; rw [n3]; linarith
  | Y l r hl hr =>
    simp only [chkN, Bool.and_eq_true] at h
    rcases half y0 y1 with ⟨s, s0, s1, rfl⟩ | ⟨s, s0, s1, rfl⟩
    · have := hl h.1 x0 x1 s0 s1 z0 z1 (by rw [lftNY, c8]; linarith)
      rw [lftNY, c8] at this; linarith
    · have := hr h.2 x0 x1 s0 s1 z0 z1 (by rw [rgtNY, c8]; linarith)
      rw [rgtNY, c8] at this; linarith
  | Z l r hl hr =>
    simp only [chkN, Bool.and_eq_true] at h
    rcases half z0 z1 with ⟨s, s0, s1, rfl⟩ | ⟨s, s0, s1, rfl⟩
    · have := hl h.1 x0 x1 y0 y1 s0 s1 (by rw [lftNZ, c8]; linarith)
      rw [lftNZ, c8] at this; linarith
    · have := hr h.2 x0 x1 y0 y1 s0 s1 (by rw [rgtNZ, c8]; linarith)
      rw [rgtNZ, c8] at this; linarith

/-- Shift by `k` and pass to natural numbers. Negative values become `0`. -/
def shN (k : ℕ) (z : ℤ) : ℕ := Int.toNat (Int.add z (Int.ofNat k))
def sh (k : ℕ) (p : P3) : N3 := mp (mp (mp (shN k))) p

lemma be_mono {α β : Type} {e : α → ℝ} {f : β → ℝ} {s k : ℝ} (h0 : 0 ≤ s) (h1 : s ≤ 1)
    (g : α → β) (h : ∀ a, e a + k ≤ f (g a)) (v : V α) : be e s v + k ≤ be f s (mp g v) := by
  have h2 : 0 ≤ 1 - s := by linarith
  have k1 := mul_le_mul_of_nonneg_right (h v.a) (by positivity : 0 ≤ (1 - s) ^ 3)
  have k2 := mul_le_mul_of_nonneg_right (h v.b) (by positivity : 0 ≤ 3 * s * (1 - s) ^ 2)
  have k3 := mul_le_mul_of_nonneg_right (h v.c) (by positivity : 0 ≤ 3 * s ^ 2 * (1 - s))
  have k4 := mul_le_mul_of_nonneg_right (h v.d) (by positivity : 0 ≤ s ^ 3)
  simp only [be, mp]
  nlinarith [k1, k2, k3, k4]

lemma sh_le (k : ℕ) (p : P3) {x y z : ℝ} (x0 : 0 ≤ x) (x1 : x ≤ 1) (y0 : 0 ≤ y) (y1 : y ≤ 1)
    (z0 : 0 ≤ z) (z1 : z ≤ 1) : b3 x y z p + k ≤ n3 x y z (sh k p) := by
  refine be_mono x0 x1 _ (fun q => be_mono y0 y1 _ (fun q => be_mono z0 z1 _ (fun q => ?_) q) q) p
  have : q + (k : ℤ) ≤ ((shN k q : ℕ) : ℤ) := Int.self_le_toNat _
  exact_mod_cast this

/-- The Gram determinant as a polynomial in the three inner products. -/
def detP : P3 :=
  let z : V ℤ := ⟨0, 0, 0, 0⟩
  let zz : V (V ℤ) := ⟨z, z, z, z⟩
  ⟨⟨⟨1, 0, -1, 0⟩, z, ⟨-1, 0, 0, 0⟩, z⟩, ⟨z, ⟨0, 2, 0, 0⟩, z, z⟩, ⟨⟨-1, 0, 0, 0⟩, z, z, z⟩, zz⟩

lemma detP_eq (x y z : ℝ) : m3 x y z detP = 1 + 2 * x * y * z - x ^ 2 - y ^ 2 - z ^ 2 := by
  simp [m3, m2, m1, mo, detP]; ring

lemma param {D l h : ℤ} (hD : 0 < D) (hlh : l < h) {x : ℝ} (h1 : (l:ℝ) ≤ x * D) (h2 : x * D ≤ h) :
    ∃ s : ℝ, 0 ≤ s ∧ s ≤ 1 ∧ x * D = l * (1 - s) + h * s := by
  have : (0:ℝ) < h - l := by exact_mod_cast sub_pos.2 hlh
  refine ⟨(x * D - l) / (h - l), div_nonneg (by linarith) this.le,
    (div_le_one this).2 (by linarith), ?_⟩
  field_simp
  ring

/-- Near and far intervals, in units of `1/4096`. -/
def lo (b : Bool) : ℤ := if b then 1859 else -4096
def hi (b : Bool) : ℤ := if b then 2231 else -428

lemma lohi (b : Bool) : lo b < hi b := by cases b <;> decide

def bx (b₁ b₂ b₃ : Bool) (p : P3) : P3 := box 4096 (lo b₁) (hi b₁) (lo b₂) (hi b₂) (lo b₃) (hi b₃) p

/-- `bern` for the two intervals, with evaluated coefficients. -/
def bernF {α : Type} (o : Ops α) (b : Bool) (v : V α) : V α :=
  match b with
  | true => ⟨comb o 206158430208 93566533632 42465865728 19273448337 v,
      comb o 206158430208 99807657984 48131026944 23130211533 v,
      comb o 206158430208 106048782336 54363009024 27758742297 v,
      comb o 206158430208 112289906688 61161811968 33313477173 v⟩
  | false => ⟨comb o 206158430208 (-206158430208) 206158430208 (-206158430208) v,
      comb o 206158430208 (-144619601920) 83080773632 (-21541945344) v,
      comb o 206158430208 (-83080773632) 15111618560 (-2250964992) v,
      comb o 206158430208 (-21541945344) 2250964992 (-235208256) v⟩

lemma bernF_eq {α : Type} (o : Ops α) (b : Bool) (v : V α) :
    bernF o b v = bern o 4096 (lo b) (hi b) v := by
  cases b <;> simp only [bernF, bern, lo, hi] <;> norm_num

def bxF (b₁ b₂ b₃ : Bool) (p : P3) : P3 :=
  bernF oV2 b₁ (mp (fun q => bernF oV1 b₂ (mp (bernF oZ b₃) q)) p)

lemma bxF_eq (b₁ b₂ b₃ : Bool) (p : P3) : bxF b₁ b₂ b₃ p = bx b₁ b₂ b₃ p := by
  have h3 : (bernF oZ b₃ : V ℤ → V ℤ) = bern oZ 4096 (lo b₃) (hi b₃) := funext (bernF_eq oZ b₃)
  simp only [bxF, bx, box, bernF_eq, h3]
  rfl

/-- `27 · 4096⁹`. -/
def scl : ℤ := 8762000948777521623145212555558912
/-- Shift for the determinant. -/
def dsh : ℕ := 140192015180440345970323400888942592
/-- Shift for the other polynomials. -/
def psh : ℕ := 154142750812243667154294884700545474729336635392

/-- Shifted Bernstein coefficients of the determinant on the eight boxes. -/
def dT : Bool → Bool → Bool → N3
  | true, true, true => ⟨⟨⟨145177745998606651563200089228836864, 145046247587083162253919855455502336, 144890658552910169623145015999987712, 144710978896087673670875570862292992⟩, ⟨145046247587083162253919855455502336, 144922038314151050984134815686590464, 144773738418569436392855170235498496, 144601347900338318480080919102226432⟩, ⟨144890658552910169623145015999987712, 144773738418569436392855170235498496, 144632727661579199841070718788829184, 144467626281939459967791661659979776⟩, ⟨144710978896087673670875570862292992, 144601347900338318480080919102226432, 144467626281939459967791661659979776, 144309814040891098134007798535553024⟩⟩,
    ⟨⟨145046247587083162253919855455502336, 144922038314151050984134815686590464, 144773738418569436392855170235498496, 144601347900338318480080919102226432⟩, ⟨144922038314151050984134815686590464, 144805604383783061635984509489905664, 144665079830765568966339597611040768, 144500464655098572975200080049995776⟩, ⟨144773738418569436392855170235498496, 144665079830765568966339597611040768, 144532330620312198218329419304402944, 144375490787209324148824635315585024⟩, ⟨144601347900338318480080919102226432, 144500464655098572975200080049995776, 144375490787209324148824635315585024, 144226426296670572000954584898994176⟩⟩,
    ⟨⟨144890658552910169623145015999987712, 144773738418569436392855170235498496, 144632727661579199841070718788829184, 144467626281939459967791661659979776⟩, ⟨144773738418569436392855170235498496, 144665079830765568966339597611040768, 144532330620312198218329419304402944, 144375490787209324148824635315585024⟩, ⟨144632727661579199841070718788829184, 144532330620312198218329419304402944, 144407842956395693274093514137796608, 144259264669829685008363003289010176⟩, ⟨144467626281939459967791661659979776, 144375490787209324148824635315585024, 144259264669829685008363003289010176, 144118947929800542546406765580255232⟩⟩,
    ⟨⟨144710978896087673670875570862292992, 144601347900338318480080919102226432, 144467626281939459967791661659979776, 144309814040891098134007798535553024⟩, ⟨144601347900338318480080919102226432, 144500464655098572975200080049995776, 144375490787209324148824635315585024, 144226426296670572000954584898994176⟩, ⟨144467626281939459967791661659979776, 144375490787209324148824635315585024, 144259264669829685008363003289010176, 144118947929800542546406765580255232⟩, ⟨144309814040891098134007798535553024, 144226426296670572000954584898994176, 144118947929800542546406765580255232, 143987378940281009770364340579336192⟩⟩⟩
  | true, true, false => ⟨⟨⟨132972597465162147202538161594957824, 139281065161292690429060899890266112, 143247349993610284354129426428985344, 144871451962114928977743741211115520⟩, ⟨132491044051125301238468570593099776, 138871384221323518252271877727715328, 142909541527708785964620973105741824, 144605515970281104375515856727179264⟩, ⟨131985400014438951952904373909061632, 138437612658704842753988249882984448, 142547642439157784253617914100318208, 144315489355797776451793366561062912⟩, ⟨131455665355103099345845571542843392, 137979750473436663934210016356073472, 142161652727957279221120249412714496, 144001372118664945206576270712766464⟩⟩,
    ⟨⟨132491044051125301238468570593099776, 138871384221323518252271877727715328, 142909541527708785964620973105741824, 144605515970281104375515856727179264⟩, ⟨131993430221988786393402575803121664, 138450436941985926010851589235933184, 142565260798170116326846390912155648, 144337901790541357341386980831789056⟩, ⟨131471725770202768226841975330963456, 138005399039998830447936695061970944, 142196889445981943367577203036389376, 144046196988152106985763499254218752⟩, ⟨130925930695767246738786769176625152, 137536270515362231563527195205828608, 141804427471144267086813409478443008, 143730401563113353308645411994468352⟩⟩,
    ⟨⟨131985400014438951952904373909061632, 138437612658704842753988249882984448, 142547642439157784253617914100318208, 144315489355797776451793366561062912⟩, ⟨131471725770202768226841975330963456, 138005399039998830447936695061970944, 142196889445981943367577203036389376, 144046196988152106985763499254218752⟩, ⟨130933960903317081179284971070685184, 137549094798643314820390534558777344, 141822045830156599160041886290280448, 143752813997856934198239026265194496⟩, ⟨130372105413781890810233361128226816, 137068699934638295871349768373403648, 141423111591681751631011963861991424, 143435340384912258089219947593990144⟩⟩,
    ⟨⟨131455665355103099345845571542843392, 137979750473436663934210016356073472, 142161652727957279221120249412714496, 144001372118664945206576270712766464⟩, ⟨130925930695767246738786769176625152, 137536270515362231563527195205828608, 141804427471144267086813409478443008, 143730401563113353308645411994468352⟩, ⟨130372105413781890810233361128226816, 137068699934638295871349768373403648, 141423111591681751631011963861991424, 143435340384912258089219947593990144⟩, ⟨129794189509147031560185347397648384, 136577038731264856857677735858798592, 141017705089569732853715912563359744, 143116188584061659548299877511331840⟩⟩⟩
  | true, false, true => ⟨⟨⟨132972597465162147202538161594957824, 132491044051125301238468570593099776, 131985400014438951952904373909061632, 131455665355103099345845571542843392⟩, ⟨139281065161292690429060899890266112, 138871384221323518252271877727715328, 138437612658704842753988249882984448, 137979750473436663934210016356073472⟩, ⟨143247349993610284354129426428985344, 142909541527708785964620973105741824, 142547642439157784253617914100318208, 142161652727957279221120249412714496⟩, ⟨144871451962114928977743741211115520, 144605515970281104375515856727179264, 144315489355797776451793366561062912, 144001372118664945206576270712766464⟩⟩,
    ⟨⟨132491044051125301238468570593099776, 131993430221988786393402575803121664, 131471725770202768226841975330963456, 130925930695767246738786769176625152⟩, ⟨138871384221323518252271877727715328, 138450436941985926010851589235933184, 138005399039998830447936695061970944, 137536270515362231563527195205828608⟩, ⟨142909541527708785964620973105741824, 142565260798170116326846390912155648, 142196889445981943367577203036389376, 141804427471144267086813409478443008⟩, ⟨144605515970281104375515856727179264, 144337901790541357341386980831789056, 144046196988152106985763499254218752, 143730401563113353308645411994468352⟩⟩,
    ⟨⟨131985400014438951952904373909061632, 131471725770202768226841975330963456, 130933960903317081179284971070685184, 130372105413781890810233361128226816⟩, ⟨138437612658704842753988249882984448, 138005399039998830447936695061970944, 137549094798643314820390534558777344, 137068699934638295871349768373403648⟩, ⟨142547642439157784253617914100318208, 142196889445981943367577203036389376, 141822045830156599160041886290280448, 141423111591681751631011963861991424⟩, ⟨144315489355797776451793366561062912, 144046196988152106985763499254218752, 143752813997856934198239026265194496, 143435340384912258089219947593990144⟩⟩,
    ⟨⟨131455665355103099345845571542843392, 130925930695767246738786769176625152, 130372105413781890810233361128226816, 129794189509147031560185347397648384⟩, ⟨137979750473436663934210016356073472, 137536270515362231563527195205828608, 137068699934638295871349768373403648, 136577038731264856857677735858798592⟩, ⟨142161652727957279221120249412714496, 141804427471144267086813409478443008, 141423111591681751631011963861991424, 141017705089569732853715912563359744⟩, ⟨144001372118664945206576270712766464, 143730401563113353308645411994468352, 143435340384912258089219947593990144, 143116188584061659548299877511331840⟩⟩⟩
  | true, false, false => ⟨⟨⟨137578558125000214448897381508317184, 140435408215703359262066995303022592, 140950075442593554773782397341138944, 139122559805670800984043587622666240⟩, ⟨140435408215703359262066995303022592, 144000936357159803676702002921865216, 145224281634803298789882798784118784, 144105444048633844601609382889783296⟩, ⟨140950075442593554773782397341138944, 145224281634803298789882798784118784, 147156304963200093504528988470509568, 146746145427783938917720966400311296⟩, ⟨139122559805670800984043587622666240, 144105444048633844601609382889783296, 146746145427783938917720966400311296, 147044663943121083932378338154250240⟩⟩,
    ⟨⟨137868293194177305471388956298838016, 140566784138145005511723061774123008, 140923092218299756250602955492818944, 138937217434641557688028637454925824⟩, ⟨140566784138145005511723061774123008, 144021223750560146708434722899361792, 145133480499162338603692172268011520, 143903554383951581197495409880072192⟩, ⟨140923092218299756250602955492818944, 145133480499162338603692172268011520, 147001685916211971655327177286615040, 146527708469448655405507970548629504⟩, ⟨138937217434641557688028637454925824, 143903554383951581197495409880072192, 146527708469448655405507970548629504, 146809679691132780312066319460597760⟩⟩,
    ⟨⟨138133937640704893172385925407178752, 140674069437937148439884522563043328, 140872018371356454405928907962318848, 138727784440962811070519081605005312⟩, ⟨140674069437937148439884522563043328, 144017420521310986418672837194678272, 145018588740871875096006940069724160, 143677574096619814471886831188180992⟩, ⟨140872018371356454405928907962318848, 145018588740871875096006940069724160, 146822976246574346484630760420540416, 146285180888463868571800369014767616⟩, ⟨138727784440962811070519081605005312, 143677574096619814471886831188180992, 146285180888463868571800369014767616, 146550604816494973370259695084765184⟩⟩,
    ⟨⟨138375491464582977551888288833339392, 140757264115079788046551377669783552, 140796853901763649239760254749638656, 138494260824634561131514920072904704⟩, ⟨140757264115079788046551377669783552, 143989526669412322807416345807814656, 144879606359931908266827102189256704, 143427503186638544424783646814109696⟩, ⟨140796853901763649239760254749638656, 144879606359931908266827102189256704, 146620175954287217992439737872285696, 146018562684829578416598161798725632⟩, ⟨138494260824634561131514920072904704, 143427503186638544424783646814109696, 146018562684829578416598161798725632, 146267439319207663106958465026752512⟩⟩⟩
  | false, true, true => ⟨⟨⟨132972597465162147202538161594957824, 132491044051125301238468570593099776, 131985400014438951952904373909061632, 131455665355103099345845571542843392⟩, ⟨132491044051125301238468570593099776, 131993430221988786393402575803121664, 131471725770202768226841975330963456, 130925930695767246738786769176625152⟩, ⟨131985400014438951952904373909061632, 131471725770202768226841975330963456, 130933960903317081179284971070685184, 130372105413781890810233361128226816⟩, ⟨131455665355103099345845571542843392, 130925930695767246738786769176625152, 130372105413781890810233361128226816, 129794189509147031560185347397648384⟩⟩,
    ⟨⟨139281065161292690429060899890266112, 138871384221323518252271877727715328, 138437612658704842753988249882984448, 137979750473436663934210016356073472⟩, ⟨138871384221323518252271877727715328, 138450436941985926010851589235933184, 138005399039998830447936695061970944, 137536270515362231563527195205828608⟩, ⟨138437612658704842753988249882984448, 138005399039998830447936695061970944, 137549094798643314820390534558777344, 137068699934638295871349768373403648⟩, ⟨137979750473436663934210016356073472, 137536270515362231563527195205828608, 137068699934638295871349768373403648, 136577038731264856857677735858798592⟩⟩,
    ⟨⟨143247349993610284354129426428985344, 142909541527708785964620973105741824, 142547642439157784253617914100318208, 142161652727957279221120249412714496⟩, ⟨142909541527708785964620973105741824, 142565260798170116326846390912155648, 142196889445981943367577203036389376, 141804427471144267086813409478443008⟩, ⟨142547642439157784253617914100318208, 142196889445981943367577203036389376, 141822045830156599160041886290280448, 141423111591681751631011963861991424⟩, ⟨142161652727957279221120249412714496, 141804427471144267086813409478443008, 141423111591681751631011963861991424, 141017705089569732853715912563359744⟩⟩,
    ⟨⟨144871451962114928977743741211115520, 144605515970281104375515856727179264, 144315489355797776451793366561062912, 144001372118664945206576270712766464⟩, ⟨144605515970281104375515856727179264, 144337901790541357341386980831789056, 144046196988152106985763499254218752, 143730401563113353308645411994468352⟩, ⟨144315489355797776451793366561062912, 144046196988152106985763499254218752, 143752813997856934198239026265194496, 143435340384912258089219947593990144⟩, ⟨144001372118664945206576270712766464, 143730401563113353308645411994468352, 143435340384912258089219947593990144, 143116188584061659548299877511331840⟩⟩⟩
  | false, true, false => ⟨⟨⟨137578558125000214448897381508317184, 140435408215703359262066995303022592, 140950075442593554773782397341138944, 139122559805670800984043587622666240⟩, ⟨137868293194177305471388956298838016, 140566784138145005511723061774123008, 140923092218299756250602955492818944, 138937217434641557688028637454925824⟩, ⟨138133937640704893172385925407178752, 140674069437937148439884522563043328, 140872018371356454405928907962318848, 138727784440962811070519081605005312⟩, ⟨138375491464582977551888288833339392, 140757264115079788046551377669783552, 140796853901763649239760254749638656, 138494260824634561131514920072904704⟩⟩,
    ⟨⟨140435408215703359262066995303022592, 144000936357159803676702002921865216, 145224281634803298789882798784118784, 144105444048633844601609382889783296⟩, ⟨140566784138145005511723061774123008, 144021223750560146708434722899361792, 145133480499162338603692172268011520, 143903554383951581197495409880072192⟩, ⟨140674069437937148439884522563043328, 144017420521310986418672837194678272, 145018588740871875096006940069724160, 143677574096619814471886831188180992⟩, ⟨140757264115079788046551377669783552, 143989526669412322807416345807814656, 144879606359931908266827102189256704, 143427503186638544424783646814109696⟩⟩,
    ⟨⟨140950075442593554773782397341138944, 145224281634803298789882798784118784, 147156304963200093504528988470509568, 146746145427783938917720966400311296⟩, ⟨140923092218299756250602955492818944, 145133480499162338603692172268011520, 147001685916211971655327177286615040, 146527708469448655405507970548629504⟩, ⟨140872018371356454405928907962318848, 145018588740871875096006940069724160, 146822976246574346484630760420540416, 146285180888463868571800369014767616⟩, ⟨140796853901763649239760254749638656, 144879606359931908266827102189256704, 146620175954287217992439737872285696, 146018562684829578416598161798725632⟩⟩,
    ⟨⟨139122559805670800984043587622666240, 144105444048633844601609382889783296, 146746145427783938917720966400311296, 147044663943121083932378338154250240⟩, ⟨138937217434641557688028637454925824, 143903554383951581197495409880072192, 146527708469448655405507970548629504, 146809679691132780312066319460597760⟩, ⟨138727784440962811070519081605005312, 143677574096619814471886831188180992, 146285180888463868571800369014767616, 146550604816494973370259695084765184⟩, ⟨138494260824634561131514920072904704, 143427503186638544424783646814109696, 146018562684829578416598161798725632, 146267439319207663106958465026752512⟩⟩⟩
  | false, false, true => ⟨⟨⟨137578558125000214448897381508317184, 137868293194177305471388956298838016, 138133937640704893172385925407178752, 138375491464582977551888288833339392⟩, ⟨140435408215703359262066995303022592, 140566784138145005511723061774123008, 140674069437937148439884522563043328, 140757264115079788046551377669783552⟩, ⟨140950075442593554773782397341138944, 140923092218299756250602955492818944, 140872018371356454405928907962318848, 140796853901763649239760254749638656⟩, ⟨139122559805670800984043587622666240, 138937217434641557688028637454925824, 138727784440962811070519081605005312, 138494260824634561131514920072904704⟩⟩,
    ⟨⟨140435408215703359262066995303022592, 140566784138145005511723061774123008, 140674069437937148439884522563043328, 140757264115079788046551377669783552⟩, ⟨144000936357159803676702002921865216, 144021223750560146708434722899361792, 144017420521310986418672837194678272, 143989526669412322807416345807814656⟩, ⟨145224281634803298789882798784118784, 145133480499162338603692172268011520, 145018588740871875096006940069724160, 144879606359931908266827102189256704⟩, ⟨144105444048633844601609382889783296, 143903554383951581197495409880072192, 143677574096619814471886831188180992, 143427503186638544424783646814109696⟩⟩,
    ⟨⟨140950075442593554773782397341138944, 140923092218299756250602955492818944, 140872018371356454405928907962318848, 140796853901763649239760254749638656⟩, ⟨145224281634803298789882798784118784, 145133480499162338603692172268011520, 145018588740871875096006940069724160, 144879606359931908266827102189256704⟩, ⟨147156304963200093504528988470509568, 147001685916211971655327177286615040, 146822976246574346484630760420540416, 146620175954287217992439737872285696⟩, ⟨146746145427783938917720966400311296, 146527708469448655405507970548629504, 146285180888463868571800369014767616, 146018562684829578416598161798725632⟩⟩,
    ⟨⟨139122559805670800984043587622666240, 138937217434641557688028637454925824, 138727784440962811070519081605005312, 138494260824634561131514920072904704⟩, ⟨144105444048633844601609382889783296, 143903554383951581197495409880072192, 143677574096619814471886831188180992, 143427503186638544424783646814109696⟩, ⟨146746145427783938917720966400311296, 146527708469448655405507970548629504, 146285180888463868571800369014767616, 146018562684829578416598161798725632⟩, ⟨147044663943121083932378338154250240, 146809679691132780312066319460597760, 146550604816494973370259695084765184, 146267439319207663106958465026752512⟩⟩⟩
  | false, false, false => ⟨⟨⟨105144011385330259477742550666706944, 115605931789013836728294842220675072, 123725669328884464677392922018054144, 129503224004942143325036790058844160⟩, ⟨115605931789013836728294842220675072, 124506396950155447777877659270250496, 131064679247484109526006264563236864, 135280778680999821972680658099634176⟩, ⟨123725669328884464677392922018054144, 131064679247484109526006264563236864, 136061506302270805073165395351830528, 138716150493244551318870314383835136⟩, ⟨129503224004942143325036790058844160, 135280778680999821972680658099634176, 138716150493244551318870314383835136, 139809339441676331363605758911447040⟩⟩,
    ⟨⟨115605931789013836728294842220675072, 124506396950155447777877659270250496, 131064679247484109526006264563236864, 135280778680999821972680658099634176⟩, ⟨124506396950155447777877659270250496, 132311505324943563657184038313000960, 137774430835918730235036205599162368, 140895173483080947511434161128734720⟩, ⟨131064679247484109526006264563236864, 137774430835918730235036205599162368, 142141999560540401642611934878498816, 144167385421349123748733452401246208⟩, ⟨135280778680999821972680658099634176, 140895173483080947511434161128734720, 144167385421349123748733452401246208, 145097414495804350684578531917168640⟩⟩,
    ⟨⟨123725669328884464677392922018054144, 131064679247484109526006264563236864, 136061506302270805073165395351830528, 138716150493244551318870314383835136⟩, ⟨131064679247484109526006264563236864, 137774430835918730235036205599162368, 142141999560540401642611934878498816, 144167385421349123748733452401246208⟩, ⟨136061506302270805073165395351830528, 142141999560540401642611934878498816, 145880309954997048910604262648578048, 147276437485640746877142378662068224⟩, ⟨138716150493244551318870314383835136, 144167385421349123748733452401246208, 147276437485640746877142378662068224, 148043306686119420704097093166301184⟩⟩,
    ⟨⟨129503224004942143325036790058844160, 135280778680999821972680658099634176, 138716150493244551318870314383835136, 139809339441676331363605758911447040⟩, ⟨135280778680999821972680658099634176, 140895173483080947511434161128734720, 144167385421349123748733452401246208, 145097414495804350684578531917168640⟩, ⟨138716150493244551318870314383835136, 144167385421349123748733452401246208, 147276437485640746877142378662068224, 148043306686119420704097093166301184⟩, ⟨139809339441676331363605758911447040, 145097414495804350684578531917168640, 148043306686119420704097093166301184, 148647016012621541422161442658844672⟩⟩⟩

deriving instance DecidableEq for V

lemma dT_eq : ∀ b₁ b₂ b₃, dT b₁ b₂ b₃ = sh dsh (bxF b₁ b₂ b₃ detP) := by decide +kernel

/-- The check for one triangle. -/
def boxOK (b₁ b₂ b₃ : Bool) (u : ℤ) (p : P3) (T : Tr) : Bool :=
  let v := Int.add (Int.mul scl u) (Int.ofNat psh)
  decide (0 ≤ v) && chkN (Int.toNat v) dsh (sh psh (bxF b₁ b₂ b₃ p)) (dT b₁ b₂ b₃) T

theorem box_sound {b₁ b₂ b₃ : Bool} {u : ℤ} {p : P3} {T : Tr} (h : boxOK b₁ b₂ b₃ u p T = true)
    {x y z : ℝ} (hx : ((lo b₁ : ℤ) : ℝ) ≤ x * ((4096 : ℤ) : ℝ) ∧ x * ((4096 : ℤ) : ℝ) ≤ ((hi b₁ : ℤ) : ℝ))
    (hy : ((lo b₂ : ℤ) : ℝ) ≤ y * ((4096 : ℤ) : ℝ) ∧ y * ((4096 : ℤ) : ℝ) ≤ ((hi b₂ : ℤ) : ℝ))
    (hz : ((lo b₃ : ℤ) : ℝ) ≤ z * ((4096 : ℤ) : ℝ) ∧ z * ((4096 : ℤ) : ℝ) ≤ ((hi b₃ : ℤ) : ℝ))
    (hd : 0 ≤ 1 + 2 * x * y * z - x ^ 2 - y ^ 2 - z ^ 2) : m3 x y z p ≤ u := by
  obtain ⟨s₁, a1, b1', e1⟩ := param (by norm_num) (lohi b₁) hx.1 hx.2
  obtain ⟨s₂, a2, b2', e2⟩ := param (by norm_num) (lohi b₂) hy.1 hy.2
  obtain ⟨s₃, a3, b3', e3⟩ := param (by norm_num) (lohi b₃) hz.1 hz.2
  simp only [boxOK, Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨hv, hc⟩ := h
  rw [dT_eq, bxF_eq, bxF_eq] at hc
  have k1 := sh_le dsh (bx b₁ b₂ b₃ detP) a1 b1' a2 b2' a3 b3'
  have k2 := sh_le psh (bx b₁ b₂ b₃ p) a1 b1' a2 b2' a3 b3'
  have q : ∀ r, b3 s₁ s₂ s₃ (bx b₁ b₂ b₃ r) = 27 * ((4096 : ℤ) : ℝ) ^ 9 * m3 x y z r :=
    fun r => box_eq _ _ _ _ _ _ _ r x y z _ _ _ e1 e2 e3
  rw [q, detP_eq] at k1
  rw [q] at k2
  have := chkN_sound T hc a1 b1' a2 b2' a3 b3' (by
    refine le_trans ?_ k1
    have : (0:ℝ) ≤ 27 * ((4096 : ℤ) : ℝ) ^ 9 * (1 + 2 * x * y * z - x ^ 2 - y ^ 2 - z ^ 2) := by
      positivity
    linarith)
  have hv' : ((Int.toNat (Int.add (Int.mul scl u) (Int.ofNat psh)) : ℕ) : ℝ)
      = ((scl : ℤ) : ℝ) * u + psh := by
    have e : ((Int.toNat (Int.add (Int.mul scl u) (Int.ofNat psh)) : ℕ) : ℤ) = scl * u + psh :=
      Int.toNat_of_nonneg hv
    exact_mod_cast e
  rw [hv'] at this
  have hs : ((scl : ℤ) : ℝ) = 27 * ((4096 : ℤ) : ℝ) ^ 9 := by norm_num [scl]
  rw [hs] at this
  have k3 := le_trans k2 this
  exact le_of_mul_le_mul_left (le_of_add_le_add_right k3) (by norm_num : (0:ℝ) < 27 * ((4096 : ℤ) : ℝ) ^ 9)

end LJ.Dirs

end

section
/- Source module LJLean.Role -/


/-! # The three-point polynomials attached to one triangle -/

namespace LJ.Dirs

def roleA (A00 A01 A10 A11 B00 B01 B10 B11 : ℤ) : P3 :=
  ⟨⟨⟨(-B00), (A00), (2 * B00), 0⟩,
    ⟨(-B01), (A01), (2 * B01), 0⟩,
    ⟨(B00), 0, 0, 0⟩,
    ⟨(B01), 0, 0, 0⟩⟩,
   ⟨⟨(-B10), (A10), (2 * B10), 0⟩,
    ⟨(-A00) + (-B11), (A11) + (-4 * B00), (2 * B11), 0⟩,
    ⟨(-A01) + (B10), (-4 * B01), 0, 0⟩,
    ⟨(B11), 0, 0, 0⟩⟩,
   ⟨⟨(B00), 0, 0, 0⟩,
    ⟨(-A10) + (B01), (-4 * B10), 0, 0⟩,
    ⟨(-A11) + (B00), (-4 * B11), 0, 0⟩,
    ⟨(B01), 0, 0, 0⟩⟩,
   ⟨⟨(B10), 0, 0, 0⟩,
    ⟨(B11), 0, 0, 0⟩,
    ⟨(B10), 0, 0, 0⟩,
    ⟨(B11), 0, 0, 0⟩⟩⟩

def roleB (A00 A01 A10 A11 B00 B01 B10 B11 : ℤ) : P3 :=
  ⟨⟨⟨(-B00), (-B01), (B00), (B01)⟩,
    ⟨(A00), (A01), 0, 0⟩,
    ⟨(2 * B00), (2 * B01), 0, 0⟩,
    ⟨0, 0, 0, 0⟩⟩,
   ⟨⟨(-B10), (-A00) + (-B11), (-A01) + (B10), (B11)⟩,
    ⟨(A10), (A11) + (-4 * B00), (-4 * B01), 0⟩,
    ⟨(2 * B10), (2 * B11), 0, 0⟩,
    ⟨0, 0, 0, 0⟩⟩,
   ⟨⟨(B00), (-A10) + (B01), (-A11) + (B00), (B01)⟩,
    ⟨0, (-4 * B10), (-4 * B11), 0⟩,
    ⟨0, 0, 0, 0⟩,
    ⟨0, 0, 0, 0⟩⟩,
   ⟨⟨(B10), (B11), (B10), (B11)⟩,
    ⟨0, 0, 0, 0⟩,
    ⟨0, 0, 0, 0⟩,
    ⟨0, 0, 0, 0⟩⟩⟩

def roleC (A00 A01 A10 A11 B00 B01 B10 B11 : ℤ) : P3 :=
  ⟨⟨⟨(-B00), (-B01), (B00), (B01)⟩,
    ⟨(-B10), (-A00) + (-B11), (-A01) + (B10), (B11)⟩,
    ⟨(B00), (-A10) + (B01), (-A11) + (B00), (B01)⟩,
    ⟨(B10), (B11), (B10), (B11)⟩⟩,
   ⟨⟨(A00), (A01), 0, 0⟩,
    ⟨(A10), (A11) + (-4 * B00), (-4 * B01), 0⟩,
    ⟨0, (-4 * B10), (-4 * B11), 0⟩,
    ⟨0, 0, 0, 0⟩⟩,
   ⟨⟨(2 * B00), (2 * B01), 0, 0⟩,
    ⟨(2 * B10), (2 * B11), 0, 0⟩,
    ⟨0, 0, 0, 0⟩,
    ⟨0, 0, 0, 0⟩⟩,
   ⟨⟨0, 0, 0, 0⟩,
    ⟨0, 0, 0, 0⟩,
    ⟨0, 0, 0, 0⟩,
    ⟨0, 0, 0, 0⟩⟩⟩

/-- Contribution of one pivot, as a function of the three inner products. -/
def form (A00 A01 A10 A11 B00 B01 B10 B11 : ℤ) (u v w : ℝ) : ℝ :=
  (A00 + A10 * u + A01 * v + A11 * u * v) * (w - u * v)
      + (B00 + B10 * u + B01 * v + B11 * u * v) * (2 * (w - u * v) ^ 2 - (1 - u ^ 2) * (1 - v ^ 2))

lemma roleA_eq (A00 A01 A10 A11 B00 B01 B10 B11 : ℤ) (x y z : ℝ) :
    m3 x y z (roleA A00 A01 A10 A11 B00 B01 B10 B11)
      = form A00 A01 A10 A11 B00 B01 B10 B11 x y z := by
  simp only [m3, m2, m1, mo, roleA, form]; push_cast; ring

lemma roleB_eq (A00 A01 A10 A11 B00 B01 B10 B11 : ℤ) (x y z : ℝ) :
    m3 x y z (roleB A00 A01 A10 A11 B00 B01 B10 B11)
      = form A00 A01 A10 A11 B00 B01 B10 B11 x z y := by
  simp only [m3, m2, m1, mo, roleB, form]; push_cast; ring

lemma roleC_eq (A00 A01 A10 A11 B00 B01 B10 B11 : ℤ) (x y z : ℝ) :
    m3 x y z (roleC A00 A01 A10 A11 B00 B01 B10 B11)
      = form A00 A01 A10 A11 B00 B01 B10 B11 y z x := by
  simp only [m3, m2, m1, mo, roleC, form]; push_cast; ring

end LJ.Dirs

end

section
/- Source module LJLean.Cert -/





/-!
# Three-point certificates excluding a pattern of near and far directions

A pattern prescribes for every pair of `k` unit vectors whether their inner product lies in
`[1859/4096, 2231/4096]` (near) or is at most `-428/4096` (far). A certificate consists of integer
data. `Cert.ok` is the program run by the kernel and `Cert.sound` shows that the pattern cannot be
realised.
-/

open Finset

namespace LJ.Dirs

def dot : List ℤ → List ℤ → ℤ
  | a :: l, b :: m => a * b + dot l m
  | _, _ => 0

lemma dot_comm (l m : List ℤ) : dot l m = dot m l := by
  induction l generalizing m with
  | nil => cases m <;> simp [dot]
  | cons a l ih => cases m with
    | nil => simp [dot]
    | cons b m => simp [dot, ih m]; ring

lemma dot_eq (l m : List ℤ) {n : ℕ} (hl : l.length ≤ n) :
    dot l m = ∑ s ∈ range n, l.getD s 0 * m.getD s 0 := by
  induction l generalizing m n with
  | nil => cases m <;> simp [dot]
  | cons a l ih => cases m with
    | nil => simp [dot]
    | cons b m =>
      obtain ⟨n, rfl⟩ : ∃ n', n = n' + 1 := ⟨n - 1, by simp at hl; omega⟩
      rw [dot, Finset.sum_range_succ', ih m (by simpa using hl)]
      simp; ring

/-- A matrix of inner products of integer vectors is positive semidefinite against every
positive semidefinite kernel. -/
lemma dot_psd (k : ℕ) (R S : ℕ → List ℤ) (u : ℕ → ℝ) (X : ℕ → ℕ → ℝ)
    (hX : ∀ w : ℕ → ℝ, 0 ≤ ∑ i ∈ range k, ∑ j ∈ range k, w i * w j * X i j) :
    0 ≤ ∑ i ∈ range k, ∑ j ∈ range k, (dot (R i) (R j) + dot (S i) (R j) * u i
      + dot (R i) (S j) * u j + dot (S i) (S j) * u i * u j) * X i j := by
  obtain ⟨n, hn⟩ : ∃ n, ∀ i ∈ range k, (R i).length ≤ n ∧ (S i).length ≤ n := by
    refine ⟨∑ i ∈ range k, ((R i).length + (S i).length), fun i hi => ?_⟩
    have : (R i).length + (S i).length ≤ ∑ i ∈ range k, ((R i).length + (S i).length) :=
      Finset.single_le_sum (f := fun i => (R i).length + (S i).length)
        (fun _ _ => Nat.zero_le _) hi
    omega
  have : ∑ i ∈ range k, ∑ j ∈ range k, ((dot (R i) (R j) : ℝ) + dot (S i) (R j) * u i
      + dot (R i) (S j) * u j + dot (S i) (S j) * u i * u j) * X i j
      = ∑ s ∈ range n, ∑ i ∈ range k, ∑ j ∈ range k,
        (((R i).getD s 0 : ℝ) + (S i).getD s 0 * u i) * ((R j).getD s 0 + (S j).getD s 0 * u j)
          * X i j := by
    rw [Finset.sum_comm (s := range n)]
    refine sum_congr rfl fun i hi => ?_
    rw [Finset.sum_comm (s := range n)]
    refine sum_congr rfl fun j _ => ?_
    rw [dot_eq (R i) (R j) (hn i hi).1, dot_eq (S i) (R j) (hn i hi).2,
      dot_eq (R i) (S j) (hn i hi).1, dot_eq (S i) (S j) (hn i hi).2]
    push_cast
    simp only [Finset.sum_mul, ← Finset.sum_add_distrib]
    refine sum_congr rfl fun s _ => ?_
    ring
  rw [this]
  exact Finset.sum_nonneg fun s _ => hX _

/-- Data for a triangle `a < b < c`: bound, subdivision tree, and the polynomials moved between
the triangle and its edges `ab`, `ac`, `bc`. -/
structure TData where
  u : ℤ
  tree : Tr
  s1 : V ℤ
  s2 : V ℤ
  s3 : V ℤ

structure Cert where
  k : ℕ
  rows : List ℕ
  /-- factors of the matrices for `K₁`: pivot, index, power of the inner product -/
  g1 : List (List (List ℤ × List ℤ))
  g2 : List (List (List ℤ × List ℤ))
  q0 : List (List ℤ)
  q1 : List (List ℤ)
  tri : List (List (List TData))
  pr : List (List (ℤ × List (ℤ × ℤ)))

def V0 : V ℤ := ⟨0, 0, 0, 0⟩
def TD0 : TData := ⟨0, .L 0, V0, V0, V0⟩

def sumN : ℕ → (ℕ → ℤ) → ℤ
  | 0, _ => 0
  | n + 1, f => sumN n f + f n

def allN : ℕ → (ℕ → Bool) → Bool
  | 0, _ => true
  | n + 1, f => allN n f && f n

lemma sumN_eq (n : ℕ) (f : ℕ → ℤ) : ((sumN n f : ℤ) : ℝ) = ∑ i ∈ range n, (f i : ℝ) := by
  induction n with
  | zero => simp [sumN]
  | succ n ih => rw [sumN, Finset.sum_range_succ, ← ih]; push_cast; rfl

lemma allN_eq {n : ℕ} {f : ℕ → Bool} (h : allN n f = true) : ∀ i < n, f i = true := by
  induction n with
  | zero => simp
  | succ n ih =>
    simp only [allN, Bool.and_eq_true] at h
    intro i hi
    rcases Nat.lt_succ_iff_lt_or_eq.1 hi with h' | rfl
    · exact ih h.1 i h'
    · exact h.2

/-- `p ≥ 0` on `[A/C, h/4096]`, checked on consecutive pieces. -/
def seg (p : List ℤ) (h A C : ℤ) : List (ℤ × ℤ) → Bool
  | [] => decide (h * C < A * 4096)
  | (B, E) :: l => decide (0 < C) && decide (0 < E) && testIv p A C B E && seg p h B E l

lemma seg_sound {p : List ℤ} {h : ℤ} {l : List (ℤ × ℤ)} {A C : ℤ} (hh : seg p h A C l = true)
    (hC : 0 < C) {x : ℝ} (hA : (A:ℝ) ≤ x * C) (hx : x * 4096 ≤ h) : 0 ≤ ev p x := by
  induction l generalizing A C with
  | nil =>
    simp only [seg, decide_eq_true_eq] at hh
    have h1 : (h:ℝ) * C < A * 4096 := by exact_mod_cast hh
    have h2 : (0:ℝ) < C := by exact_mod_cast hC
    nlinarith
  | cons be l ih =>
    obtain ⟨B, E⟩ := be
    simp only [seg, Bool.and_eq_true, decide_eq_true_eq] at hh
    obtain ⟨⟨⟨_, hE⟩, ht⟩, hr⟩ := hh
    by_cases hB : x * E < B
    · exact testIv_sound ht hC hE.le hA hB
    · exact ih hr hE (not_lt.1 hB)

def nearT (t : ℝ) : Prop := (1859:ℝ) ≤ t * 4096 ∧ t * 4096 ≤ 2231
def farT (t : ℝ) : Prop := t * 4096 ≤ -428

namespace Cert
variable (C : Cert)

def adj (i j : ℕ) : Bool := (C.rows.getD i 0).testBit j

def R1 (r i : ℕ) : List ℤ × List ℤ := (C.g1.getD r []).getD i ([], [])
def R2 (r i : ℕ) : List ℤ × List ℤ := (C.g2.getD r []).getD i ([], [])
def TD (a b c : ℕ) : TData := ((C.tri.getD c []).getD b []).getD a TD0
def PD (a b : ℕ) : ℤ × List (ℤ × ℤ) := (C.pr.getD b []).getD a (0, [])

/-- Polynomial moved from the edge `i < j` to the triangle with third vertex `c`. -/
def sig (c i j : ℕ) : V ℤ :=
  if c < i then (C.TD c i j).s3 else if c < j then (C.TD i c j).s2 else (C.TD i j c).s1

def roleW (role : ℤ → ℤ → ℤ → ℤ → ℤ → ℤ → ℤ → ℤ → P3) (g h g' h' : List ℤ × List ℤ) : P3 :=
  role (2 * dot g.1 h.1) (2 * dot g.1 h.2) (2 * dot g.2 h.1) (2 * dot g.2 h.2)
    (2 * dot g'.1 h'.1) (2 * dot g'.1 h'.2) (2 * dot g'.2 h'.1) (2 * dot g'.2 h'.2)

def sP (s1 s2 s3 : V ℤ) : P3 :=
  ⟨⟨⟨s1.a + s2.a + s3.a, s3.b, s3.c, s3.d⟩, ⟨s2.b, 0, 0, 0⟩, ⟨s2.c, 0, 0, 0⟩, ⟨s2.d, 0, 0, 0⟩⟩,
   ⟨⟨s1.b, 0, 0, 0⟩, V0, V0, V0⟩, ⟨⟨s1.c, 0, 0, 0⟩, V0, V0, V0⟩, ⟨⟨s1.d, 0, 0, 0⟩, V0, V0, V0⟩⟩

lemma sP_eq (s1 s2 s3 : V ℤ) (x y z : ℝ) :
    m3 x y z (sP s1 s2 s3) = m1 x s1 + m1 y s2 + m1 z s3 := by
  simp only [m3, m2, m1, mo, sP, V0]; push_cast; ring

def oV3 : Ops P3 := oV oV2

def triP (a b c : ℕ) : P3 :=
  oV3.add (oV3.add (roleW roleA (C.R1 a b) (C.R1 a c) (C.R2 a b) (C.R2 a c))
      (roleW roleB (C.R1 b a) (C.R1 b c) (C.R2 b a) (C.R2 b c)))
    (oV3.add (roleW roleC (C.R1 c a) (C.R1 c b) (C.R2 c a) (C.R2 c b))
      (sP (C.TD a b c).s1 (C.TD a b c).s2 (C.TD a b c).s3))

def triOK (a b c : ℕ) : Bool :=
  boxOK (C.adj a b) (C.adj a c) (C.adj b c) (C.TD a b c).u (C.triP a b c) (C.TD a b c).tree

/-- Terms `f(r,i,i)` for the pivot `r`. -/
def diag (g h : List ℤ × List ℤ) : List ℤ :=
  let a0 := dot g.1 g.1; let a1 := 2 * dot g.1 g.2; let a2 := dot g.2 g.2
  let b0 := dot h.1 h.1; let b1 := 2 * dot h.1 h.2; let b2 := dot h.2 h.2
  [a0 + b0, a1 + b1, a2 - a0 + b2 - 2 * b0, -a1 - 2 * b1, -a2 - 2 * b2 + b0, b1, b2]

def sigS (i j : ℕ) (f : V ℤ → ℤ) : ℤ :=
  sumN C.k fun c => if c = i ∨ c = j then 0 else f (C.sig c i j)

/-- Bound minus the polynomial of the edge `i < j`. -/
def pairP (i j : ℕ) : List ℤ :=
  add [(C.PD i j).1 - 2 * dot (C.q0.getD i []) (C.q0.getD j []) + C.sigS i j V.a,
      -2 * dot (C.q1.getD i []) (C.q1.getD j []) + C.sigS i j V.b, C.sigS i j V.c, C.sigS i j V.d]
    (smul (-1) (add (diag (C.R1 i j) (C.R2 i j)) (diag (C.R1 j i) (C.R2 j i))))

def pairOK (i j : ℕ) : Bool :=
  seg (C.pairP i j) (hi (C.adj i j)) (lo (C.adj i j)) 4096 (C.PD i j).2

def total : ℤ :=
  sumN C.k (fun c => sumN c fun b => sumN b fun a => (C.TD a b c).u)
    + sumN C.k (fun b => sumN b fun a => (C.PD a b).1)
    + sumN C.k fun i => dot (C.q0.getD i []) (C.q0.getD i []) + dot (C.q1.getD i []) (C.q1.getD i [])

def ok : Bool :=
  allN C.k (fun c => allN c fun b => allN b fun a => C.triOK a b c)
    && allN C.k (fun b => allN b fun a => C.pairOK a b) && decide (C.total < 0)

/-- The realisation problem: `k` unit vectors with the prescribed near and far pairs. -/
def Real (x : ℕ → E3) : Prop :=
  (∀ i, ‖x i‖ = 1) ∧ ∀ j < C.k, ∀ i < j,
    if C.adj i j then nearT (t x i j) else farT (t x i j)

noncomputable def f (x : ℕ → E3) (r i j : ℕ) : ℝ :=
  (dot (C.R1 r i).1 (C.R1 r j).1 + dot (C.R1 r i).2 (C.R1 r j).1 * t x r i
      + dot (C.R1 r i).1 (C.R1 r j).2 * t x r j
      + dot (C.R1 r i).2 (C.R1 r j).2 * t x r i * t x r j) * K1 x r i j
  + (dot (C.R2 r i).1 (C.R2 r j).1 + dot (C.R2 r i).2 (C.R2 r j).1 * t x r i
      + dot (C.R2 r i).1 (C.R2 r j).2 * t x r j
      + dot (C.R2 r i).2 (C.R2 r j).2 * t x r i * t x r j) * K2 x r i j

variable {C} {x : ℕ → E3}

lemma bnds (hx : ∀ i, ‖x i‖ = 1) {b : Bool} {i j : ℕ}
    (h : if b then nearT (t x i j) else farT (t x i j)) :
    ((lo b : ℤ) : ℝ) ≤ t x i j * ((4096 : ℤ) : ℝ) ∧ t x i j * ((4096 : ℤ) : ℝ) ≤ ((hi b : ℤ) : ℝ) := by
  cases b
  · simp only [farT, Bool.false_eq_true, ite_false] at h
    have := t_ge hx i j
    simp only [lo, hi, Bool.false_eq_true, ite_false]
    push_cast
    exact ⟨by linarith, h⟩
  · simp only [nearT, ite_true] at h
    simp only [lo, hi, ite_true]
    push_cast
    exact h

lemma f_symm (r i j : ℕ) : C.f x r i j = C.f x r j i := by
  simp only [f, K1, K2, t_comm x j i, dot_comm (C.R1 r j).1, dot_comm (C.R1 r j).2,
    dot_comm (C.R2 r j).1, dot_comm (C.R2 r j).2]
  ring

lemma f_left (hx : ∀ i, ‖x i‖ = 1) (r j : ℕ) : C.f x r r j = 0 := by
  simp only [f, K1, K2, t_self hx]; ring

lemma f_right (hx : ∀ i, ‖x i‖ = 1) (r i : ℕ) : C.f x r i r = 0 := by
  rw [f_symm, f_left hx]

lemma f_nonneg (hx : ∀ i, ‖x i‖ = 1) (r : ℕ) :
    0 ≤ ∑ i ∈ range C.k, ∑ j ∈ range C.k, C.f x r i j := by
  have h1 := dot_psd C.k (fun i => (C.R1 r i).1) (fun i => (C.R1 r i).2) (fun i => t x r i)
    (fun i j => K1 x r i j) (K1_psd hx r _)
  have h2 := dot_psd C.k (fun i => (C.R2 r i).1) (fun i => (C.R2 r i).2) (fun i => t x r i)
    (fun i j => K2 x r i j) (K2_psd hx r _)
  have := add_nonneg h1 h2
  simp only [← Finset.sum_add_distrib] at this
  exact this

lemma tri_eq (a b c : ℕ) : m3 (t x a b) (t x a c) (t x b c) (C.triP a b c)
    = 2 * (C.f x a b c + C.f x b a c + C.f x c a b)
      + (m1 (t x a b) (C.TD a b c).s1 + m1 (t x a c) (C.TD a b c).s2
        + m1 (t x b c) (C.TD a b c).s3) := by
  have hl := (lin_mo (lin_mo (lin_mo lin_Z (t x b c)) (t x a c)) (t x a b)).add
  have hl' : ∀ p q, m3 (t x a b) (t x a c) (t x b c) (oV3.add p q)
      = m3 (t x a b) (t x a c) (t x b c) p + m3 (t x a b) (t x a c) (t x b c) q := hl
  rw [triP, hl', hl', hl', sP_eq, roleW, roleW, roleW, roleA_eq, roleB_eq, roleC_eq]
  simp only [form, f, K1, K2, t_comm x b a, t_comm x c a, t_comm x c b]
  push_cast
  ring

lemma diag_eq (hx : ∀ i, ‖x i‖ = 1) (r i : ℕ) :
    ev (diag (C.R1 r i) (C.R2 r i)) (t x r i) = C.f x r i i := by
  simp only [diag, f, K1, K2, t_self hx, ev, dot_comm (C.R1 r i).2 (C.R1 r i).1,
    dot_comm (C.R2 r i).2 (C.R2 r i).1]
  push_cast
  ring

lemma sigS_eq (i j : ℕ) (f : V ℤ → ℤ) :
    ((C.sigS i j f : ℤ) : ℝ)
      = ∑ c ∈ range C.k, if c = i ∨ c = j then 0 else ((f (C.sig c i j) : ℤ) : ℝ) := by
  rw [sigS, sumN_eq]
  refine sum_congr rfl fun c _ => ?_
  split_ifs <;> simp

/-- The moved polynomials as a function on ordered triples. -/
noncomputable def mv (C : Cert) (x : ℕ → E3) (r i j : ℕ) : ℝ :=
  if i < j ∧ r ≠ i ∧ r ≠ j then m1 (t x i j) (C.sig r i j) else 0

lemma pair_eq (hx : ∀ i, ‖x i‖ = 1) {i j : ℕ} (hij : i < j) :
    ev (C.pairP i j) (t x i j) = (C.PD i j).1
      - 2 * (dot (C.q0.getD i []) (C.q0.getD j []) + dot (C.q1.getD i []) (C.q1.getD j []) * t x i j)
      - (C.f x i j j + C.f x j i i) + ∑ c ∈ range C.k, mv C x c i j := by
  have hs : ∑ c ∈ range C.k, mv C x c i j = C.sigS i j V.a + C.sigS i j V.b * t x i j
      + C.sigS i j V.c * t x i j ^ 2 + C.sigS i j V.d * t x i j ^ 3 := by
    simp only [sigS_eq, Finset.sum_mul, ← Finset.sum_add_distrib]
    refine sum_congr rfl fun c _ => ?_
    by_cases h : c = i ∨ c = j
    · rw [mv, if_neg (by tauto)]; simp [h]
    · rw [mv, if_pos (by tauto)]; simp only [h, ite_false, m1, mo]
  have h2 := diag_eq (C := C) hx j i
  rw [t_comm x j i] at h2
  rw [pairP, ev_add, ev_smul, ev_add, diag_eq hx i j, h2, hs]
  simp only [ev]
  push_cast
  ring

theorem sound (h : C.ok = true) (x : ℕ → E3) (hr : C.Real x) : False := by
  obtain ⟨hx, hl⟩ := hr
  simp only [ok, Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨⟨h3, h2⟩, h0⟩ := h
  have H3 : ∀ c < C.k, ∀ b < c, ∀ a < b, 2 * (C.f x a b c + C.f x b a c + C.f x c a b)
      + (mv C x c a b + mv C x b a c + mv C x a b c) ≤ (C.TD a b c).u := by
    intro c hc b hb a ha
    have hk := allN_eq (allN_eq (allN_eq h3 c hc) b hb) a ha
    have e1 := bnds hx (hl b (hb.trans hc) a ha)
    have e2 := bnds hx (hl c hc a (ha.trans hb))
    have e3 := bnds hx (hl c hc b hb)
    have := box_sound hk e1 e2 e3 (det_nonneg hx a b c)
    rw [tri_eq] at this
    have s1 : mv C x c a b = m1 (t x a b) (C.TD a b c).s1 := by
      rw [mv, if_pos ⟨ha, by omega, by omega⟩, sig, if_neg (by omega), if_neg (by omega)]
    have s2 : mv C x b a c = m1 (t x a c) (C.TD a b c).s2 := by
      rw [mv, if_pos ⟨by omega, by omega, by omega⟩, sig, if_neg (by omega), if_pos (by omega)]
    have s3 : mv C x a b c = m1 (t x b c) (C.TD a b c).s3 := by
      rw [mv, if_pos ⟨by omega, by omega, by omega⟩, sig, if_pos (by omega)]
    rw [s1, s2, s3]; exact this
  have H2 : ∀ b < C.k, ∀ a < b,
      2 * (dot (C.q0.getD a []) (C.q0.getD b []) + dot (C.q1.getD a []) (C.q1.getD b []) * t x a b)
      + (C.f x a b b + C.f x b a a) - ∑ c ∈ range C.k, mv C x c a b ≤ (C.PD a b).1 := by
    intro b hb a ha
    have hk := allN_eq (allN_eq h2 b hb) a ha
    have e1 := bnds hx (hl b hb a ha)
    have := seg_sound hk (by norm_num) e1.1 (by simpa using e1.2)
    rw [pair_eq hx ha] at this
    linarith
  -- the four sums
  have P0 : 0 ≤ ∑ i ∈ range C.k, ∑ j ∈ range C.k, (dot (C.q0.getD i []) (C.q0.getD j []) : ℝ) := by
    have := dot_psd C.k (fun i => C.q0.getD i []) (fun _ => []) (fun _ => 0) (fun _ _ => 1)
      (fun w => by simpa using sq_sum (range C.k) w)
    simpa using this
  have P1 : 0 ≤ ∑ i ∈ range C.k, ∑ j ∈ range C.k,
      (dot (C.q1.getD i []) (C.q1.getD j []) : ℝ) * t x i j := by
    have := dot_psd C.k (fun i => C.q1.getD i []) (fun _ => []) (fun _ => 0) (fun i j => t x i j)
      (fun w => gram (range C.k) w)
    simpa using this
  have P2 : 0 ≤ ∑ r ∈ range C.k, ∑ i ∈ range C.k, ∑ j ∈ range C.k, C.f x r i j :=
    Finset.sum_nonneg fun r _ => f_nonneg hx r
  have M : ∑ r ∈ range C.k, ∑ i ∈ range C.k, ∑ j ∈ range C.k, mv C x r i j
      = T2 C.k fun a b => ∑ c ∈ range C.k, mv C x c a b := by
    rw [Finset.sum_comm]
    have : ∀ i ∈ range C.k, ∑ r ∈ range C.k, ∑ j ∈ range C.k, mv C x r i j
        = ∑ j ∈ range C.k, ∑ r ∈ range C.k, mv C x r i j := fun i _ => Finset.sum_comm
    rw [Finset.sum_congr rfl this, two]
    have z1 : ∑ i ∈ range C.k, ∑ r ∈ range C.k, mv C x r i i = 0 :=
      Finset.sum_eq_zero fun i _ => Finset.sum_eq_zero fun r _ => by simp [mv]
    rw [z1, add_zero]
    refine sum_congr rfl fun b _ => sum_congr rfl fun a ha => ?_
    have hab := mem_range.1 ha
    have : ∑ r ∈ range C.k, mv C x r b a = 0 :=
      Finset.sum_eq_zero fun r _ => by rw [mv, if_neg (by omega)]
    beta_reduce
    rw [this, add_zero]
  rw [three] at M P2
  have M1 : T2 C.k (fun a b => mv C x a b b + mv C x b a b + mv C x b b a + mv C x b a a
      + mv C x a b a + mv C x a a b) = 0 :=
    Finset.sum_eq_zero fun b _ => Finset.sum_eq_zero fun a _ => by simp [mv]
  have M2 : ∑ i ∈ range C.k, mv C x i i i = 0 := Finset.sum_eq_zero fun i _ => by simp [mv]
  rw [M1, M2, add_zero, add_zero] at M
  have M3 : T3 C.k (fun a b c => mv C x a b c + mv C x a c b + mv C x b a c + mv C x b c a
      + mv C x c a b + mv C x c b a)
      = T3 C.k (fun a b c => mv C x c a b + mv C x b a c + mv C x a b c) := by
    refine sum_congr rfl fun c _ => sum_congr rfl fun b hb => sum_congr rfl fun a ha => ?_
    have hb := mem_range.1 hb
    have ha := mem_range.1 ha
    have n1 : mv C x a c b = 0 := by rw [mv, if_neg (by omega)]
    have n2 : mv C x b c a = 0 := by rw [mv, if_neg (by omega)]
    have n3 : mv C x c b a = 0 := by rw [mv, if_neg (by omega)]
    beta_reduce; rw [n1, n2, n3]; ring
  rw [M3] at M
  have F1 : T3 C.k (fun a b c => C.f x a b c + C.f x a c b + C.f x b a c + C.f x b c a
      + C.f x c a b + C.f x c b a)
      = T3 C.k (fun a b c => 2 * (C.f x a b c + C.f x b a c + C.f x c a b)) := by
    refine sum_congr rfl fun c _ => sum_congr rfl fun b _ => sum_congr rfl fun a _ => ?_
    beta_reduce; rw [f_symm a c b, f_symm b c a, f_symm c b a]; ring
  have F2 : T2 C.k (fun a b => C.f x a b b + C.f x b a b + C.f x b b a + C.f x b a a
      + C.f x a b a + C.f x a a b) = T2 C.k (fun a b => C.f x a b b + C.f x b a a) := by
    refine sum_congr rfl fun b _ => sum_congr rfl fun a _ => ?_
    beta_reduce; rw [f_right hx b a, f_left hx b a, f_right hx a b, f_left hx a b]; ring
  have F3 : ∑ i ∈ range C.k, C.f x i i i = 0 := Finset.sum_eq_zero fun i _ => f_left hx i i
  rw [F1, F2, F3, add_zero] at P2
  have P01 := add_nonneg P0 P1
  simp only [← Finset.sum_add_distrib] at P01
  rw [two] at P01
  have S3 : T3 C.k (fun a b c => 2 * (C.f x a b c + C.f x b a c + C.f x c a b))
      + T3 C.k (fun a b c => mv C x c a b + mv C x b a c + mv C x a b c)
      ≤ T3 C.k (fun a b c => ((C.TD a b c).u : ℝ)) := by
    simp only [T3, ← Finset.sum_add_distrib]
    refine sum_le_sum fun c hc => sum_le_sum fun b hb => sum_le_sum fun a ha => ?_
    exact H3 c (mem_range.1 hc) b (mem_range.1 hb) a (mem_range.1 ha)
  have S2 : T2 C.k (fun a b =>
        ((dot (C.q0.getD a []) (C.q0.getD b []) : ℝ) + dot (C.q1.getD a []) (C.q1.getD b []) * t x a b
        + (dot (C.q0.getD b []) (C.q0.getD a []) + dot (C.q1.getD b []) (C.q1.getD a []) * t x b a)))
      + T2 C.k (fun a b => C.f x a b b + C.f x b a a)
      - T2 C.k (fun a b => ∑ c ∈ range C.k, mv C x c a b)
      ≤ T2 C.k (fun a b => ((C.PD a b).1 : ℝ)) := by
    simp only [T2, ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]
    refine sum_le_sum fun b hb => sum_le_sum fun a ha => ?_
    have := H2 b (mem_range.1 hb) a (mem_range.1 ha)
    rw [dot_comm (C.q0.getD b []), dot_comm (C.q1.getD b []), t_comm x b a]
    linarith
  have T0 : ((C.total : ℤ) : ℝ) < 0 := by exact_mod_cast h0
  have Te : ((C.total : ℤ) : ℝ) = T3 C.k (fun a b c => ((C.TD a b c).u : ℝ))
      + T2 C.k (fun a b => ((C.PD a b).1 : ℝ))
      + ∑ i ∈ range C.k, ((dot (C.q0.getD i []) (C.q0.getD i []) : ℝ)
        + dot (C.q1.getD i []) (C.q1.getD i []) * t x i i) := by
    simp only [total, Int.cast_add, sumN_eq, T3, T2, t_self hx, mul_one]
  linarith

end Cert
end LJ.Dirs

end

section
/- Source module LJLean.Shell -/




/-!
# The common-neighbour inequality for one shell

For a shell `[a, b]` around every point the sum over ordered pairs of `g` is at most `10 N`.
The bound on the number of directions is the hypothesis `TenDirections`, proved in
`LJLean/Directions.lean`.
-/

open Finset
open scoped RealInnerProductSpace

namespace LJ.Shell

open LJ.Dirs (nearT farT)

set_option maxHeartbeats 1000000

/-- There are no eleven unit vectors whose pairwise inner products are all near or far. -/
def TenDirections : Prop := ∀ y : Fin 11 → E3, (∀ i, ‖y i‖ = 1) →
  (∀ i j, i ≠ j → nearT ⟪y i, y j⟫ ∨ farT ⟪y i, y j⟫) → False

/-- Numerical conditions on a shell `[a, b]` with thresholds `l < u < L`. -/
structure RowOK (a b l u L : ℝ) : Prop where
  ha : 0.91 < a
  hab : a < b
  hb : b ≤ 1.0042
  hl : 0.91 ≤ l
  hlu : l ≤ u
  hu : u < 1.32
  hL : 1.32 ≤ L
  n1 : (2 * b ^ 2) * (4096 - 2231) ≤ 4096 * l ^ 2
  n2 : 4096 * (a ^ 2 + b ^ 2) - 2 * 2231 * a * b ≤ 4096 * l ^ 2
  n3 : 4096 * u ^ 2 ≤ (2 * a ^ 2) * (4096 - 1859)
  n4 : 1859 * b ≤ 4096 * a
  f1 : (2 * b ^ 2) * (4096 + 428) ≤ 4096 * L ^ 2
  c1 : 1 * (b ^ 2 - 0.91 ^ 2 / 4) + ((b ^ 2 - a ^ 2) / 0.91) ^ 2 < 0.91 ^ 2
  c2 : 1.382 * (b ^ 2 - 1.32 ^ 2 / 4) + ((b ^ 2 - a ^ 2) / 1.32) ^ 2 < 0.91 ^ 2

/-- Penalty as a function of the distance. -/
noncomputable def pen (l u L r : ℝ) : ℝ :=
  if r < 0.91 then 21 else if r < l then 5 / 2 else if r ≤ u then 0 else if r < 1.32 then 5 / 2
    else if r < L then 2 else 0

noncomputable def g (a b l u L r : ℝ) : ℝ := (if a ≤ r ∧ r ≤ b then 1 else 0) - pen l u L r

variable {a b l u L : ℝ}

/-- A convex quadratic is largest at an endpoint. -/
lemma corner {a b s q K : ℝ} (hab : a < b) (hs : a ≤ s ∧ s ≤ b)
    (h1 : 4096 * (a ^ 2 + q ^ 2) - 2 * 2231 * a * q ≤ K)
    (h2 : 4096 * (b ^ 2 + q ^ 2) - 2 * 2231 * b * q ≤ K) :
    4096 * (s ^ 2 + q ^ 2) - 2 * 2231 * s * q ≤ K := by
  have e : (b - a) * (4096 * (s ^ 2 + q ^ 2) - 2 * 2231 * s * q)
      = (b - s) * (4096 * (a ^ 2 + q ^ 2) - 2 * 2231 * a * q)
        + (s - a) * (4096 * (b ^ 2 + q ^ 2) - 2 * 2231 * b * q)
        - 4096 * (b - a) * ((s - a) * (b - s)) := by ring
  have k0 : 0 ≤ (b - a) * ((s - a) * (b - s)) := mul_nonneg (by linarith)
    (mul_nonneg (by linarith [hs.1]) (by linarith [hs.2]))
  have k1 := mul_le_mul_of_nonneg_left h1 (by linarith [hs.2] : 0 ≤ b - s)
  have k2 := mul_le_mul_of_nonneg_left h2 (by linarith [hs.1] : 0 ≤ s - a)
  refine le_of_mul_le_mul_left (?_ : (b - a) * _ ≤ (b - a) * K) (by linarith)
  rw [e]; linarith

/-- Points of a shell around `o` without conflicts have directions that are near or far. -/
lemma directions (hT : TenDirections) (h : RowOK a b l u L) (o : E3) (p : Fin 11 → E3)
    (hp : ∀ i, a ≤ dist (p i) o ∧ dist (p i) o ≤ b)
    (hs : ∀ i j, i ≠ j → ¬ (dist (p i) (p j) < l ∨ (u < dist (p i) (p j) ∧ dist (p i) (p j) < L))) :
    False := by
  have h0 := h.ha
  have hpos : ∀ i, 0 < ‖p i - o‖ := fun i => by
    rw [← dist_eq_norm]; linarith [(hp i).1]
  refine hT (fun i => (1 / ‖p i - o‖) • (p i - o)) (fun i => ?_) (fun i j hij => ?_)
  · rw [norm_smul, Real.norm_of_nonneg (by have := hpos i; positivity)]
    have := (hpos i).ne'
    field_simp
  have hi := hp i; have hj := hp j
  have pi := hpos i; have pj := hpos j
  have hc := hs i j hij
  rw [dist_eq_norm] at hi hj
  have hd : dist (p i) (p j) ^ 2 = ‖p i - o‖ ^ 2 + ‖p j - o‖ ^ 2 - 2 * ⟪p i - o, p j - o⟫ := by
    have : p i - p j = (p i - o) - (p j - o) := by abel
    rw [dist_eq_norm, this, norm_sub_sq_real]; ring
  have hr0 : 0 ≤ dist (p i) (p j) := dist_nonneg
  set r := dist (p i) (p j)
  set s := ‖p i - o‖
  set t := ‖p j - o‖
  have hv : ⟪(1 / s) • (p i - o), (1 / t) • (p j - o)⟫ * (2 * s * t) = s ^ 2 + t ^ 2 - r ^ 2 := by
    rw [real_inner_smul_left, real_inner_smul_right, hd]
    field_simp; ring
  set v := ⟪(1 / s) • (p i - o), (1 / t) • (p j - o)⟫
  have hst : 0 < 2 * s * t := by positivity
  have hl := h.hl; have hlu := h.hlu; have hu := h.hu; have hL := h.hL
  have n1 := h.n1; have n2 := h.n2; have n3 := h.n3; have n4 := h.n4; have f1 := h.f1
  have n1' : 4096 * (a ^ 2 + a ^ 2) - 2 * 2231 * a * a ≤ 4096 * l ^ 2 := by
    have : a ^ 2 ≤ b ^ 2 := by have := h.hab; gcongr
    linarith
  have n2' : 4096 * (b ^ 2 + a ^ 2) - 2 * 2231 * b * a ≤ 4096 * l ^ 2 := by linarith
  have n3' : 4096 * (b ^ 2 + b ^ 2) - 2 * 2231 * b * b ≤ 4096 * l ^ 2 := by linarith
  push Not at hc
  rcases le_or_gt r u with hru | hru
  · left
    have hrl := hc.1
    have r1 : l ^ 2 ≤ r ^ 2 := by nlinarith
    have r2 : r ^ 2 ≤ u ^ 2 := by nlinarith
    constructor
    · -- lower bound for the inner product
      have : 1859 * (2 * s * t) ≤ (s ^ 2 + t ^ 2 - r ^ 2) * 4096 := by
        have k1 : 0 ≤ (s - a) * (4096 * (s + a) - 2 * 1859 * t) :=
          mul_nonneg (by linarith [hi.1]) (by linarith [hi.1, hj.2])
        have k2 : 0 ≤ (t - a) * (4096 * (t + a) - 2 * 1859 * a) :=
          mul_nonneg (by linarith [hj.1]) (by linarith [hj.1])
        linarith
      rw [← hv] at this
      have k : 1859 * (2 * s * t) ≤ (v * 4096) * (2 * s * t) := by linarith
      exact le_of_mul_le_mul_right k hst
    · have : (s ^ 2 + t ^ 2 - r ^ 2) * 4096 ≤ 2231 * (2 * s * t) := by
        have h1 := corner h.hab hi n1' n2'
        have h2 := corner h.hab hi (by linarith) n3'
        have := corner (q := s) (K := 4096 * l ^ 2) h.hab hj (by linarith) (by linarith)
        linarith
      rw [← hv] at this
      have k : (v * 4096) * (2 * s * t) ≤ 2231 * (2 * s * t) := by linarith
      exact le_of_mul_le_mul_right k hst
  · right
    have hrL := hc.2 hru
    have r1 : L ^ 2 ≤ r ^ 2 := by nlinarith
    have : (s ^ 2 + t ^ 2 - r ^ 2) * 4096 ≤ -428 * (2 * s * t) := by
      have k1 : s ^ 2 ≤ b ^ 2 := by nlinarith
      have k2 : t ^ 2 ≤ b ^ 2 := by nlinarith
      have k3 : s * t ≤ b ^ 2 := by nlinarith [sq_nonneg (s - t)]
      linarith
    rw [← hv] at this
    have k : (v * 4096) * (2 * s * t) ≤ -428 * (2 * s * t) := by linarith
    exact le_of_mul_le_mul_right k hst

/-- Bound for the number of common centres. -/
noncomputable def mult (r : ℝ) : ℝ := if r < 0.91 then 32 else if r < 1.32 then 5 else 4

lemma pen_bound (h : RowOK a b l u L) (r : ℝ) :
    5 * (if r < 0.91 then 1 else 0) + (if r < l ∨ (u < r ∧ r < L) then 1 / 2 * mult r else 0)
      ≤ pen l u L r := by
  have hl := h.hl; have hlu := h.hlu; have hu := h.hu; have hL := h.hL
  unfold pen mult
  by_cases h1 : r < 0.91
  · have : r < l := by linarith
    simp [h1, this]; norm_num
  · by_cases h2 : r < l
    · have : r < 1.32 := by linarith
      simp [h1, h2, this]; norm_num
    · by_cases h3 : r ≤ u
      · simp [h1, h2, h3, not_lt.2 h3]
      · have h3' := not_le.1 h3
        by_cases h4 : r < 1.32
        · have : r < L := by linarith
          simp [h1, h2, h3, h3', h4, this]; norm_num
        · by_cases h5 : r < L
          · simp [h1, h2, h3, h3', h4, h5]; norm_num
          · simp [h1, h2, h3, h4, h5]

/-- A finite set with more than `n` elements contains `n + 1` distinct points. -/
lemma pick {N : ℕ} (I : Finset (Fin N)) {n : ℕ} (h : n < #I) :
    ∃ f : Fin (n + 1) → Fin N, Function.Injective f ∧ ∀ i, f i ∈ I := by
  obtain ⟨J, hJ, hc⟩ := exists_subset_card_eq (Nat.succ_le_of_lt h)
  exact ⟨J.orderEmbOfFin hc, (J.orderEmbOfFin hc).injective, fun i => hJ (J.orderEmbOfFin_mem hc i)⟩

theorem shell_sum (hT : TenDirections) (h : RowOK a b l u L) {N : ℕ} (x : Fin N → E3)
    (hx : Function.Injective x) :
    ∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)), g a b l u L (dist (x i) (x j)) ≤ 10 * N := by
  classical
  have ha := h.ha
  let d : Fin N → Fin N → ℝ := fun i j => dist (x i) (x j)
  have dsymm : ∀ i j, d i j = d j i := fun i j => dist_comm _ _
  let A : Fin N → Fin N → Prop := fun i j => a ≤ d i j ∧ d i j ≤ b
  have Ane : ∀ i j, A i j → j ≠ i := by
    rintro i j hA rfl
    have : d j j = 0 := dist_self _
    have := hA.1; linarith
  let cf : Fin N → Fin N → Prop := fun j k => d j k < l ∨ (u < d j k ∧ d j k < L)
  have cfs : ∀ j k, cf j k → cf k j := fun j k hc => by simpa only [cf, dsymm k j] using hc
  let Nb : Fin N → Finset (Fin N) := fun i => univ.filter (A i)
  let S : Fin N → Fin N → Prop := fun i j => d i j < 0.91
  let D : Fin N → ℕ := fun i => deg S univ i
  let q : Fin N → ℝ := fun i => 1 + D i
  have hq : ∀ i, 0 < q i := fun i => by positivity
  -- one centre
  have one : ∀ i, (#(Nb i) : ℝ) ≤ 10 + 5 * D i + ∑ j ∈ Nb i, (deg cf (Nb i) j : ℝ) / (2 * q i) := by
    intro i
    obtain ⟨I, hI, hind, hc⟩ := caro_wei' cf cfs (Nb i) (1 + D i)
    have hI10 : #I ≤ 10 := by
      by_contra hcon
      obtain ⟨f, hf, hfI⟩ := pick I (not_le.1 hcon)
      refine directions hT h (x i) (fun k => x (f k)) (fun k => ?_) (fun k m hkm => ?_)
      · have : A i (f k) := (mem_filter.1 (hI (hfI k))).2
        simpa only [A, dsymm i (f k)] using this
      · exact hind _ (hfI k) _ (hfI m) (hf.ne hkm)
    have hI' : (#I : ℝ) ≤ 10 := by exact_mod_cast hI10
    rw [← Finset.sum_div]
    have hqi := hq i
    have e : ((1 + D i : ℕ) : ℝ) = q i := by simp [q]
    rw [e] at hc
    have hD : (D i : ℝ) = q i - 1 := by simp [q]
    rw [hD, ← sub_le_iff_le_add', le_div_iff₀ (by positivity)]
    have := mul_le_mul_of_nonneg_left hI' (by positivity : 0 ≤ q i * (q i + 1))
    nlinarith
  -- two neighbours
  have two : ∀ j k, j ≠ k → ∑ i ∈ univ.filter (fun i => A i j ∧ A i k), 1 / q i ≤ mult (d j k) := by
    intro j k hjk
    set Cn := univ.filter fun i => A i j ∧ A i k with hCn
    obtain ⟨I, hI, hind, hc⟩ := caro_wei S (fun u v hu => by simpa only [S, dsymm v u] using hu) Cn
    have h1 : ∑ i ∈ Cn, 1 / q i ≤ #I := by
      refine le_trans (sum_le_sum fun i _ => ?_) hc
      have : (deg S Cn i : ℝ) ≤ D i := by exact_mod_cast deg_mono S (subset_univ _) i
      exact one_div_le_one_div_of_le (by positivity) (by simp only [q]; linarith)
    refine h1.trans ?_
    have mem : ∀ i ∈ I, A i j ∧ A i k := fun i hi => (mem_filter.1 (hI hi)).2
    have sep : ∀ i ∈ I, ∀ m ∈ I, i ≠ m → (0.91:ℝ) ≤ dist (x i) (x m) := fun i hi m hm him =>
      not_lt.1 (hind i hi m hm him)
    unfold mult
    split_ifs with c1 c2
    · have : #I ≤ 32 := by
        by_contra hcon
        obtain ⟨f, hf, hfI⟩ := pick I (not_le.1 hcon)
        have := packing (x j) (fun k => x (f k)) (fun k => (mem _ (hfI k)).1.2.trans h.hb)
          (fun k m hkm => sep _ (hfI k) _ (hfI m) (hf.ne hkm))
        omega
      exact_mod_cast this
    · have : #I ≤ 5 := by
        by_contra hcon
        obtain ⟨f, hf, hfI⟩ := pick I (not_le.1 hcon)
        exact centres (P := x j) (Q := x k) (by linarith) (by norm_num : (0:ℝ) < 0.91) (not_lt.1 c1)
          zero_le_one h.c1 (fun R z hz => by simpa using six z hz) (fun k => x (f k))
          (fun k => (mem _ (hfI k)).1) (fun k => (mem _ (hfI k)).2)
          (fun k m hkm => sep _ (hfI k) _ (hfI m) (hf.ne hkm))
      exact_mod_cast this
    · have : #I ≤ 4 := by
        by_contra hcon
        obtain ⟨f, hf, hfI⟩ := pick I (not_le.1 hcon)
        exact centres (P := x j) (Q := x k) (by linarith) (by norm_num : (0:ℝ) < 1.32) (not_lt.1 c2)
          (by norm_num) h.c2 (fun R z hz => five z hz) (fun k => x (f k))
          (fun k => (mem _ (hfI k)).1) (fun k => (mem _ (hfI k)).2)
          (fun k m hkm => sep _ (hfI k) _ (hfI m) (hf.ne hkm))
      exact_mod_cast this
  -- exchange of summation
  have swap : ∑ i, ∑ j ∈ Nb i, (deg cf (Nb i) j : ℝ) / (2 * q i)
      = ∑ j, ∑ k ∈ ({j}ᶜ : Finset (Fin N)), if cf j k then
          1 / 2 * ∑ i ∈ univ.filter (fun i => A i j ∧ A i k), 1 / q i else 0 := by
    have e1 : ∀ i, ∑ j ∈ Nb i, (deg cf (Nb i) j : ℝ) / (2 * q i)
        = ∑ j, ∑ k, if A i j ∧ A i k ∧ k ≠ j ∧ cf j k then 1 / 2 * (1 / q i) else 0 := by
      intro i
      rw [sum_filter]
      refine sum_congr rfl fun j _ => ?_
      by_cases hj : A i j
      · rw [if_pos hj]
        simp only [hj, true_and]
        rw [← sum_filter, sum_const, nsmul_eq_mul]
        have : deg cf (Nb i) j = #(univ.filter fun k => A i k ∧ k ≠ j ∧ cf j k) := by
          unfold deg; simp only [Nb, filter_filter]; congr
        rw [this]; field_simp
      · rw [if_neg hj]; simp [hj]
    rw [sum_congr rfl fun i _ => e1 i, sum_comm]
    refine sum_congr rfl fun j _ => ?_
    rw [sum_comm]
    have : ({j}ᶜ : Finset (Fin N)) = univ.filter fun k => k ≠ j := by ext; simp
    rw [this, sum_filter]
    refine sum_congr rfl fun k _ => ?_
    by_cases hk : k ≠ j
    · by_cases hc : cf j k
      · simp only [hk, hc, if_true, and_true, ne_eq, not_false_eq_true]
        rw [mul_sum, sum_filter]
      · simp [hc]
    · simp [hk]
  have hD : ∀ i, (D i : ℝ) = ∑ j ∈ ({i}ᶜ : Finset (Fin N)), if d i j < 0.91 then (1:ℝ) else 0 := by
    intro i
    have : ({i}ᶜ : Finset (Fin N)) = univ.filter fun k => k ≠ i := by ext; simp
    rw [this, ← sum_filter, filter_filter, sum_const, nsmul_eq_mul, mul_one]
    simp only [D, deg, S]
  have hNb : ∀ i, (#(Nb i) : ℝ) = ∑ j ∈ ({i}ᶜ : Finset (Fin N)),
      if a ≤ d i j ∧ d i j ≤ b then (1:ℝ) else 0 := by
    intro i
    rw [← sum_filter, sum_const, nsmul_eq_mul, mul_one]
    congr 2
    ext j
    simp only [Nb, A, mem_filter, mem_univ, true_and, mem_compl, mem_singleton]
    exact ⟨fun hA => ⟨Ane i j hA, hA⟩, fun hA => hA.2⟩
  have tot := sum_le_sum fun i (_ : i ∈ (univ : Finset (Fin N))) => one i
  rw [sum_add_distrib, sum_add_distrib, swap] at tot
  simp only [sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul, hNb, hD, mul_sum] at tot
  have main : ∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)), pen l u L (d i j)
      ≥ (∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)), 5 * (if d i j < 0.91 then (1:ℝ) else 0))
        + ∑ j, ∑ k ∈ ({j}ᶜ : Finset (Fin N)), if cf j k then
          1 / 2 * ∑ i ∈ univ.filter (fun i => A i j ∧ A i k), 1 / q i else 0 := by
    rw [← sum_add_distrib]
    refine sum_le_sum fun j _ => ?_
    rw [← sum_add_distrib]
    refine sum_le_sum fun k hk => le_trans ?_ (pen_bound h (d j k))
    have hjk : j ≠ k := by simpa [eq_comm] using hk
    have := two j k hjk
    by_cases hc : cf j k
    · have hc' : d j k < l ∨ (u < d j k ∧ d j k < L) := hc
      rw [if_pos hc, if_pos hc']
      linarith
    · have hc' : ¬ (d j k < l ∨ (u < d j k ∧ d j k < L)) := hc
      rw [if_neg hc, if_neg hc']
  simp only [mul_sum] at main
  simp only [g, sum_sub_distrib]
  change (∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)), if a ≤ d i j ∧ d i j ≤ b then (1:ℝ) else 0)
    - ∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)), pen l u L (d i j) ≤ 10 * N
  linarith

end LJ.Shell

end

section
/- Source module LJLean.ShellCert -/




/-!
# Checking the energy certificate with shell corrections

Distances are measured in units of `10⁻⁵`. A row `(a, b, l, u, L, m)` stands for the shell
function `g` with weight `m / 2⁵⁰`.
-/

open Finset
open scoped RealInnerProductSpace

namespace LJ.Lower

open LJ.Shell

structure Row where
  a : ℤ
  b : ℤ
  l : ℤ
  u : ℤ
  L : ℤ
  m : ℤ

/-- Twice the penalty, valid on a closed interval `[P, Q]`. -/
def pen2 (r : Row) (P Q : ℤ) : ℤ :=
  if P < 91000 then 42 else if P < r.l then 5 else if Q ≤ r.u then 0 else if P < 132000 then 5
    else if P < r.L then 4 else 0

/-- Twice a lower bound for `m g` on `[P, Q]`. -/
def val2 (r : Row) (P Q : ℤ) : ℤ := r.m * ((if r.a ≤ P ∧ Q ≤ r.b then 2 else 0) - pen2 r P Q)

def valS (rows : List Row) (P Q : ℤ) : ℤ := (rows.map fun r => val2 r P Q).sum

/-- `p ≥ 0` on `[A/C, H/D]`, checked on consecutive pieces. -/
def segr (p : List ℤ) (H D A C : ℤ) : List (ℤ × ℤ) → Bool
  | [] => decide (H * C ≤ A * D)
  | (B, E) :: l => decide (0 < E) && testIv p A C B E && segr p H D B E l

lemma segr_sound {p : List ℤ} {H D : ℤ} (hD : 0 < D) {l : List (ℤ × ℤ)} {A C : ℤ}
    (hh : segr p H D A C l = true) (hC : 0 < C) {x : ℝ} (hA : (A:ℝ) ≤ x * C) (hx : x * D < H) :
    0 ≤ ev p x := by
  induction l generalizing A C with
  | nil =>
    simp only [segr, decide_eq_true_eq] at hh
    have h1 : (H:ℝ) * C ≤ A * D := by exact_mod_cast hh
    have h2 : (0:ℝ) < C := by exact_mod_cast hC
    have h3 : (0:ℝ) < D := by exact_mod_cast hD
    have := mul_lt_mul_of_pos_right hx h2
    have := mul_le_mul_of_nonneg_right hA h3.le
    linarith
  | cons be l ih =>
    obtain ⟨B, E⟩ := be
    simp only [segr, Bool.and_eq_true, decide_eq_true_eq] at hh
    obtain ⟨⟨hE, ht⟩, hr⟩ := hh
    by_cases hB : x * E < B
    · exact testIv_sound ht hC hE.le hA hB
    · exact ih hr hE (not_lt.1 hB)

/-- Successive distance intervals starting at `P`. -/
def chain (rows : List Row) (S T : List ℤ) : ℤ → List (ℤ × List (ℤ × ℤ)) → Bool
  | _, [] => true
  | P, (Q, cuts) :: l => decide (0 ≤ P) && decide (P < Q)
      && segr (add S (smul (valS rows P Q) T)) (Q ^ 2) 40000000000 (P ^ 2) 40000000000 cuts
      && chain rows S T Q l

def segF (K : ℕ) (p : List ℤ) (H D A C : ℤ) : List (ℤ × ℤ) → Bool
  | [] => decide (H * C ≤ A * D)
  | (B, E) :: l => decide (0 < E) && Fast.testG K p A C B E && segF K p H D B E l

lemma segF_sound {K : ℕ} {p : List ℤ} {H D A C : ℤ} {l : List (ℤ × ℤ)}
    (h : segF K p H D A C l = true) : segr p H D A C l = true := by
  induction l generalizing A C with
  | nil => exact h
  | cons b l ih =>
    simp only [segF, segr, Bool.and_eq_true] at h ⊢
    exact ⟨⟨h.1.1, Fast.testG_sound h.1.2⟩, ih h.2⟩

/-- As `chain`, with the values `valS` supplied as literals. -/
def chainF (K : ℕ) (rows : List Row) (S T : List ℤ) :
    ℤ → List ℤ → List (ℤ × List (ℤ × ℤ)) → Bool
  | _, _, [] => true
  | _, [], _ :: _ => false
  | P, v :: vs, (Q, cuts) :: l => decide (0 ≤ P) && decide (P < Q) && decide (valS rows P Q = v)
      && segF K (add S (smul v T)) (Q ^ 2) 40000000000 (P ^ 2) 40000000000 cuts
      && chainF K rows S T Q vs l

lemma chainF_sound {K : ℕ} {rows : List Row} {S T : List ℤ} {vs : List ℤ}
    {l : List (ℤ × List (ℤ × ℤ))} {P : ℤ}
    (h : chainF K rows S T P vs l = true) : chain rows S T P l = true := by
  induction l generalizing P vs with
  | nil => rfl
  | cons b l ih =>
    cases vs with
    | nil => simp [chainF] at h
    | cons v vs =>
      simp only [chainF, chain, Bool.and_eq_true, decide_eq_true_eq] at h ⊢
      obtain ⟨⟨⟨h1, h2⟩, h3⟩, h4⟩ := h
      exact ⟨⟨h1, by rw [h2]; exact segF_sound h3⟩, ih h4⟩

def lastQ : ℤ → List (ℤ × List (ℤ × ℤ)) → ℤ
  | P, [] => P
  | _, (Q, _) :: l => lastQ Q l

lemma chain_append {rows : List Row} {S T : List ℤ} {l l' : List (ℤ × List (ℤ × ℤ))} {P Q : ℤ}
    (h : chain rows S T P l = true) (e : lastQ P l = Q) (h' : chain rows S T Q l' = true) :
    chain rows S T P (l ++ l') = true := by
  induction l generalizing P with
  | nil => simp only [lastQ] at e; subst e; exact h'
  | cons b l ih =>
    simp only [chain, Bool.and_eq_true, List.cons_append] at h ⊢
    exact ⟨h.1, ih h.2 e⟩

noncomputable def rowG (r : Row) (x : ℝ) : ℝ :=
  g (r.a / 100000) (r.b / 100000) (r.l / 100000) (r.u / 100000) (r.L / 100000) x

/-- The correction, multiplied by `2⁵⁰`. -/
noncomputable def corr (rows : List Row) (x : ℝ) : ℝ := (rows.map fun r => (r.m:ℝ) * rowG r x).sum

lemma row_val {r : Row} (hm : 0 ≤ r.m) (hl : 91000 ≤ r.l) (hlu : r.l ≤ r.u) (hu : r.u < 132000)
    {P Q : ℤ} {x : ℝ} (h1 : (P:ℝ) ≤ x * 100000) (h2 : x * 100000 < Q) :
    (val2 r P Q : ℝ) ≤ 2 * (r.m * rowG r x) := by
  have hm' : (0:ℝ) ≤ r.m := by exact_mod_cast hm
  have hl' : (91000:ℝ) ≤ r.l := by exact_mod_cast hl
  have hlu' : (r.l:ℝ) ≤ r.u := by exact_mod_cast hlu
  have hu' : (r.u:ℝ) < 132000 := by exact_mod_cast hu
  have e1 : ((if r.a ≤ P ∧ Q ≤ r.b then (2:ℤ) else 0 : ℤ) : ℝ)
      ≤ 2 * (if (r.a / 100000 : ℝ) ≤ x ∧ x ≤ r.b / 100000 then 1 else 0) := by
    by_cases h : r.a ≤ P ∧ Q ≤ r.b
    · have i1 : (r.a:ℝ) ≤ P := by exact_mod_cast h.1
      have i2 : (Q:ℝ) ≤ r.b := by exact_mod_cast h.2
      rw [if_pos h, if_pos ⟨by linarith, by linarith⟩]; norm_num
    · rw [if_neg h]
      split_ifs <;> norm_num
  have e2 : 2 * pen (r.l / 100000) (r.u / 100000) (r.L / 100000) x ≤ (pen2 r P Q : ℝ) := by
    have mono : ∀ y : ℝ, pen (r.l / 100000) (r.u / 100000) (r.L / 100000) y ≤ 21 := by
      intro y; unfold pen; split_ifs <;> norm_num
    unfold pen2
    by_cases p1 : P < 91000
    · rw [if_pos p1]; have := mono x; push_cast; linarith
    have q1 : (91000:ℝ) ≤ P := by exact_mod_cast not_lt.1 p1
    have x1 : ¬ x < 0.91 := by rw [not_lt]; linarith
    rw [if_neg p1]
    unfold pen
    rw [if_neg x1]
    by_cases p2 : P < r.l
    · rw [if_pos p2]; split_ifs <;> norm_num
    have q2 : (r.l:ℝ) ≤ P := by exact_mod_cast not_lt.1 p2
    have x2 : ¬ x < r.l / 100000 := by rw [not_lt]; linarith
    rw [if_neg p2, if_neg x2]
    by_cases p3 : Q ≤ r.u
    · have q3 : (Q:ℝ) ≤ r.u := by exact_mod_cast p3
      rw [if_pos p3, if_pos (by linarith : x ≤ r.u / 100000)]; norm_num
    rw [if_neg p3]
    by_cases p4 : P < 132000
    · rw [if_pos p4]; split_ifs <;> norm_num
    have q4 : (132000:ℝ) ≤ P := by exact_mod_cast not_lt.1 p4
    have x3 : ¬ x ≤ r.u / 100000 := by rw [not_le]; linarith
    have x4 : ¬ x < 1.32 := by rw [not_lt]; linarith
    rw [if_neg p4, if_neg x3, if_neg x4]
    by_cases p5 : P < r.L
    · rw [if_pos p5]; split_ifs <;> norm_num
    have q5 : (r.L:ℝ) ≤ P := by exact_mod_cast not_lt.1 p5
    have x5 : ¬ x < r.L / 100000 := by rw [not_lt]; linarith
    rw [if_neg p5, if_neg x5]; norm_num
  have : (val2 r P Q : ℝ) = r.m * (((if r.a ≤ P ∧ Q ≤ r.b then (2:ℤ) else 0 : ℤ) : ℝ) - pen2 r P Q) := by
    unfold val2; push_cast; ring
  rw [this, rowG, g]
  have := mul_le_mul_of_nonneg_left (sub_le_sub e1 e2) hm'
  linarith

def rowsOK (rows : List Row) : Bool := rows.all fun r =>
  decide (0 ≤ r.m) && decide (91000 ≤ r.l) && decide (r.l ≤ r.u) && decide (r.u < 132000)
    && decide (132000 ≤ r.L) && decide (r.L ≤ 200000)

lemma corr_val {rows : List Row} (h : rowsOK rows = true) {P Q : ℤ} {x : ℝ}
    (h1 : (P:ℝ) ≤ x * 100000) (h2 : x * 100000 < Q) :
    (valS rows P Q : ℝ) ≤ 2 * corr rows x := by
  induction rows with
  | nil => simp [valS, corr]
  | cons r l ih =>
    simp only [rowsOK, List.all_cons, Bool.and_eq_true, decide_eq_true_eq] at h
    obtain ⟨⟨⟨⟨⟨⟨a1, a2⟩, a3⟩, a4⟩, _⟩, _⟩, hl⟩ := h
    have i1 := row_val a1 a2 a3 a4 h1 h2
    have i2 := ih hl
    have e1 : valS (r :: l) P Q = val2 r P Q + valS l P Q := by simp [valS]
    have e2 : corr (r :: l) x = r.m * rowG r x + corr l x := by simp [corr]
    rw [e1, e2, Int.cast_add]
    linarith

lemma corr_far {rows : List Row} (h : rowsOK rows = true) {x : ℝ} (hx : 2 ≤ x) :
    0 ≤ corr rows x := by
  induction rows with
  | nil => simp [corr]
  | cons r l ih =>
    simp only [rowsOK, List.all_cons, Bool.and_eq_true, decide_eq_true_eq] at h
    obtain ⟨⟨⟨⟨⟨⟨a1, a2⟩, a3⟩, a4⟩, a5⟩, a6⟩, hl⟩ := h
    have := ih hl
    have a1' : (0:ℝ) ≤ r.m := by exact_mod_cast a1
    have a3' : (r.l:ℝ) ≤ r.u := by exact_mod_cast a3
    have a4' : (r.u:ℝ) < 132000 := by exact_mod_cast a4
    have a6' : (r.L:ℝ) ≤ 200000 := by exact_mod_cast a6
    have hg : 0 ≤ rowG r x := by
      unfold rowG g pen
      rw [if_neg (by linarith : ¬ x < 0.91), if_neg (by linarith : ¬ x < r.l / 100000),
        if_neg (by linarith : ¬ x ≤ r.u / 100000), if_neg (by linarith : ¬ x < 1.32),
        if_neg (by linarith : ¬ x < r.L / 100000), sub_zero]
      split_ifs <;> norm_num
    simp only [corr, List.map_cons, List.sum_cons] at this ⊢
    have := mul_nonneg a1' hg
    linarith

lemma chain_sound {rows : List Row} (hr : rowsOK rows = true) {S T : List ℤ} {x : ℝ}
    (hT : 0 ≤ ev T ((x / 2) ^ 2)) {l : List (ℤ × List (ℤ × ℤ))} {P : ℤ}
    (h : chain rows S T P l = true) (h1 : (P:ℝ) ≤ x * 100000) (h2 : x * 100000 < lastQ P l) :
    0 ≤ ev S ((x / 2) ^ 2) + 2 * corr rows x * ev T ((x / 2) ^ 2) := by
  induction l generalizing P with
  | nil => simp only [lastQ] at h2; linarith
  | cons qc l ih =>
    obtain ⟨Q, cuts⟩ := qc
    simp only [chain, Bool.and_eq_true, decide_eq_true_eq] at h
    obtain ⟨⟨⟨hP, hPQ⟩, hs⟩, hc⟩ := h
    by_cases hx : x * 100000 < Q
    · have hP' : (0:ℝ) ≤ P := by exact_mod_cast hP
      have := segr_sound (by norm_num) hs (by norm_num) (x := (x / 2) ^ 2)
        (by push_cast; nlinarith) (by push_cast; nlinarith)
      rw [ev_add, ev_smul] at this
      have k := mul_le_mul_of_nonneg_right (corr_val hr h1 hx) hT
      linarith
    · exact ih hc (not_lt.1 hx) h2

/-- `V(r) + G(r) ≥ h(r)` in polynomial form. Here `U = (1+y)^m` and `W = Σ …` is the numerator of
the positive definite function. -/
lemma polyform {d v y U W x : ℝ} (hx : 0 < x) (hy : y = (x / 2) ^ 2)
    (h : 0 ≤ (d * 2 ^ 51 * (U - 128 * y ^ 3 * U) - 2 ^ 51 * 4096 * y ^ 6 * W)
      + 2 * v * (d * 4096 * y ^ 6 * U)) :
    W ≤ d * (V x + v / 2 ^ 50) * U := by
  have e6 : x ^ 6 = 64 * y ^ 3 := by rw [hy]; ring
  have e12 : x ^ 12 = 4096 * y ^ 6 := by rw [hy]; ring
  have h12 : 0 < x ^ 12 := by positivity
  have hV : V x * x ^ 12 = 1 - 2 * x ^ 6 := by unfold V; field_simp
  have : (2:ℝ) ^ 51 * x ^ 12 * W ≤ 2 ^ 51 * x ^ 12 * (d * (V x + v / 2 ^ 50) * U) := by
    have e : (2:ℝ) ^ 51 * x ^ 12 * (d * (V x + v / 2 ^ 50) * U)
        = d * 2 ^ 51 * (V x * x ^ 12) * U + 2 * v * d * x ^ 12 * U := by ring
    rw [e, hV, e6, e12]
    linarith
  exact le_of_mul_le_mul_left this (by positivity)

def rowGeom (r : Row) : Bool :=
  decide (91000 < r.a) && decide (r.a < r.b) && decide (r.b ≤ 100420) && decide (91000 ≤ r.l)
  && decide (r.l ≤ r.u) && decide (r.u < 132000) && decide (132000 ≤ r.L) && decide (0 ≤ r.m)
  && decide ((2 * r.b ^ 2) * (4096 - 2231) ≤ 4096 * r.l ^ 2)
  && decide (4096 * (r.a ^ 2 + r.b ^ 2) - 2 * 2231 * r.a * r.b ≤ 4096 * r.l ^ 2)
  && decide (4096 * r.u ^ 2 ≤ (2 * r.a ^ 2) * (4096 - 1859))
  && decide (1859 * r.b ≤ 4096 * r.a)
  && decide ((2 * r.b ^ 2) * (4096 + 428) ≤ 4096 * r.L ^ 2)
  && decide (4 * r.b ^ 2 * 91000 ^ 2 - 91000 ^ 4 + 4 * (r.b ^ 2 - r.a ^ 2) ^ 2 < 4 * 91000 ^ 4)
  && decide (1382 * (4 * r.b ^ 2 * 132000 ^ 2 - 132000 ^ 4) + 4000 * (r.b ^ 2 - r.a ^ 2) ^ 2
      < 4000 * 91000 ^ 2 * 132000 ^ 2)

lemma rowGeom_sound {r : Row} (h : rowGeom r = true) :
    0 ≤ r.m ∧ RowOK (r.a / 100000) (r.b / 100000) (r.l / 100000) (r.u / 100000) (r.L / 100000) := by
  simp only [rowGeom, Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨a1, a2⟩, a3⟩, a4⟩, a5⟩, a6⟩, a7⟩, a8⟩, b1⟩, b2⟩, b3⟩, b4⟩, b5⟩, b6⟩, b7⟩ := h
  have a1 : (91000:ℝ) < r.a := by exact_mod_cast a1
  have a2 : (r.a:ℝ) < r.b := by exact_mod_cast a2
  have a3 : (r.b:ℝ) ≤ 100420 := by exact_mod_cast a3
  have a4 : (91000:ℝ) ≤ r.l := by exact_mod_cast a4
  have a5 : (r.l:ℝ) ≤ r.u := by exact_mod_cast a5
  have a6 : (r.u:ℝ) < 132000 := by exact_mod_cast a6
  have a7 : (132000:ℝ) ≤ r.L := by exact_mod_cast a7
  have b1 : (2 * (r.b:ℝ) ^ 2) * (4096 - 2231) ≤ 4096 * r.l ^ 2 := by exact_mod_cast b1
  have b2 : 4096 * ((r.a:ℝ) ^ 2 + r.b ^ 2) - 2 * 2231 * r.a * r.b ≤ 4096 * r.l ^ 2 := by
    exact_mod_cast b2
  have b3 : 4096 * (r.u:ℝ) ^ 2 ≤ (2 * r.a ^ 2) * (4096 - 1859) := by exact_mod_cast b3
  have b4 : 1859 * (r.b:ℝ) ≤ 4096 * r.a := by exact_mod_cast b4
  have b5 : (2 * (r.b:ℝ) ^ 2) * (4096 + 428) ≤ 4096 * r.L ^ 2 := by exact_mod_cast b5
  have b6 : 4 * (r.b:ℝ) ^ 2 * 91000 ^ 2 - 91000 ^ 4 + 4 * (r.b ^ 2 - r.a ^ 2) ^ 2 < 4 * 91000 ^ 4 := by
    exact_mod_cast b6
  have b7 : 1382 * (4 * (r.b:ℝ) ^ 2 * 132000 ^ 2 - 132000 ^ 4) + 4000 * (r.b ^ 2 - r.a ^ 2) ^ 2
      < 4000 * 91000 ^ 2 * 132000 ^ 2 := by exact_mod_cast b7
  refine ⟨a8, ⟨by linarith, by linarith, by linarith, by linarith, by linarith, by linarith,
    by linarith, by linarith, by linarith, by linarith, by linarith, by linarith, ?_, ?_⟩⟩
  · ring_nf at b6 ⊢; linarith
  · ring_nf at b7 ⊢; linarith

def msum (rows : List Row) : ℤ := (rows.map Row.m).sum

lemma corr_sum (hT : TenDirections) {rows : List Row} (h : rows.all rowGeom = true) {N : ℕ}
    (x : Fin N → E3) (hx : Function.Injective x) :
    ∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)), corr rows (dist (x i) (x j)) ≤ 10 * msum rows * N := by
  induction rows with
  | nil => simp [corr, msum]
  | cons r l ih =>
    simp only [List.all_cons, Bool.and_eq_true] at h
    obtain ⟨hm, hr⟩ := rowGeom_sound h.1
    have hm' : (0:ℝ) ≤ r.m := by exact_mod_cast hm
    have h1 := mul_le_mul_of_nonneg_left (shell_sum hT hr x hx) hm'
    have h2 := ih h.2
    have e1 : msum (r :: l) = r.m + msum l := by simp [msum]
    have e2 : ∀ y, corr (r :: l) y = r.m * rowG r y + corr l y := fun y => by simp [corr]
    simp only [e1, e2, sum_add_distrib, ← mul_sum, Int.cast_add]
    simp only [rowG]
    linarith

end LJ.Lower

end

