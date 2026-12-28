import LJLean.Geometry

open LJ LJ.Shell Finset
open scoped RealInnerProductSpace

namespace WC
noncomputable section

/- A finite sum-of-squares proof of the addition formulas through degree five.
   Use the third coordinate as height and keep the planar coordinates unnormalised,
   so the formulas also apply at the poles. -/
private def Good (K : E3 → E3 → ℝ) : Prop :=
  ∀ (N : ℕ) (x : Fin N → E3) (s : Finset (Fin N)), (∀ i ∈ s, ‖x i‖ = 1) →
    0 ≤ ∑ i ∈ s, ∑ j ∈ s, K (x i) (x j)

private lemma good_sq (f : E3 → ℝ) : Good (fun x y => f x * f y) := by
  intro N x s _
  rw [← sum_mul_sum]
  exact mul_self_nonneg _

private lemma good_add {K L : E3 → E3 → ℝ} (hK : Good K) (hL : Good L) :
    Good (fun x y => K x y + L x y) := by
  intro N x s hn
  simp only [sum_add_distrib]
  exact add_nonneg (hK N x s hn) (hL N x s hn)

private lemma good_mul {a : ℝ} (ha : 0 ≤ a) {K : E3 → E3 → ℝ} (hK : Good K) :
    Good (fun x y => a * K x y) := by
  intro N x s hn
  simp only [← Finset.mul_sum]
  exact mul_nonneg ha (hK N x s hn)

private lemma good_eq {K : E3 → E3 → ℝ} (L : E3 → E3 → ℝ)
    (he : ∀ x y, ‖x‖ = 1 → ‖y‖ = 1 → K x y = L x y) (hL : Good L) : Good K := by
  intro N x s hn
  refine le_of_le_of_eq (hL N x s hn) (sum_congr rfl fun i hi => sum_congr rfl fun j hj => ?_)
  exact (he _ _ (hn i hi) (hn j hj)).symm

private def planar (x y : E3) : ℝ := x 0 * y 0 + x 1 * y 1

private lemma inner_coord (x y : E3) : ⟪x, y⟫ = planar x y + x 2 * y 2 := by
  simp [planar, PiLp.inner_apply, Fin.sum_univ_three, mul_comm]

private lemma planar_sq (x : E3) (hx : ‖x‖ = 1) : 1 - x 2 ^ 2 = x 0 ^ 2 + x 1 ^ 2 := by
  have h := inner_coord x x
  rw [real_inner_self_eq_norm_sq, hx, planar] at h
  linarith

-- Through order five, with d = Re(z * conj(w)) and r = |z * conj(w)|²,
-- this gives Re((z * conj(w))^m). Higher orders are unused.
private def az (m : ℕ) (d r : ℝ) : ℝ :=
  match m with
  | 1 => d
  | 2 => 2 * d ^ 2 - r
  | 3 => 4 * d ^ 3 - 3 * r * d
  | 4 => 8 * d ^ 4 - 8 * r * d ^ 2 + r ^ 2
  | 5 => 16 * d ^ 5 - 20 * r * d ^ 3 + 5 * r ^ 2 * d
  | _ => 1

private lemma az_pair (m : ℕ) : ∃ u v : ℝ → ℝ → ℝ, ∀ a b c d : ℝ,
    az m (a*c + b*d) ((a^2 + b^2) * (c^2 + d^2)) =
      u a b * u c d + v a b * v c d := by
  match m with
  | 1 => exact ⟨fun a _ => a, fun _ b => b, fun _ _ _ _ => rfl⟩
  | 2 =>
    refine ⟨fun a b => a^2 - b^2, fun a b => 2*a*b, ?_⟩
    intro a b c d
    simp only [az]
    ring
  | 3 =>
    refine ⟨fun a b => a^3 - 3*a*b^2, fun a b => 3*a^2*b - b^3, ?_⟩
    intro a b c d
    simp only [az]
    ring
  | 4 =>
    refine ⟨fun a b => a^4 - 6*a^2*b^2 + b^4, fun a b => 4*a^3*b - 4*a*b^3, ?_⟩
    intro a b c d
    simp only [az]
    ring
  | 5 =>
    refine ⟨fun a b => a^5 - 10*a^3*b^2 + 5*a*b^4, fun a b => 5*a^4*b - 10*a^2*b^3 + b^5, ?_⟩
    intro a b c d
    simp only [az]
    ring
  | 0 | _ + 6 =>
    refine ⟨fun _ _ => 1, fun _ _ => 0, ?_⟩
    intro a b c d
    simp [az]

private def mode (m : ℕ) (p : ℝ → ℝ) (x y : E3) : ℝ :=
  p (x 2) * p (y 2) * az m (planar x y) ((1 - x 2 ^ 2) * (1 - y 2 ^ 2))

private lemma good_mode (m : ℕ) (p : ℝ → ℝ) : Good (mode m p) := by
  obtain ⟨u, v, huv⟩ := az_pair m
  let f (w : ℝ → ℝ → ℝ) (x : E3) := p (x 2) * w (x 0) (x 1)
  refine good_eq _ ?_ (good_add (good_sq (f u)) (good_sq (f v)))
  intro x y hx hy
  rw [mode, planar, planar_sq x hx, planar_sq y hy, huv]
  dsimp only [f]
  ring

-- Scaled Legendre polynomials (the scales are 1, 2, 2, 8, 8).
private def L1 (t : ℝ) := t
private def L2 (t : ℝ) := 3*t^2 - 1
private def L3 (t : ℝ) := 5*t^3 - 3*t
private def L4 (t : ℝ) := 35*t^4 - 30*t^2 + 3
private def L5 (t : ℝ) := 63*t^5 - 70*t^3 + 15*t

private lemma good_L1 : Good (fun x y => L1 ⟪x, y⟫) := by
  refine good_eq _ ?_ (good_add (good_mode 0 L1) (good_mode 1 (fun _ => 1)))
  intro x y _ _
  simp only [inner_coord, mode, az, L1]
  ring

private lemma good_L2 : Good (fun x y => L2 ⟪x, y⟫) := by
  refine good_eq _ ?_
    (good_add (good_add (good_mul (a := 1/2) (by norm_num) (good_mode 0 L2))
      (good_mul (a := 6) (by norm_num) (good_mode 1 L1)))
      (good_mul (a := 3/2) (by norm_num) (good_mode 2 (fun _ => 1))))
  intro x y _ _
  simp only [inner_coord, mode, az, L1, L2]
  ring

private lemma good_L3 : Good (fun x y => L3 ⟪x, y⟫) := by
  refine good_eq _ ?_
    (good_add (good_add (good_add (good_mul (a := 1/2) (by norm_num) (good_mode 0 L3))
      (good_mul (a := 3/4) (by norm_num) (good_mode 1 (fun t => 5*t^2 - 1))))
      (good_mul (a := 15/2) (by norm_num) (good_mode 2 L1)))
      (good_mul (a := 5/4) (by norm_num) (good_mode 3 (fun _ => 1))))
  intro x y _ _
  simp only [inner_coord, mode, az, L1, L3]
  ring

private lemma good_L4 : Good (fun x y => L4 ⟪x, y⟫) := by
  refine good_eq _ ?_
    (good_add (good_add (good_add (good_add (good_mul (a := 1/8) (by norm_num) (good_mode 0 L4))
      (good_mul (a := 5) (by norm_num) (good_mode 1 (fun t => 7*t^3 - 3*t))))
      (good_mul (a := 5/2) (by norm_num) (good_mode 2 (fun t => 7*t^2 - 1))))
      (good_mul (a := 35) (by norm_num) (good_mode 3 L1)))
      (good_mul (a := 35/8) (by norm_num) (good_mode 4 (fun _ => 1))))
  intro x y _ _
  simp only [inner_coord, mode, az, L1, L4]
  ring

private lemma good_L5 : Good (fun x y => L5 ⟪x, y⟫) := by
  refine good_eq _ ?_
    (good_add (good_add (good_add (good_add (good_add (good_mul (a := 1/8) (by norm_num) (good_mode 0 L5))
      (good_mul (a := 15/8) (by norm_num) (good_mode 1 (fun t => 21*t^4 - 14*t^2 + 1))))
      (good_mul (a := 105/2) (by norm_num) (good_mode 2 (fun t => 3*t^3 - t))))
      (good_mul (a := 35/16) (by norm_num) (good_mode 3 (fun t => 9*t^2 - 1))))
      (good_mul (a := 315/8) (by norm_num) (good_mode 4 L1)))
      (good_mul (a := 63/16) (by norm_num) (good_mode 5 (fun _ => 1))))
  intro x y _ _
  simp only [inner_coord, mode, az, L1, L5]
  ring

-- Delsarte's diagonal estimate, keeping the strict inequality at the next integer.
private lemma cap_of {N B : ℕ} {u : ℝ} (x : Fin N → E3) (s : Finset (Fin N))
    (hn : ∀ i ∈ s, ‖x i‖ = 1)
    (hd : ∀ i ∈ s, ∀ j ∈ s, i ≠ j → ⟪x i, x j⟫ ≤ u)
    (F : ℝ → ℝ) (c : ℝ) (hc : 0 < c) (hdiag : F 1 < ((B : ℝ) + 1) * c)
    (hoff : ∀ t ≤ u, F t ≤ 0) (hgood : Good (fun v w => F ⟪v, w⟫ - c)) :
    s.card ≤ B := by
  have hu : (∑ i ∈ s, ∑ j ∈ s, F ⟪x i, x j⟫) ≤ (s.card : ℝ) * F 1 := by
    calc
      _ ≤ ∑ _i ∈ s, F 1 := by
        refine sum_le_sum fun i hi => ?_
        calc
          _ ≤ ∑ j ∈ s, if i = j then F 1 else 0 := by
            refine sum_le_sum fun j hj => ?_
            split
            · next h => subst j; simp [hn i hi]
            · next h => exact hoff _ (hd i hi j hj h)
          _ = F 1 := by simp [hi]
      _ = _ := by rw [sum_const, nsmul_eq_mul]
  have hl := hgood N x s hn
  simp only [sum_sub_distrib, sum_const, nsmul_eq_mul] at hl
  by_contra! h
  have hs : (B : ℝ) + 1 ≤ (s.card : ℝ) := by exact_mod_cast Nat.succ_le_of_lt h
  have hp : 0 < (s.card : ℝ) := by linarith
  have hle := le_of_mul_le_mul_left ((sub_nonneg.mp hl).trans hu) hp
  exact (not_lt_of_ge hle) (hdiag.trans_le (mul_le_mul_of_nonneg_right hs hc.le))

-- Both certificates use the same double roots. Positive integer scaling clears
-- the denominators in the Legendre expansions.
private def testPoly (a u t : ℝ) := a * (t - u) * (t + 0.8)^2 * (t + 0.2)^2

private lemma testPoly_nonpos {a u : ℝ} (ha : 0 ≤ a) (t : ℝ) (ht : t ≤ u) :
    testPoly a u t ≤ 0 :=
  mul_nonpos_of_nonpos_of_nonneg
    (mul_nonpos_of_nonpos_of_nonneg (mul_nonpos_of_nonneg_of_nonpos ha (sub_nonpos.mpr ht))
      (sq_nonneg _)) (sq_nonneg _)

/-- Direction bound for the separated auxiliary neighbours. -/
theorem cap18 {N : ℕ} (x : Fin N → E3) (s : Finset (Fin N))
    (hn : ∀ i ∈ s, ‖x i‖ = 1)
    (hd : ∀ i ∈ s, ∀ j ∈ s, i ≠ j → ⟪x i, x j⟫ ≤ (0.6 : ℝ)) :
    s.card ≤ 18 := by
  refine cap_of x s hn hd (testPoly 196875 0.6) 21126 (by norm_num)
    (by norm_num [testPoly]) (testPoly_nonpos (by norm_num)) ?_
  refine good_eq _ ?_
    (good_add (good_add (good_add (good_add (good_mul (a := 65790) (by norm_num) good_L1)
      (good_mul (a := 47775) (by norm_num) good_L2))
      (good_mul (a := 48475) (by norm_num) good_L3))
      (good_mul (a := 7875) (by norm_num) good_L4))
      (good_mul (a := 3125) (by norm_num) good_L5))
  intro v w _ _
  unfold testPoly L1 L2 L3 L4 L5
  ring

/-- Direction bound after removing the long conflicts. -/
theorem cap14 {N : ℕ} (x : Fin N → E3) (s : Finset (Fin N))
    (hn : ∀ i ∈ s, ‖x i‖ = 1)
    (hd : ∀ i ∈ s, ∀ j ∈ s, i ≠ j → ⟪x i, x j⟫ ≤ (0.545 : ℝ)) :
    s.card ≤ 14 := by
  refine cap_of x s hn hd (testPoly 7875000 0.545) 1133328 (by norm_num)
    (by norm_num [testPoly]) (testPoly_nonpos (by norm_num)) ?_
  refine good_eq _ ?_
    (good_add (good_add (good_add (good_add (good_mul (a := 3289950) (by norm_num) good_L1)
      (good_mul (a := 2225325) (by norm_num) good_L2))
      (good_mul (a := 2112250) (by norm_num) good_L3))
      (good_mul (a := 327375) (by norm_num) good_L4))
      (good_mul (a := 125000) (by norm_num) good_L5))
  intro v w _ _
  unfold testPoly L1 L2 L3 L4 L5
  ring

end
end WC

#print axioms WC.cap18
#print axioms WC.cap14
