import SpectralData

/-! Degree-96 weighted-centres certificate. The spectral cuts cover [0,∞).
The final bridge is pointwise and leaves the choice of correction to the caller. -/

namespace WC
open LJ LJ.Shell Finset
open scoped RealInnerProductSpace

set_option maxRecDepth 100000

theorem spec96_ok : check poly96 0 1 specCuts96 = true :=
  Fast.checkF_sound (K := 1232) (by decide +kernel)

theorem spectrum96 (x : ℝ) (hx : 0 ≤ x) : 0 ≤ LJ.ev poly96 x :=
  check_sound spec96_ok (by simpa using hx)

/-- The zero constant term in the radial weight leaves one trailing zero. -/
theorem w96_list : sumG (0 :: 0 :: poly96) 0 = w96 ++ [0] := by decide +kernel

private theorem ev_pad96 (p q : List ℤ) (y : ℝ) (hq : ev q y = 0) :
    ev (p ++ q) y = ev p y := by
  induction p with
  | nil => simp [hq]
  | cons a p ih => simp [ih]

theorem w96_eq (y : ℝ) : ev (sumG (0 :: 0 :: poly96) 0) y = ev w96 y := by
  rw [w96_list]
  exact ev_pad96 _ _ _ (by simp)

/-- As in Near, pad the shorter polynomial to the same length as t96. -/
theorem s96_eq : s96 = add (smul (den96 * 2 ^ 51) (pow [1, 1] 100))
    (add (smul (-(den96 * 2 ^ 51 * 128)) (0 :: 0 :: 0 :: pow [1, 1] 100))
      (smul (-(2 ^ 51 * 4096)) (0 :: 0 :: 0 :: 0 :: 0 :: 0 :: w96))) ++ [0, 0, 0] := by
  decide +kernel

theorem t96_eq : t96 = smul (den96 * 4096)
    (0 :: 0 :: 0 :: 0 :: 0 :: 0 :: pow [1, 1] 100) := by
  decide +kernel

theorem s96_eval (y : ℝ) :
    ev s96 y = den96 * 2 ^ 51 * ((1 + y) ^ 100 - 128 * y ^ 3 * (1 + y) ^ 100)
      - 2 ^ 51 * 4096 * y ^ 6 * ev w96 y := by
  rw [s96_eq, ev_pad96 _ [0, 0, 0] y (by simp)]
  simp only [ev_add, ev_smul, ev_cons, ev_pow, ev_nil, Int.cast_zero, Int.cast_one,
    mul_zero, mul_one, add_zero, zero_add]
  push_cast
  generalize (1 + y) ^ 100 = U
  ring

theorem t96_eval (y : ℝ) :
    ev t96 y = den96 * 4096 * y ^ 6 * (1 + y) ^ 100 := by
  rw [t96_eq]
  simp only [ev_smul, ev_cons, ev_pow, ev_nil, Int.cast_zero, Int.cast_one,
    mul_zero, mul_one, add_zero, zero_add]
  push_cast
  generalize (1 + y) ^ 100 = U
  ring

theorem t96_nonneg (y : ℝ) : 0 ≤ ev t96 y := by
  have hd : (0 : ℝ) < den96 := by exact_mod_cast den96_pos
  rw [t96_eval]
  positivity

theorem polyform96 {r v : ℝ} (hr : 0 < r)
    (h : 0 ≤ ev s96 ((r / 2) ^ 2) + 2 * v * ev t96 ((r / 2) ^ 2)) :
    ev (sumG (0 :: 0 :: poly96) 0) ((r / 2) ^ 2)
      ≤ den96 * (V r + v / 2 ^ 50) * (1 + (r / 2) ^ 2) ^ (poly96.length + 3) := by
  rw [w96_eq, len96]
  rw [s96_eval, t96_eval] at h
  exact LJ.Lower.polyform hr rfl h

#print axioms den96_pos
#print axioms len96
#print axioms value96
#print axioms spectrum96
#print axioms w96_list
#print axioms w96_eq
#print axioms s96_eq
#print axioms t96_eq
#print axioms s96_eval
#print axioms t96_eval
#print axioms t96_nonneg
#print axioms polyform96

end WC
