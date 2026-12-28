import Basic

namespace WC
open LJ LJ.Shell Finset
open scoped RealInnerProductSpace

/-- Low degree first. The spatial checker verifies positivity of d. -/
structure P4 where
  n0 : ℤ
  n1 : ℤ
  n2 : ℤ
  n3 : ℤ
  n4 : ℤ
  d : ℤ

noncomputable def P4.val (p : P4) (t : ℝ) : ℝ :=
  ((p.n0 : ℝ) + (p.n1 : ℝ) * t + (p.n2 : ℝ) * t ^ 2 +
    (p.n3 : ℝ) * t ^ 3 + (p.n4 : ℝ) * t ^ 4) / (p.d : ℝ)

#print axioms P4.val
end WC
