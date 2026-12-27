import TB.Main

/-! Checks on the statements.

1. The continuous case `LJ.two_point_method_limit` (record 5100) is the special case of
   `TB.two_point_method_limit_all` obtained by forgetting the continuity hypothesis.
2. Axioms of the interpolation lemmas. -/

example : ∀ (H : EuclideanSpace ℝ (Fin 3) → ℝ), Continuous H →
    (∀ (n : ℕ) (y : Fin n → EuclideanSpace ℝ (Fin 3)) (c : Fin n → ℝ),
      0 ≤ ∑ i, ∑ j, c i * c j * H (y i - y j)) →
    (∀ x, x ≠ 0 → H x ≤ 1 / ‖x‖ ^ 12 - 2 / ‖x‖ ^ 6) →
    -(H 0) / 2 ≤ -(8.941643 : ℝ) :=
  fun H _ hpd hV => TB.two_point_method_limit_all H hpd hV

#print axioms TB.shift_integral
#print axioms TB.I_pd
#print axioms TB.G_pd
#print axioms TB.G_cont
#print axioms TB.G_zero
#print axioms TB.G_le
