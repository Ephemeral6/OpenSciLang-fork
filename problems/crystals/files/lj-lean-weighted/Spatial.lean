import Quartic
import SpectralData

/-! Positivity of the unrestricted spatial residual on one piece.
The caller supplies a rational quartic in t = 4*y, scaled by 2^50.
Bounds are in t, while the list of certificate cuts is in y. -/

namespace WC
open LJ LJ.Shell Finset
open scoped RealInnerProductSpace

namespace Space

/-- Clear the quartic denominator, incorporating both the factor 2 and t = 4*y. -/
def residual (q : P4) : List ℤ :=
  add (smul q.d s96) (mul [2*q.n0, 8*q.n1, 32*q.n2, 128*q.n3, 512*q.n4] t96)

theorem residual_eval (q : P4) (hd : 0 < q.d) (y : ℝ) :
    ev (residual q) y = (q.d : ℝ) * (ev s96 y + 2 * q.val (4*y) * ev t96 y) := by
  have h : (0 : ℝ) < q.d := by exact_mod_cast hd
  rw [residual, ev_add, ev_smul, ev_mul, P4.val]
  simp only [ev_cons, ev_nil]
  push_cast
  field_simp
  ring

theorem finish {q : P4} {y : ℝ} (hd : 0 < q.d) (h : 0 ≤ ev (residual q) y) :
    0 ≤ ev s96 y + 2 * q.val (4*y) * ev t96 y := by
  rw [residual_eval q hd] at h
  exact nonneg_of_mul_nonneg_right h (by exact_mod_cast hd)

/-- The strict final comparison covers even the right endpoint of the closed piece.
Outward rounding lets the fast packed-integer tests use small denominators. -/
def cover (K : ℕ) (p : List ℤ) (H D A B : ℤ) : List (ℤ × ℤ) → Bool
  | [] => decide (H * B < 4 * A * D)
  | (N, E) :: l => decide (0 < E) && Fast.testG K p A B N E && cover K p H D N E l

theorem cover_sound {K : ℕ} {p : List ℤ} {H D A B : ℤ} {cuts : List (ℤ × ℤ)}
    (hc : cover K p H D A B cuts = true) (hD : 0 < D) (hB : 0 < B)
    {y : ℝ} (hl : (A : ℝ) ≤ y * B) (hh : 4 * y ≤ (H : ℝ) / D) : 0 ≤ ev p y := by
  induction cuts generalizing A B with
  | nil =>
    simp only [cover, decide_eq_true_eq] at hc
    have he : (H : ℝ) * B < 4 * A * D := by exact_mod_cast hc
    have hd : (0 : ℝ) < D := by exact_mod_cast hD
    have hb : (0 : ℝ) < B := by exact_mod_cast hB
    have h₁ := mul_le_mul_of_nonneg_right ((le_div_iff₀ hd).mp hh) hb.le
    have h₂ := mul_le_mul_of_nonneg_right hl hd.le
    exfalso
    linarith only [he, h₁, h₂]
  | cons b l ih =>
    obtain ⟨N,E⟩ := b
    simp only [cover, Bool.and_eq_true, decide_eq_true_eq] at hc
    obtain ⟨⟨he, ht⟩, hr⟩ := hc
    by_cases hn : y * E < N
    · exact testIv_sound (Fast.testG_sound ht) hB he.le hl hn
    · exact ih hr he (le_of_not_gt hn)

theorem lower {L C A B : ℤ} {y : ℝ} (hC : 0 < C) (hB : 0 < B)
    (h : 4 * A * C ≤ L * B) (hl : (L : ℝ) / C ≤ 4 * y) : (A : ℝ) ≤ y * B := by
  have hc : (0 : ℝ) < C := by exact_mod_cast hC
  have hb : (0 : ℝ) < B := by exact_mod_cast hB
  have he : (4 : ℝ) * A * C ≤ L * B := by exact_mod_cast h
  have ha := mul_le_mul_of_nonneg_right ((div_le_iff₀ hc).mp hl) hb.le
  apply le_of_mul_le_mul_right _ hc
  linarith only [he, ha]

/-- Homogeneous Horner evaluation at an exact rational point. -/
theorem point_eval (p : List ℤ) (n : ℤ) (d : ℕ) (y : ℝ) (hy : (n : ℝ) = y * d) :
    (Fast.hF n d p : ℝ) = (d : ℝ) ^ p.length * ev p y := by
  induction p with
  | nil => simp [Fast.hF]
  | cons a l ih =>
    rw [Fast.hF_cons, List.length_cons, ev_cons]
    push_cast
    rw [ih, hy]
    ring

end Space

def spaceCheck (q : P4) (L C H D : ℤ) (K : ℕ) : List (ℤ × ℤ) → Bool
  | [] => false
  | (A, B) :: cuts =>
    decide (0 < q.d) && decide (0 < C) && decide (0 < D) && decide (0 < B) &&
      decide (4 * A * C ≤ L * B) && Space.cover K (Space.residual q) H D A B cuts

theorem space_sound {q : P4} {L C H D : ℤ} {K : ℕ} {cuts : List (ℤ × ℤ)}
    (h : spaceCheck q L C H D K cuts = true) {y : ℝ}
    (hl : (L : ℝ) / C ≤ 4 * y) (hh : 4 * y ≤ (H : ℝ) / D) :
    0 ≤ ev s96 y + 2 * q.val (4 * y) * ev t96 y := by
  rcases cuts with _ | ⟨⟨A,B⟩,cuts⟩
  · simp [spaceCheck] at h
  simp only [spaceCheck, Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨⟨⟨⟨⟨hd, hC⟩, hD⟩, hB⟩, ha⟩, hc⟩ := h
  exact Space.finish hd (Space.cover_sound hc hD hB (Space.lower hC hB ha hl) hh)

def spaceTail (q : P4) (L C : ℤ) (K : ℕ) : List (ℤ × ℤ) → Bool
  | [] => false
  | (A, B) :: cuts =>
    decide (0 < q.d) && decide (0 < C) && decide (0 < B) && decide (4 * A * C ≤ L * B) &&
      Fast.checkF K (Space.residual q) A B cuts

theorem space_tail_sound {q : P4} {L C : ℤ} {K : ℕ} {cuts : List (ℤ × ℤ)}
    (h : spaceTail q L C K cuts = true) {y : ℝ} (hl : (L : ℝ) / C ≤ 4 * y) :
    0 ≤ ev s96 y + 2 * q.val (4 * y) * ev t96 y := by
  rcases cuts with _ | ⟨⟨A,B⟩,cuts⟩
  · simp [spaceTail] at h
  simp only [spaceTail, Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨⟨⟨⟨hd, hC⟩, hB⟩, ha⟩, hc⟩ := h
  exact Space.finish hd (check_sound (Fast.checkF_sound hc) (Space.lower hC hB ha hl))

def spacePoint (q : P4) (L C : ℤ) : Bool :=
  decide (0 < q.d) && decide (0 < C) &&
    decide (0 ≤ Fast.hF L (4 * C.toNat) (Space.residual q))

theorem space_point_sound {q : P4} {L C : ℤ}
    (h : spacePoint q L C = true) {y : ℝ} (he : 4 * y = (L : ℝ) / C) :
    0 ≤ ev s96 y + 2 * q.val (4 * y) * ev t96 y := by
  simp only [spacePoint, Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨⟨hd, hC⟩, hp⟩ := h
  have hc : (0 : ℝ) < C := by exact_mod_cast hC
  have hn : (C.toNat : ℝ) = C := by exact_mod_cast Int.toNat_of_nonneg hC.le
  have hy : (L : ℝ) = y * ((4 * C.toNat : ℕ) : ℝ) := by
    push_cast
    rw [hn, ← (eq_div_iff hc.ne').mp he]
    ring
  have hpos : (0 : ℝ) < ((4 * C.toNat : ℕ) : ℝ) := by
    push_cast
    rw [hn]
    positivity
  have hz : (0 : ℝ) ≤ Fast.hF L (4 * C.toNat) (Space.residual q) := by exact_mod_cast hp
  rw [Space.point_eval _ _ _ _ hy] at hz
  exact Space.finish hd (nonneg_of_mul_nonneg_right hz (pow_pos hpos _))

#print axioms Space.residual_eval
#print axioms space_sound
#print axioms space_tail_sound
#print axioms space_point_sound
end WC
