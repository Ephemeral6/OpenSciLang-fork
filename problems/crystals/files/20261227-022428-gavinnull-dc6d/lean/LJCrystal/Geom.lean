import LJCrystal.Defs
import LJCrystal.Box

/-!
# Squared distances, lower bounds, and the energy as `½ (x² T₆ − 2 x T₃)`, `x = s⁻⁶`

* FCC: `|latPt n|² = (i+j)² + (i+k)² + (j+k)² ≥ m²`, `m = supN n`.
* HCP (`q = c²`): same sublattice `hsq n q = ((2i+j)² + 3j²)/4 + q k² ≥ (3/4) m²` for `q ≥ 1`;
  cross `hcq n q = (3(2i+j+1)² + (3j+1)²)/12 + q (2k+1)²/4 ≥ (3/4)(m − 1/2)²` for `q ≥ 1`.
-/

open scoped BigOperators
open Finset

namespace LJX
open LJ

/-! ## Squared distances -/

noncomputable def fsq (n : ℤ × ℤ × ℤ) : ℝ :=
  ((n.1 : ℝ) + n.2.1) ^ 2 + ((n.1 : ℝ) + n.2.2) ^ 2 + ((n.2.1 : ℝ) + n.2.2) ^ 2

noncomputable def hsq (n : ℤ × ℤ × ℤ) (q : ℝ) : ℝ :=
  ((2 * (n.1 : ℝ) + n.2.1) ^ 2 + 3 * (n.2.1 : ℝ) ^ 2) / 4 + q * (n.2.2 : ℝ) ^ 2

noncomputable def hcq (n : ℤ × ℤ × ℤ) (q : ℝ) : ℝ :=
  (3 * (2 * (n.1 : ℝ) + n.2.1 + 1) ^ 2 + (3 * (n.2.1 : ℝ) + 1) ^ 2) / 12
    + q * (2 * (n.2.2 : ℝ) + 1) ^ 2 / 4

lemma norm_sq_fcc (n : ℤ × ℤ × ℤ) : ‖latPt fccBasis n‖ ^ 2 = fsq n := by
  rw [EuclideanSpace.real_norm_sq_eq]
  simp [latPt, fccBasis, fsq, Fin.sum_univ_three]

lemma norm_sq_hcp (c : ℝ) (n : ℤ × ℤ × ℤ) : ‖latPt (hcpBasis c) n‖ ^ 2 = hsq n (c ^ 2) := by
  rw [EuclideanSpace.real_norm_sq_eq]
  have h3 : √3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  simp [latPt, hcpBasis, hsq, Fin.sum_univ_three]
  linear_combination ((n.2.1 : ℝ) ^ 2 / 4) * h3

lemma norm_sq_hcp_add (c : ℝ) (n : ℤ × ℤ × ℤ) :
    ‖latPt (hcpBasis c) n + !₂[1 / 2, √3 / 6, c / 2]‖ ^ 2 = hcq n (c ^ 2) := by
  rw [EuclideanSpace.real_norm_sq_eq]
  have h3 : √3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  simp [latPt, hcpBasis, hcq, Fin.sum_univ_three]
  linear_combination ((3 * (n.2.1 : ℝ) + 1) ^ 2 / 36) * h3

lemma norm_sq_hcp_sub (c : ℝ) (n : ℤ × ℤ × ℤ) :
    ‖latPt (hcpBasis c) n - !₂[1 / 2, √3 / 6, c / 2]‖ ^ 2 = hcq (-n) (c ^ 2) := by
  rw [EuclideanSpace.real_norm_sq_eq]
  have h3 : √3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  obtain ⟨i, j, k⟩ := n
  simp [latPt, hcpBasis, hcq, Fin.sum_univ_three]
  linear_combination ((3 * (j : ℝ) - 1) ^ 2 / 36) * h3

/-! ## Lower bounds in terms of `m = supN n` -/

lemma supN_cases (n : ℤ × ℤ × ℤ) :
    ((supN n : ℝ) = |(n.1 : ℝ)| ∨ (supN n : ℝ) = |(n.2.1 : ℝ)| ∨ (supN n : ℝ) = |(n.2.2 : ℝ)|) ∧
    |(n.1 : ℝ)| ≤ supN n ∧ |(n.2.1 : ℝ)| ≤ supN n ∧ |(n.2.2 : ℝ)| ≤ supN n := by
  obtain ⟨a, b, c⟩ := n
  have e : (supN (a, b, c) : ℝ) = max (max |(a : ℝ)| |(b : ℝ)|) |(c : ℝ)| := by
    simp only [supN]; push_cast [Nat.cast_natAbs]; simp
  rw [e]
  refine ⟨?_, le_max_of_le_left (le_max_left _ _), le_max_of_le_left (le_max_right _ _),
    le_max_right _ _⟩
  rcases max_choice (max |(a : ℝ)| |(b : ℝ)|) |(c : ℝ)| with h | h <;> rw [h]
  · rcases max_choice |(a : ℝ)| |(b : ℝ)| with h' | h' <;> rw [h'] <;> simp
  · simp

lemma supN_eq_zero {n : ℤ × ℤ × ℤ} (h : supN n = 0) : n = 0 := by
  obtain ⟨a, b, c⟩ := n
  simp only [supN, Nat.max_eq_zero_iff, Int.natAbs_eq_zero] at h
  obtain ⟨⟨rfl, rfl⟩, rfl⟩ := h
  rfl

lemma fsq_ge (n : ℤ × ℤ × ℤ) : (supN n : ℝ) ^ 2 ≤ fsq n := by
  obtain ⟨hc, ha, hb, hk⟩ := supN_cases n
  obtain ⟨i, j, k⟩ := n
  simp only [fsq] at *
  have e : ((i:ℝ) + j) ^ 2 + (i + k) ^ 2 + (j + k) ^ 2 = i ^ 2 + j ^ 2 + k ^ 2 + (i + j + k) ^ 2 := by
    ring
  rw [e]
  rcases hc with h | h | h <;> rw [h, sq_abs] <;> nlinarith [sq_nonneg ((i:ℝ) + j + k)]

lemma hsq_ge (n : ℤ × ℤ × ℤ) (q : ℝ) (hq : 1 ≤ q) : 3 / 4 * (supN n : ℝ) ^ 2 ≤ hsq n q := by
  obtain ⟨hc, -, -, -⟩ := supN_cases n
  obtain ⟨i, j, k⟩ := n
  simp only [hsq] at *
  have hk : (k : ℝ) ^ 2 ≤ q * (k : ℝ) ^ 2 := by nlinarith [sq_nonneg (k : ℝ)]
  rcases hc with h | h | h <;> rw [h, sq_abs] <;>
    nlinarith [sq_nonneg ((i : ℝ) + 2 * j), sq_nonneg (2 * (i : ℝ) + j), sq_nonneg (j : ℝ),
      sq_nonneg (k : ℝ)]

lemma hsq_pos {n : ℤ × ℤ × ℤ} {q : ℝ} (hq : 1 ≤ q) (hn : n ≠ 0) : 0 < hsq n q := by
  have h1 := hsq_ge n q hq
  have h2 : (supN n : ℝ) ≠ 0 := by
    have : supN n ≠ 0 := fun h => hn (supN_eq_zero h)
    exact_mod_cast this
  have : 0 < (supN n : ℝ) ^ 2 := by positivity
  linarith

lemma hcq_pos (n : ℤ × ℤ × ℤ) {q : ℝ} (hq : 0 ≤ q) : 0 < hcq n q := by
  simp only [hcq]
  have : 0 < (3 * (n.2.1 : ℝ) + 1) ^ 2 := by
    have : (3 * (n.2.1 : ℝ) + 1) ≠ 0 := by
      intro h
      have h' : (3 * n.2.1 + 1 : ℤ) = 0 := by exact_mod_cast h
      omega
    positivity
  positivity

lemma fsq_pos {n : ℤ × ℤ × ℤ} (hn : n ≠ 0) : 0 < fsq n := by
  have h1 := fsq_ge n
  have h2 : (supN n : ℝ) ≠ 0 := by
    have : supN n ≠ 0 := fun h => hn (supN_eq_zero h)
    exact_mod_cast this
  have : 0 < (supN n : ℝ) ^ 2 := by positivity
  linarith

/-- Shifted coordinates: `|t + δ| ≥ m − 1/2` when `|t| = m ≥ 1`, `|δ| ≤ 1/2`. -/
lemma shift_sq {t m δ : ℝ} (ht : |t| = m) (hm : 1 ≤ m) (hδ : |δ| ≤ 1 / 2) :
    (m - 1 / 2) ^ 2 ≤ (t + δ) ^ 2 := by
  have h1 : m - 1 / 2 ≤ |t + δ| := by
    have h2 : |t| - |δ| ≤ |t + δ| := by
      have := abs_sub_abs_le_abs_sub t (-δ)
      simpa [abs_neg, sub_neg_eq_add] using this
    linarith
  have h0 : 0 ≤ m - 1 / 2 := by linarith
  calc (m - 1 / 2) ^ 2 ≤ |t + δ| ^ 2 := by gcongr
    _ = (t + δ) ^ 2 := sq_abs _

lemma hcq_ge (n : ℤ × ℤ × ℤ) (q : ℝ) (hq : 1 ≤ q) (hm : 1 ≤ supN n) :
    3 / 4 * ((supN n : ℝ) - 1 / 2) ^ 2 ≤ hcq n q := by
  obtain ⟨hc, -, -, -⟩ := supN_cases n
  have hm' : (1 : ℝ) ≤ supN n := by exact_mod_cast hm
  obtain ⟨i, j, k⟩ := n
  simp only [hcq] at *
  set m : ℝ := (supN (i, j, k) : ℝ)
  -- `hcq = u² + u w + w² + q (k + 1/2)²` with `u = i + 1/3`, `w = j + 1/3`
  have e : (3 * (2 * (i : ℝ) + j + 1) ^ 2 + (3 * (j : ℝ) + 1) ^ 2) / 12 + q * (2 * (k : ℝ) + 1) ^ 2 / 4
      = ((i : ℝ) + 1 / 3) ^ 2 + ((i : ℝ) + 1 / 3) * ((j : ℝ) + 1 / 3) + ((j : ℝ) + 1 / 3) ^ 2
        + q * ((k : ℝ) + 1 / 2) ^ 2 := by ring
  rw [e]
  have hq' : ((k : ℝ) + 1 / 2) ^ 2 ≤ q * ((k : ℝ) + 1 / 2) ^ 2 := by
    nlinarith [sq_nonneg ((k : ℝ) + 1 / 2)]
  have hu := sq_nonneg (((i : ℝ) + 1 / 3) / 2 + ((j : ℝ) + 1 / 3))
  have hw := sq_nonneg (((i : ℝ) + 1 / 3) + ((j : ℝ) + 1 / 3) / 2)
  have h13 : |(1 / 3 : ℝ)| ≤ 1 / 2 := by rw [abs_of_pos (by norm_num)]; norm_num
  have h12 : |(1 / 2 : ℝ)| ≤ 1 / 2 := by rw [abs_of_pos (by norm_num)]
  rcases hc with h | h | h
  · have := shift_sq h.symm hm' h13
    nlinarith [sq_nonneg ((k : ℝ) + 1 / 2)]
  · have := shift_sq h.symm hm' h13
    nlinarith [sq_nonneg ((k : ℝ) + 1 / 2)]
  · have := shift_sq h.symm hm' h12
    nlinarith

/-- From `λ m² ≤ h` with `λ > 0`, `m ≥ 1`: `h⁻ᵖ ≤ λ⁻ᵖ / m⁶` for `p = 3, 6`. -/
lemma inv_pow_le {h lam m : ℝ} (hl : 0 < lam) (hm : 1 ≤ m) (hh : lam * m ^ 2 ≤ h) (p : ℕ)
    (hp : 3 ≤ p) : (h ^ p)⁻¹ ≤ (lam ^ p)⁻¹ / m ^ 6 := by
  have hm0 : 0 < m := by linarith
  have h0 : 0 < lam * m ^ 2 := by positivity
  have hh0 : 0 < h := lt_of_lt_of_le h0 hh
  have e1 : (h ^ p)⁻¹ ≤ ((lam * m ^ 2) ^ p)⁻¹ := by
    gcongr
  have e2 : ((lam * m ^ 2) ^ p)⁻¹ = (lam ^ p)⁻¹ / m ^ (2 * p) := by
    rw [mul_pow, ← pow_mul, mul_inv, div_eq_mul_inv, mul_comm 2 p]
  have e3 : (lam ^ p)⁻¹ / m ^ (2 * p) ≤ (lam ^ p)⁻¹ / m ^ 6 := by
    apply div_le_div_of_nonneg_left (by positivity) (by positivity)
    exact pow_le_pow_right₀ hm (by omega)
  linarith

/-! ## The summands -/

/-- Same-sublattice summand `|v|^{-2p}` (zero at `n = 0`). -/
noncomputable def Fs (p : ℕ) (q : ℝ) (n : ℤ × ℤ × ℤ) : ℝ := if n = 0 then 0 else (hsq n q ^ p)⁻¹

/-- Cross summand `|v|^{-2p}`. -/
noncomputable def Fc (p : ℕ) (q : ℝ) (n : ℤ × ℤ × ℤ) : ℝ := (hcq n q ^ p)⁻¹

/-- FCC summand `|v|^{-2p}` (zero at `n = 0`). -/
noncomputable def Ff (p : ℕ) (n : ℤ × ℤ × ℤ) : ℝ := if n = 0 then 0 else (fsq n ^ p)⁻¹

lemma Fs_nonneg (p : ℕ) {q : ℝ} (hq : 1 ≤ q) (n : ℤ × ℤ × ℤ) : 0 ≤ Fs p q n := by
  unfold Fs; split_ifs with h
  · exact le_rfl
  · have := hsq_pos hq h; positivity

lemma Fc_nonneg (p : ℕ) {q : ℝ} (hq : 0 ≤ q) (n : ℤ × ℤ × ℤ) : 0 ≤ Fc p q n := by
  unfold Fc; have := hcq_pos n hq; positivity

lemma Ff_nonneg (p : ℕ) (n : ℤ × ℤ × ℤ) : 0 ≤ Ff p n := by
  unfold Ff; split_ifs with h
  · exact le_rfl
  · have := fsq_pos h; positivity

/-- Tail constants. -/
noncomputable def tailF (K : ℕ) : ℝ := 26 * 1 / (3 * (K : ℝ) ^ 3)

noncomputable def cS : ℝ := ((3 / 4 : ℝ) ^ 3)⁻¹

noncomputable def cC (K : ℕ) : ℝ := ((3 / 4 * ((2 * K + 1) / (2 * K + 2)) ^ 2 : ℝ) ^ 3)⁻¹

noncomputable def tailH (K : ℕ) : ℝ := 26 * cS / (3 * (K : ℝ) ^ 3) + 26 * cC K / (3 * (K : ℝ) ^ 3)

lemma Ff_tail (K : ℕ) (hK : 1 ≤ K) (p : ℕ) (hp : 3 ≤ p) :
    Summable (Ff p) ∧ ∑' n, Ff p n ≤ ∑ n ∈ box K, Ff p n + 26 * 1 / (3 * (K : ℝ) ^ 3) := by
  apply tail_le _ (Ff_nonneg p) K hK 1 zero_le_one
  intro n hn
  have hn0 : n ≠ 0 := by rintro rfl; simp [supN] at hn
  have hm : (1 : ℝ) ≤ supN n := by exact_mod_cast (show 1 ≤ supN n by omega)
  have := inv_pow_le (lam := 1) one_pos hm (by simpa using fsq_ge n) p hp
  simpa [Ff, hn0] using this

lemma Fs_tail (K : ℕ) (hK : 1 ≤ K) (p : ℕ) (hp : 3 ≤ p) {q : ℝ} (hq : 1 ≤ q) :
    Summable (Fs p q) ∧ ∑' n, Fs p q n ≤ ∑ n ∈ box K, Fs p q n
      + 26 * ((3 / 4 : ℝ) ^ p)⁻¹ / (3 * (K : ℝ) ^ 3) := by
  apply tail_le _ (Fs_nonneg p hq) K hK _ (by positivity)
  intro n hn
  have hn0 : n ≠ 0 := by rintro rfl; simp [supN] at hn
  have hm : (1 : ℝ) ≤ supN n := by exact_mod_cast (show 1 ≤ supN n by omega)
  have := inv_pow_le (lam := 3 / 4) (by norm_num) hm (hsq_ge n q hq) p hp
  simpa [Fs, hn0] using this

lemma Fc_tail (K : ℕ) (hK : 1 ≤ K) (p : ℕ) (hp : 3 ≤ p) {q : ℝ} (hq : 1 ≤ q) :
    Summable (Fc p q) ∧ ∑' n, Fc p q n ≤ ∑ n ∈ box K, Fc p q n
      + 26 * ((3 / 4 * ((2 * K + 1) / (2 * K + 2)) ^ 2 : ℝ) ^ p)⁻¹ / (3 * (K : ℝ) ^ 3) := by
  apply tail_le _ (Fc_nonneg p (by linarith)) K hK _ (by positivity)
  intro n hn
  have hm1 : 1 ≤ supN n := by omega
  have hm : (1 : ℝ) ≤ supN n := by exact_mod_cast hm1
  have hKm : (K : ℝ) + 1 ≤ supN n := by exact_mod_cast (show K + 1 ≤ supN n by omega)
  have h1 := hcq_ge n q hq hm1
  -- `(m − 1/2) ≥ m (2K+1)/(2K+2)` for `m ≥ K + 1`
  have h2 : (supN n : ℝ) * ((2 * K + 1) / (2 * K + 2)) ≤ (supN n : ℝ) - 1 / 2 := by
    rw [mul_div_assoc', div_le_iff₀ (by positivity)]
    nlinarith
  have h3 : 0 ≤ (supN n : ℝ) * ((2 * K + 1) / (2 * K + 2)) := by positivity
  have h4 : 3 / 4 * ((2 * K + 1) / (2 * K + 2)) ^ 2 * (supN n : ℝ) ^ 2 ≤ hcq n q := by
    have : ((supN n : ℝ) * ((2 * K + 1) / (2 * K + 2))) ^ 2 ≤ ((supN n : ℝ) - 1 / 2) ^ 2 := by
      gcongr
    nlinarith
  exact inv_pow_le (by positivity) hm h4 p hp

/-! ## The energy as a function of the two lattice sums -/

lemma V_mul (s r : ℝ) :
    V (s * r) = ((s ^ 6)⁻¹) ^ 2 * ((r ^ 2) ^ 6)⁻¹ - 2 * (s ^ 6)⁻¹ * ((r ^ 2) ^ 3)⁻¹ := by
  unfold V
  rw [one_div, div_eq_mul_inv]
  ring

/-- Generic splitting of `Σ' V(s |w n|)`. -/
lemma tsum_V (w : ℤ × ℤ × ℤ → E3) (s : ℝ) (F3 F6 : ℤ × ℤ × ℤ → ℝ)
    (h3 : ∀ n, F3 n = if w n = 0 then 0 else ((‖w n‖ ^ 2) ^ 3)⁻¹)
    (h6 : ∀ n, F6 n = if w n = 0 then 0 else ((‖w n‖ ^ 2) ^ 6)⁻¹)
    (hs3 : Summable F3) (hs6 : Summable F6) :
    ∑' n, (if w n = 0 then 0 else V (s * ‖w n‖))
      = ((s ^ 6)⁻¹) ^ 2 * ∑' n, F6 n - 2 * (s ^ 6)⁻¹ * ∑' n, F3 n := by
  have e : ∀ n, (if w n = 0 then 0 else V (s * ‖w n‖))
      = ((s ^ 6)⁻¹) ^ 2 * F6 n - 2 * (s ^ 6)⁻¹ * F3 n := by
    intro n
    rw [h3, h6]
    split_ifs <;> simp [V_mul]
  simp_rw [e]
  rw [Summable.tsum_sub (hs6.mul_left _) (hs3.mul_left _), Summable.tsum_mul_left _ hs6,
    Summable.tsum_mul_left _ hs3]

/-- FCC energy in terms of `T_p = Σ' Ff p`. -/
lemma fccEnergy_eq (s : ℝ) :
    fccEnergy s = (((s ^ 6)⁻¹) ^ 2 * ∑' n, Ff 6 n - 2 * (s ^ 6)⁻¹ * ∑' n, Ff 3 n) / 2 := by
  have hz : ∀ n, latPt fccBasis n = 0 ↔ n = 0 := by
    intro n
    constructor
    · intro h
      by_contra hn
      have h1 := fsq_pos hn
      rw [← norm_sq_fcc, h] at h1
      simp at h1
    · rintro rfl; simp [latPt]
  have key := tsum_V (latPt fccBasis) s (Ff 3) (Ff 6)
    (fun n => by simp only [Ff, hz, norm_sq_fcc])
    (fun n => by simp only [Ff, hz, norm_sq_fcc])
    (Ff_tail 1 le_rfl 3 le_rfl).1 (Ff_tail 1 le_rfl 6 (by norm_num)).1
  simp only [fccEnergy, energyPerParticle, fccSites, Fin.sum_univ_one, Matrix.cons_val_fin_one,
    add_zero, sub_zero]
  rw [key]
  push_cast
  ring

set_option maxHeartbeats 2000000 in
/-- HCP energy in terms of `T_p = Σ' Fs p q + Σ' Fc p q`, `q = c²`, `c ≥ 1`. -/
lemma hcpEnergy_eq (c s : ℝ) (hc : 1 ≤ c) :
    hcpEnergy c s = (((s ^ 6)⁻¹) ^ 2 * (∑' n, Fs 6 (c ^ 2) n + ∑' n, Fc 6 (c ^ 2) n)
      - 2 * (s ^ 6)⁻¹ * (∑' n, Fs 3 (c ^ 2) n + ∑' n, Fc 3 (c ^ 2) n)) / 2 := by
  have hq : 1 ≤ c ^ 2 := by nlinarith
  have hz : ∀ n, latPt (hcpBasis c) n = 0 ↔ n = 0 := by
    intro n
    constructor
    · intro h
      by_contra hn
      have h1 := hsq_pos hq hn
      rw [← norm_sq_hcp, h] at h1
      simp at h1
    · rintro rfl; simp [latPt]
  have hza : ∀ n, latPt (hcpBasis c) n + !₂[1 / 2, √3 / 6, c / 2] ≠ 0 := by
    intro n h
    have h1 := hcq_pos n (show 0 ≤ c ^ 2 by positivity)
    rw [← norm_sq_hcp_add, h] at h1
    simp at h1
  have hzs : ∀ n, latPt (hcpBasis c) n - !₂[1 / 2, √3 / 6, c / 2] ≠ 0 := by
    intro n h
    have h1 := hcq_pos (-n) (show 0 ≤ c ^ 2 by positivity)
    rw [← norm_sq_hcp_sub, h] at h1
    simp at h1
  have s3 := (Fs_tail 1 le_rfl 3 le_rfl hq).1
  have s6 := (Fs_tail 1 le_rfl 6 (by norm_num) hq).1
  have c3 := (Fc_tail 1 le_rfl 3 le_rfl hq).1
  have c6 := (Fc_tail 1 le_rfl 6 (by norm_num) hq).1
  have kS := tsum_V (latPt (hcpBasis c)) s (Fs 3 (c ^ 2)) (Fs 6 (c ^ 2))
    (fun n => by simp only [Fs, hz, norm_sq_hcp])
    (fun n => by simp only [Fs, hz, norm_sq_hcp]) s3 s6
  have kA := tsum_V (fun n => latPt (hcpBasis c) n + !₂[1 / 2, √3 / 6, c / 2]) s
    (Fc 3 (c ^ 2)) (Fc 6 (c ^ 2))
    (fun n => by simp only [Fc]; rw [if_neg (hza n), norm_sq_hcp_add])
    (fun n => by simp only [Fc]; rw [if_neg (hza n), norm_sq_hcp_add]) c3 c6
  have kN := tsum_V (fun n => latPt (hcpBasis c) n - !₂[1 / 2, √3 / 6, c / 2]) s
    (fun n => Fc 3 (c ^ 2) (-n)) (fun n => Fc 6 (c ^ 2) (-n))
    (fun n => by simp only [Fc]; rw [if_neg (hzs n), norm_sq_hcp_sub])
    (fun n => by simp only [Fc]; rw [if_neg (hzs n), norm_sq_hcp_sub])
    ((Equiv.neg (ℤ × ℤ × ℤ)).summable_iff.2 c3) ((Equiv.neg (ℤ × ℤ × ℤ)).summable_iff.2 c6)
  have n3 : ∑' n, Fc 3 (c ^ 2) (-n) = ∑' n, Fc 3 (c ^ 2) n :=
    (Equiv.neg (ℤ × ℤ × ℤ)).tsum_eq (Fc 3 (c ^ 2))
  have n6 : ∑' n, Fc 6 (c ^ 2) (-n) = ∑' n, Fc 6 (c ^ 2) n :=
    (Equiv.neg (ℤ × ℤ × ℤ)).tsum_eq (Fc 6 (c ^ 2))
  rw [n3, n6] at kN
  have e00 : ∀ n, latPt (hcpBasis c) n + hcpSites c 0 - hcpSites c 0 = latPt (hcpBasis c) n := by
    intro n; abel
  have e11 : ∀ n, latPt (hcpBasis c) n + hcpSites c 1 - hcpSites c 1 = latPt (hcpBasis c) n := by
    intro n; abel
  have e01 : ∀ n, latPt (hcpBasis c) n + hcpSites c 1 - hcpSites c 0
      = latPt (hcpBasis c) n + !₂[1 / 2, √3 / 6, c / 2] := by
    intro n; simp [hcpSites]
  have e10 : ∀ n, latPt (hcpBasis c) n + hcpSites c 0 - hcpSites c 1
      = latPt (hcpBasis c) n - !₂[1 / 2, √3 / 6, c / 2] := by
    intro n; simp [hcpSites]
  unfold hcpEnergy energyPerParticle
  rw [Fin.sum_univ_two, Fin.sum_univ_two, Fin.sum_univ_two]
  simp only [e00, e11, e01, e10]
  rw [kS, kA, kN]
  push_cast
  ring

end LJX
