import LJCrystal.Geom

/-!
# From kernel box sums to energy bounds

* `fcc_bound`: FCC energy `≥ −B` at every scale, given the kernel sums `fccS3`, `fccS6`.
* `hcp_interval`: HCP energy `≥ −B` for every axial ratio `c ∈ [p₁/r₁, p₂/r₂]` (`p₁ ≥ r₁`) and
  every scale.  Each summand is convex in `q = c²`: `T₃` is bounded by the chord between the
  two ends, `T₆` by the tangent at the right end.  The resulting condition is convex minus
  linear in `q`, so the two end conditions `h1`, `h2` suffice.
* `hcp_ray`: HCP energy `≥ −B` for every `c ≥ p₁/r₁`, using only in-plane terms for `T₆`.
-/

open scoped BigOperators
open Finset

namespace LJX
open LJ

/-! ## Rounding -/

lemma le_cdiv (a b : ℕ) (hb : 0 < b) : (a : ℝ) / b ≤ (cdiv a b : ℝ) := by
  unfold cdiv
  have h1 := Nat.div_add_mod (a + b - 1) b
  have h2 := Nat.mod_lt (a + b - 1) hb
  have h3 : a ≤ b * ((a + b - 1) / b) := by
    generalize hX : b * ((a + b - 1) / b) = X at h1 ⊢
    generalize (a + b - 1) % b = m at h1 h2
    omega
  rw [div_le_iff₀ (by exact_mod_cast hb)]
  have := (Nat.cast_le (α := ℝ)).2 h3
  push_cast at this
  linarith

lemma cdiv_zero (a : ℕ) : cdiv a 0 = 0 := by simp [cdiv]

lemma D_pos {h : ℝ} {D x : ℕ} (hx : 0 < x) (hh : (x : ℝ) = D * h) : (0 : ℝ) < D := by
  rcases Nat.eq_zero_or_pos D with h0 | h0
  · rw [h0] at hh; simp at hh; omega
  · exact_mod_cast h0

lemma inv_pow_le_cdiv {h : ℝ} {D x : ℕ} (hx : 0 < x) (hh : (x : ℝ) = D * h) (p : ℕ) :
    (h ^ p)⁻¹ ≤ (cdiv (Q * D ^ p) (x ^ p) : ℝ) / Q := by
  have hD := D_pos hx hh
  have hx' : (0 : ℝ) < x := by exact_mod_cast hx
  have hQ : (0 : ℝ) < Q := by unfold Q; positivity
  have e : (h ^ p)⁻¹ = ((Q * D ^ p : ℕ) : ℝ) / ((x ^ p : ℕ) : ℝ) / Q := by
    rw [show h = x / D by field_simp; linarith, div_pow, inv_div]
    push_cast
    field_simp
  rw [e]
  exact div_le_div_of_nonneg_right (le_cdiv _ _ (by positivity)) hQ.le

lemma floor_le_inv_pow {h : ℝ} {D x : ℕ} (hx : 0 < x) (hh : (x : ℝ) = D * h) (p : ℕ) :
    ((Q * D ^ p / x ^ p : ℕ) : ℝ) / Q ≤ (h ^ p)⁻¹ := by
  have hD := D_pos hx hh
  have hx' : (0 : ℝ) < x := by exact_mod_cast hx
  have hQ : (0 : ℝ) < Q := by unfold Q; positivity
  have e : (h ^ p)⁻¹ = ((Q * D ^ p : ℕ) : ℝ) / ((x ^ p : ℕ) : ℝ) / Q := by
    rw [show h = x / D by field_simp; linarith, div_pow, inv_div]
    push_cast
    field_simp
  rw [e]
  exact div_le_div_of_nonneg_right Nat.cast_div_le hQ.le

lemma floor_le_w_inv_pow {h : ℝ} {D x w e : ℕ} (hx : 0 < x) (he : 0 < e)
    (hh : (x : ℝ) = D * h) (p : ℕ) :
    ((Q * w * D ^ p / (e * x ^ p) : ℕ) : ℝ) / Q ≤ (w : ℝ) / e * (h ^ p)⁻¹ := by
  have hD := D_pos hx hh
  have hx' : (0 : ℝ) < x := by exact_mod_cast hx
  have he' : (0 : ℝ) < e := by exact_mod_cast he
  have hQ : (0 : ℝ) < Q := by unfold Q; positivity
  have e1 : (w : ℝ) / e * (h ^ p)⁻¹ = ((Q * w * D ^ p : ℕ) : ℝ) / ((e * x ^ p : ℕ) : ℝ) / Q := by
    rw [show h = x / D by field_simp; linarith, div_pow, inv_div]
    push_cast
    field_simp
  rw [e1]
  exact div_le_div_of_nonneg_right Nat.cast_div_le hQ.le

lemma cast_toNat {E : ℤ} (h : 0 ≤ E) : ((E.toNat : ℕ) : ℝ) = (E : ℝ) := by
  rw [show ((E.toNat : ℕ) : ℝ) = ((E.toNat : ℤ) : ℝ) by norm_cast, Int.toNat_of_nonneg h]

/-! ## Linking the kernel numerators with the squared distances -/

lemma hxs_cast (p r : ℕ) (hr : 0 < r) (n : ℤ × ℤ × ℤ) :
    (hxs p r n.1 n.2.1 n.2.2 : ℝ) = ((4 * (r * r) : ℕ) : ℝ) * hsq n (((p : ℝ) / r) ^ 2) := by
  obtain ⟨i, j, k⟩ := n
  unfold hxs
  rw [cast_toNat (add_nonneg (mul_nonneg (by positivity) (add_nonneg (mul_self_nonneg _)
    (mul_nonneg (by norm_num) (mul_self_nonneg _)))) (mul_nonneg (mul_nonneg (by norm_num)
    (by positivity)) (mul_self_nonneg _)))]
  have hr' : (r : ℝ) ≠ 0 := by positivity
  simp only [hsq]
  push_cast
  field_simp
  try ring

lemma hxc_cast (p r : ℕ) (hr : 0 < r) (n : ℤ × ℤ × ℤ) :
    (hxc p r n.1 n.2.1 n.2.2 : ℝ) = ((12 * (r * r) : ℕ) : ℝ) * hcq n (((p : ℝ) / r) ^ 2) := by
  obtain ⟨i, j, k⟩ := n
  unfold hxc
  rw [cast_toNat (add_nonneg (mul_nonneg (by positivity) (add_nonneg (mul_nonneg (by norm_num)
    (mul_self_nonneg _)) (mul_self_nonneg _))) (mul_nonneg (mul_nonneg (by norm_num)
    (by positivity)) (mul_self_nonneg _)))]
  have hr' : (r : ℝ) ≠ 0 := by positivity
  simp only [hcq]
  push_cast
  field_simp
  try ring

lemma q_ge_one {p r : ℕ} (hr : 0 < r) (hpr : r ≤ p) : 1 ≤ ((p : ℝ) / r) ^ 2 := by
  have hr' : (0 : ℝ) < r := by exact_mod_cast hr
  have : (1 : ℝ) ≤ p / r := by rw [le_div_iff₀ hr']; simpa using (show (r : ℝ) ≤ p by exact_mod_cast hpr)
  nlinarith

lemma hxs_pos {p r : ℕ} (hr : 0 < r) (hpr : r ≤ p) {n : ℤ × ℤ × ℤ} (hn : n ≠ 0) :
    0 < hxs p r n.1 n.2.1 n.2.2 := by
  have h := hxs_cast p r hr n
  have h1 := hsq_pos (q_ge_one hr hpr) hn
  have : (0 : ℝ) < (hxs p r n.1 n.2.1 n.2.2 : ℝ) := by rw [h]; positivity
  exact_mod_cast this

lemma hxc_pos {p r : ℕ} (hr : 0 < r) (n : ℤ × ℤ × ℤ) : 0 < hxc p r n.1 n.2.1 n.2.2 := by
  have h := hxc_cast p r hr n
  have h1 := hcq_pos n (show (0 : ℝ) ≤ ((p : ℝ) / r) ^ 2 by positivity)
  have : (0 : ℝ) < (hxc p r n.1 n.2.1 n.2.2 : ℝ) := by rw [h]; positivity
  exact_mod_cast this

/-! ## Box sums -/

lemma box3_le (K p r : ℕ) (hr : 0 < r) (hpr : r ≤ p) :
    ∑ n ∈ box K, (Fs 3 (((p : ℝ) / r) ^ 2) n + Fc 3 (((p : ℝ) / r) ^ 2) n)
      ≤ (hS3 K p r : ℝ) / Q := by
  rw [hS3, boxSum_cast, sum_div]
  apply sum_le_sum
  intro n _
  push_cast
  rw [add_div]
  apply add_le_add
  · unfold Fs
    split_ifs with hn
    · positivity
    · exact inv_pow_le_cdiv (hxs_pos hr hpr hn) (hxs_cast p r hr n) 3
  · exact inv_pow_le_cdiv (hxc_pos hr n) (hxc_cast p r hr n) 3

/-- Tangent-line inequality for `x ↦ x⁻⁶`. -/
lemma tangent6 {x y : ℝ} (hx : 0 < x) (hy : 0 < y) :
    (y ^ 6)⁻¹ + 6 * (y ^ 7)⁻¹ * (y - x) ≤ (x ^ 6)⁻¹ := by
  have key : (x ^ 6)⁻¹ - ((y ^ 6)⁻¹ + 6 * (y ^ 7)⁻¹ * (y - x))
      = (y - x) ^ 2 * (y ^ 5 + 2 * x * y ^ 4 + 3 * x ^ 2 * y ^ 3 + 4 * x ^ 3 * y ^ 2
        + 5 * x ^ 4 * y + 6 * x ^ 5) / (x ^ 6 * y ^ 7) := by
    field_simp
    ring
  have : 0 ≤ (y - x) ^ 2 * (y ^ 5 + 2 * x * y ^ 4 + 3 * x ^ 2 * y ^ 3 + 4 * x ^ 3 * y ^ 2
        + 5 * x ^ 4 * y + 6 * x ^ 5) / (x ^ 6 * y ^ 7) := by positivity
  linarith

/-- Chord inequality for `x ↦ x⁻³`. -/
lemma chord3 {x y a b : ℝ} (hx : 0 < x) (hy : 0 < y) (ha : 0 ≤ a) (hb : 0 ≤ b) (hab : a + b = 1) :
    ((a * x + b * y) ^ 3)⁻¹ ≤ a * (x ^ 3)⁻¹ + b * (y ^ 3)⁻¹ := by
  have := (convexOn_zpow (𝕜 := ℝ) (-3)).2 (Set.mem_Ioi.2 hx) (Set.mem_Ioi.2 hy) ha hb hab
  simpa [zpow_neg, smul_eq_mul] using this

/-- Lower bound for the box part of `T₆(q)` by the tangent at `q₂ = (p/r)²`. -/
lemma box6_ge (K p r : ℕ) (hr : 0 < r) (hpr : r ≤ p) (q : ℝ) (hq : 1 ≤ q)
    (hq2 : q ≤ ((p : ℝ) / r) ^ 2) :
    (hS6 K p r : ℝ) / Q + (((p : ℝ) / r) ^ 2 - q) * ((hS7 K p r : ℝ) / Q)
      ≤ ∑ n ∈ box K, (Fs 6 q n + Fc 6 q n) := by
  set q2 := ((p : ℝ) / r) ^ 2 with hq2def
  have hq2' : 1 ≤ q2 := q_ge_one hr hpr
  rw [hS6, hS7, boxSum_cast, boxSum_cast, sum_div, sum_div, mul_sum, ← sum_add_distrib]
  apply sum_le_sum
  intro n _
  obtain ⟨i, j, k⟩ := n
  push_cast
  have hd : 0 ≤ q2 - q := by linarith
  -- same sublattice
  have hS : ((Q * (4 * (r * r)) ^ 6 / hxs p r i j k ^ 6 : ℕ) : ℝ) / Q
      + (q2 - q) * (((Q * (6 * (k * k).toNat) * (4 * (r * r)) ^ 7 / (1 * hxs p r i j k ^ 7) : ℕ) : ℝ) / Q)
      ≤ Fs 6 q (i, j, k) := by
    by_cases hn : ((i, j, k) : ℤ × ℤ × ℤ) = 0
    · have h0 : hxs p r i j k = 0 := by
        simp only [Prod.mk_eq_zero] at hn; obtain ⟨rfl, rfl, rfl⟩ := hn; simp [hxs]
      simp [Fs, hn, h0]
    · have hx := hxs_pos hr hpr hn
      have hc := hxs_cast p r hr (i, j, k)
      have t1 := floor_le_inv_pow hx hc 6
      have t2 := floor_le_w_inv_pow (w := 6 * (k * k).toNat) hx one_pos hc 7
      have hyq := hsq_pos hq2' hn
      have hxq := hsq_pos hq hn
      have tg := tangent6 hxq hyq
      have hdiff : hsq (i, j, k) q2 - hsq (i, j, k) q = (q2 - q) * (k : ℝ) ^ 2 := by
        simp only [hsq]; ring
      have hw : (((6 * (k * k).toNat : ℕ) : ℝ) / ((1 : ℕ) : ℝ)) = 6 * (k : ℝ) ^ 2 := by
        rw [Nat.cast_mul, cast_toNat (mul_self_nonneg k)]; push_cast; ring
      rw [hw] at t2
      rw [← hq2def] at t1 t2
      have m := mul_le_mul_of_nonneg_left t2 hd
      have e : (q2 - q) * (6 * (k : ℝ) ^ 2 * (hsq (i, j, k) q2 ^ 7)⁻¹)
          = 6 * (hsq (i, j, k) q2 ^ 7)⁻¹ * (hsq (i, j, k) q2 - hsq (i, j, k) q) := by
        rw [hdiff]; ring
      simp only [Fs, if_neg hn]
      linarith
  -- cross
  have hC : ((Q * (12 * (r * r)) ^ 6 / hxc p r i j k ^ 6 : ℕ) : ℝ) / Q
      + (q2 - q) * (((Q * (3 * ((2 * k + 1) * (2 * k + 1)).toNat) * (12 * (r * r)) ^ 7
          / (2 * hxc p r i j k ^ 7) : ℕ) : ℝ) / Q)
      ≤ Fc 6 q (i, j, k) := by
    have hx := hxc_pos (p := p) hr (i, j, k)
    have hc := hxc_cast p r hr (i, j, k)
    have t1 := floor_le_inv_pow hx hc 6
    have t2 := floor_le_w_inv_pow (w := 3 * ((2 * k + 1) * (2 * k + 1)).toNat) hx two_pos hc 7
    have hyq := hcq_pos (i, j, k) (show (0 : ℝ) ≤ q2 by linarith)
    have hxq := hcq_pos (i, j, k) (show (0 : ℝ) ≤ q by linarith)
    have tg := tangent6 hxq hyq
    have hdiff : hcq (i, j, k) q2 - hcq (i, j, k) q = (q2 - q) * ((2 * (k : ℝ) + 1) ^ 2 / 4) := by
      simp only [hcq]; ring
    have hw : (((3 * ((2 * k + 1) * (2 * k + 1)).toNat : ℕ) : ℝ) / ((2 : ℕ) : ℝ))
        = 6 * ((2 * (k : ℝ) + 1) ^ 2 / 4) := by
      rw [Nat.cast_mul, cast_toNat (mul_self_nonneg _)]; push_cast; ring
    rw [hw] at t2
    rw [← hq2def] at t1 t2
    have m := mul_le_mul_of_nonneg_left t2 hd
    have e : (q2 - q) * (6 * ((2 * (k : ℝ) + 1) ^ 2 / 4) * (hcq (i, j, k) q2 ^ 7)⁻¹)
        = 6 * (hcq (i, j, k) q2 ^ 7)⁻¹ * (hcq (i, j, k) q2 - hcq (i, j, k) q) := by
      rw [hdiff]; ring
    simp only [Fc]
    linarith
  push_cast at hS hC
  rw [add_div, add_div, mul_add]
  linarith

/-! ## The energy bound from the two lattice sums -/

lemma energy_ge {T3 T6 B x : ℝ} (h6 : 0 < T6) (h : T3 ^ 2 ≤ 2 * B * T6) :
    -B ≤ (x ^ 2 * T6 - 2 * x * T3) / 2 := by
  have h' : 0 ≤ T6 * (x ^ 2 * T6 - 2 * x * T3 + 2 * B) := by nlinarith [sq_nonneg (x * T6 - T3)]
  have := (mul_nonneg_iff_of_pos_left h6).1 h'
  linarith

/-! ## FCC -/

set_option maxHeartbeats 1000000 in
theorem fcc_bound (K A B6 : ℕ) (B : ℝ) (hK : 1 ≤ K) (hB : 0 < B)
    (hA : fccS3 K ≤ A) (hB6 : B6 ≤ fccS6 K)
    (h : ((A : ℝ) / Q + 26 * 1 / (3 * (K : ℝ) ^ 3)) ^ 2 ≤ 2 * B * ((B6 : ℝ) / Q)) (s : ℝ) :
    -B ≤ fccEnergy s := by
  have hQ : (0 : ℝ) < Q := by unfold Q; positivity
  obtain ⟨s3, t3⟩ := Ff_tail K hK 3 le_rfl
  obtain ⟨s6, -⟩ := Ff_tail K hK 6 (by norm_num)
  have hfx : ∀ n : ℤ × ℤ × ℤ, (fccX n.1 n.2.1 n.2.2 : ℝ) = ((1 : ℕ) : ℝ) * fsq n := by
    intro n; obtain ⟨i, j, k⟩ := n
    unfold fccX
    rw [cast_toNat (add_nonneg (add_nonneg (mul_self_nonneg _) (mul_self_nonneg _)) (mul_self_nonneg _))]
    simp [fsq]
    try ring
  have hpos : ∀ n : ℤ × ℤ × ℤ, n ≠ 0 → 0 < fccX n.1 n.2.1 n.2.2 := by
    intro n hn
    have : (0 : ℝ) < fccX n.1 n.2.1 n.2.2 := by rw [hfx]; simpa using fsq_pos hn
    exact_mod_cast this
  -- upper bound for T₃
  have b3 : ∑ n ∈ box K, Ff 3 n ≤ (fccS3 K : ℝ) / Q := by
    rw [fccS3, boxSum_cast, sum_div]
    apply sum_le_sum; intro n _
    unfold Ff; split_ifs with hn
    · positivity
    · exact inv_pow_le_cdiv (hpos n hn) (hfx n) 3
  -- lower bound for T₆
  have b6 : (fccS6 K : ℝ) / Q ≤ ∑ n ∈ box K, Ff 6 n := by
    rw [fccS6, boxSum_cast, sum_div]
    apply sum_le_sum; intro n _
    unfold Ff; split_ifs with hn
    · subst hn; simp [fccX]
    · exact floor_le_inv_pow (hpos n hn) (hfx n) 6
  have b6' := s6.sum_le_tsum (box K) (fun n _ => Ff_nonneg 6 n)
  have hA' : (fccS3 K : ℝ) ≤ A := by exact_mod_cast hA
  have hB6' : (B6 : ℝ) ≤ fccS6 K := by exact_mod_cast hB6
  set T3 := ∑' n, Ff 3 n
  set T6 := ∑' n, Ff 6 n
  have hT3 : 0 ≤ T3 := tsum_nonneg (Ff_nonneg 3)
  have hU : T3 ≤ (A : ℝ) / Q + 26 * 1 / (3 * (K : ℝ) ^ 3) := by
    have : (fccS3 K : ℝ) / Q ≤ (A : ℝ) / Q := div_le_div_of_nonneg_right hA' hQ.le
    linarith
  have hL : (B6 : ℝ) / Q ≤ T6 := by
    have : (B6 : ℝ) / Q ≤ (fccS6 K : ℝ) / Q := div_le_div_of_nonneg_right hB6' hQ.le
    linarith
  have htail : 0 < 26 * 1 / (3 * (K : ℝ) ^ 3) := by
    have : (0 : ℝ) < K := by exact_mod_cast hK
    positivity
  have hL0 : 0 < (B6 : ℝ) / Q := by
    have h0 : 0 < ((A : ℝ) / Q + 26 * 1 / (3 * (K : ℝ) ^ 3)) ^ 2 := by
      have : (0 : ℝ) ≤ (A : ℝ) / Q := by positivity
      positivity
    by_contra hc; replace hc := not_lt.1 hc
    have : 2 * B * ((B6 : ℝ) / Q) ≤ 0 := mul_nonpos_of_nonneg_of_nonpos (by positivity) hc
    linarith
  have h6 : 0 < T6 := lt_of_lt_of_le hL0 hL
  have key : T3 ^ 2 ≤ 2 * B * T6 := by
    have h1 : T3 ^ 2 ≤ ((A : ℝ) / Q + 26 * 1 / (3 * (K : ℝ) ^ 3)) ^ 2 := by gcongr
    nlinarith
  rw [fccEnergy_eq]
  exact energy_ge h6 key

/-! ## HCP on a bounded interval of axial ratios -/

set_option maxHeartbeats 1000000 in
theorem hcp_interval (K p1 r1 p2 r2 A1 A2 B6 B7 : ℕ) (B : ℝ) (hK : 1 ≤ K) (hB : 0 < B)
    (hr1 : 0 < r1) (hr2 : 0 < r2) (hp1 : r1 ≤ p1) (hp2 : r2 ≤ p2)
    (hA1 : hS3 K p1 r1 ≤ A1) (hA2 : hS3 K p2 r2 ≤ A2) (hB6 : B6 ≤ hS6 K p2 r2)
    (hB7 : B7 ≤ hS7 K p2 r2)
    (hlt : ((p1 : ℝ) / r1) ^ 2 < ((p2 : ℝ) / r2) ^ 2)
    (h1 : ((A1 : ℝ) / Q + tailH K) ^ 2
      ≤ 2 * B * ((B6 : ℝ) / Q + (((p2 : ℝ) / r2) ^ 2 - ((p1 : ℝ) / r1) ^ 2) * ((B7 : ℝ) / Q)))
    (h2 : ((A2 : ℝ) / Q + tailH K) ^ 2 ≤ 2 * B * ((B6 : ℝ) / Q))
    (c s : ℝ) (hc1 : (p1 : ℝ) / r1 ≤ c) (hc2 : c ≤ (p2 : ℝ) / r2) :
    -B ≤ hcpEnergy c s := by
  have hQ : (0 : ℝ) < Q := by unfold Q; positivity
  have hq1 : 1 ≤ ((p1 : ℝ) / r1) ^ 2 := q_ge_one hr1 hp1
  have hc0 : 1 ≤ c := by
    have : (1 : ℝ) ≤ p1 / r1 := by
      have hr' : (0 : ℝ) < r1 := by exact_mod_cast hr1
      rw [le_div_iff₀ hr']; simpa using (show (r1 : ℝ) ≤ p1 by exact_mod_cast hp1)
    linarith
  set q1 := ((p1 : ℝ) / r1) ^ 2 with hq1def
  set q2 := ((p2 : ℝ) / r2) ^ 2 with hq2def
  set q := c ^ 2 with hqdef
  have hq : 1 ≤ q := by nlinarith
  have hqq1 : q1 ≤ q := by
    have : (0 : ℝ) ≤ p1 / r1 := by positivity
    simp only [hq1def, hqdef]; gcongr
  have hqq2 : q ≤ q2 := by
    simp only [hq2def, hqdef]; gcongr
  have hd : 0 < q2 - q1 := by linarith
  set a := (q2 - q) / (q2 - q1) with ha
  set b := (q - q1) / (q2 - q1) with hb
  have ha0 : 0 ≤ a := div_nonneg (by linarith) hd.le
  have hb0 : 0 ≤ b := div_nonneg (by linarith) hd.le
  have hab : a + b = 1 := by rw [ha, hb, ← add_div]; field_simp; ring
  have hqab : q = a * q1 + b * q2 := by rw [ha, hb]; field_simp; ring
  -- tails
  obtain ⟨ss3, ts3⟩ := Fs_tail K hK 3 le_rfl hq
  obtain ⟨sc3, tc3⟩ := Fc_tail K hK 3 le_rfl hq
  obtain ⟨ss6, -⟩ := Fs_tail K hK 6 (by norm_num) hq
  obtain ⟨sc6, -⟩ := Fc_tail K hK 6 (by norm_num) hq
  -- chord on the box
  have chord : ∑ n ∈ box K, (Fs 3 q n + Fc 3 q n)
      ≤ a * ∑ n ∈ box K, (Fs 3 q1 n + Fc 3 q1 n) + b * ∑ n ∈ box K, (Fs 3 q2 n + Fc 3 q2 n) := by
    rw [mul_sum, mul_sum, ← sum_add_distrib]
    apply sum_le_sum; intro n _
    have hcq' : hcq n q = a * hcq n q1 + b * hcq n q2 := by
      simp only [hcq]; rw [hqab]; linear_combination (-(3 * (2 * (n.1 : ℝ) + n.2.1 + 1) ^ 2
        + (3 * (n.2.1 : ℝ) + 1) ^ 2) / 12) * hab
    have hc := chord3 (hcq_pos n (by linarith : (0:ℝ) ≤ q1)) (hcq_pos n (by linarith : (0:ℝ) ≤ q2))
      ha0 hb0 hab
    rw [← hcq'] at hc
    by_cases hn : n = 0
    · simp only [Fs, Fc, if_pos hn] at *
      linarith
    · have hsq' : hsq n q = a * hsq n q1 + b * hsq n q2 := by
        simp only [hsq]; rw [hqab]; linear_combination
          (-((2 * (n.1 : ℝ) + n.2.1) ^ 2 + 3 * (n.2.1 : ℝ) ^ 2) / 4) * hab
      have hs := chord3 (hsq_pos hq1 hn) (hsq_pos (q := q2) (by linarith) hn) ha0 hb0 hab
      rw [← hsq'] at hs
      simp only [Fs, Fc, if_neg hn]
      linarith
  have bx1 := box3_le K p1 r1 hr1 hp1
  have bx2 := box3_le K p2 r2 hr2 hp2
  have hA1' : (hS3 K p1 r1 : ℝ) / Q ≤ (A1 : ℝ) / Q :=
    div_le_div_of_nonneg_right (by exact_mod_cast hA1) hQ.le
  have hA2' : (hS3 K p2 r2 : ℝ) / Q ≤ (A2 : ℝ) / Q :=
    div_le_div_of_nonneg_right (by exact_mod_cast hA2) hQ.le
  set U1 := (A1 : ℝ) / Q + tailH K
  set U2 := (A2 : ℝ) / Q + tailH K
  set T3 := ∑' n, Fs 3 q n + ∑' n, Fc 3 q n
  set T6 := ∑' n, Fs 6 q n + ∑' n, Fc 6 q n
  have hT3 : T3 ≤ a * U1 + b * U2 := by
    have e : a * U1 + b * U2 = a * ((A1 : ℝ) / Q) + b * ((A2 : ℝ) / Q) + tailH K := by
      simp only [U1, U2]; linear_combination (tailH K) * hab
    rw [e]
    have hbox : ∑ n ∈ box K, (Fs 3 q n + Fc 3 q n) = ∑ n ∈ box K, Fs 3 q n + ∑ n ∈ box K, Fc 3 q n :=
      sum_add_distrib
    have : tailH K = 26 * ((3 / 4 : ℝ) ^ 3)⁻¹ / (3 * (K : ℝ) ^ 3)
        + 26 * ((3 / 4 * ((2 * K + 1) / (2 * K + 2)) ^ 2 : ℝ) ^ 3)⁻¹ / (3 * (K : ℝ) ^ 3) := by
      simp [tailH, cS, cC]
    nlinarith [mul_le_mul_of_nonneg_left (bx1.trans hA1') ha0,
      mul_le_mul_of_nonneg_left (bx2.trans hA2') hb0]
  have hT3' : 0 ≤ T3 := add_nonneg (tsum_nonneg (Fs_nonneg 3 hq)) (tsum_nonneg (Fc_nonneg 3 (by linarith)))
  -- tangent on the box
  have tan := box6_ge K p2 r2 hr2 hp2 q hq hqq2
  have hB6' : (B6 : ℝ) / Q ≤ (hS6 K p2 r2 : ℝ) / Q :=
    div_le_div_of_nonneg_right (by exact_mod_cast hB6) hQ.le
  have hB7' : (B7 : ℝ) / Q ≤ (hS7 K p2 r2 : ℝ) / Q :=
    div_le_div_of_nonneg_right (by exact_mod_cast hB7) hQ.le
  have hT6 : (B6 : ℝ) / Q + (q2 - q) * ((B7 : ℝ) / Q) ≤ T6 := by
    have l1 := ss6.sum_le_tsum (box K) (fun n _ => Fs_nonneg 6 hq n)
    have l2 := sc6.sum_le_tsum (box K) (fun n _ => Fc_nonneg 6 (by linarith) n)
    have hbox : ∑ n ∈ box K, (Fs 6 q n + Fc 6 q n) = ∑ n ∈ box K, Fs 6 q n + ∑ n ∈ box K, Fc 6 q n :=
      sum_add_distrib
    have : (q2 - q) * ((B7 : ℝ) / Q) ≤ (q2 - q) * ((hS7 K p2 r2 : ℝ) / Q) :=
      mul_le_mul_of_nonneg_left hB7' (by linarith)
    linarith
  -- algebra
  have htail : 0 < tailH K := by
    have : (0 : ℝ) < K := by exact_mod_cast hK
    unfold tailH cS cC; positivity
  have hU2 : 0 < U2 := by
    have : (0 : ℝ) ≤ (A2 : ℝ) / Q := by positivity
    simp only [U2]; linarith
  have hL0 : 0 < (B6 : ℝ) / Q := by
    by_contra hc; replace hc := not_lt.1 hc
    have : 0 < U2 ^ 2 := by positivity
    have : 2 * B * ((B6 : ℝ) / Q) ≤ 0 := mul_nonpos_of_nonneg_of_nonpos (by positivity) hc
    linarith
  have hB7pos : 0 ≤ (B7 : ℝ) / Q := by positivity
  have h6 : 0 < T6 := by
    have := mul_nonneg (show (0 : ℝ) ≤ q2 - q by linarith) hB7pos
    linarith
  have hU1 : 0 ≤ U1 := by
    have : (0 : ℝ) ≤ (A1 : ℝ) / Q := by positivity
    simp only [U1]; linarith
  have jensen : (a * U1 + b * U2) ^ 2 ≤ a * U1 ^ 2 + b * U2 ^ 2 := by
    have : a * U1 ^ 2 + b * U2 ^ 2 - (a * U1 + b * U2) ^ 2 = a * b * (U1 - U2) ^ 2 := by
      have hb' : b = 1 - a := by linarith
      rw [hb']; ring
    nlinarith [mul_nonneg (mul_nonneg ha0 hb0) (sq_nonneg (U1 - U2))]
  have hlin : a * (q2 - q1) = q2 - q := by rw [ha]; field_simp
  have key : T3 ^ 2 ≤ 2 * B * T6 := by
    have e1 : T3 ^ 2 ≤ (a * U1 + b * U2) ^ 2 := by gcongr
    have e2 : a * U1 ^ 2 + b * U2 ^ 2
        ≤ 2 * B * ((B6 : ℝ) / Q + (q2 - q) * ((B7 : ℝ) / Q)) := by
      have := add_le_add (mul_le_mul_of_nonneg_left h1 ha0) (mul_le_mul_of_nonneg_left h2 hb0)
      have e3 : a * (2 * B * ((B6 : ℝ) / Q + (q2 - q1) * ((B7 : ℝ) / Q))) + b * (2 * B * ((B6 : ℝ) / Q))
          = 2 * B * ((B6 : ℝ) / Q + (q2 - q) * ((B7 : ℝ) / Q)) := by
        rw [← hlin]; linear_combination (2 * B * ((B6 : ℝ) / Q)) * hab
      linarith
    have e4 : 2 * B * ((B6 : ℝ) / Q + (q2 - q) * ((B7 : ℝ) / Q)) ≤ 2 * B * T6 := by
      gcongr
    linarith
  rw [hcpEnergy_eq c s hc0]
  exact energy_ge h6 key

/-! ## HCP for all large axial ratios -/

set_option maxHeartbeats 1000000 in
theorem hcp_ray (K p1 r1 A1 B6 : ℕ) (B : ℝ) (hK : 1 ≤ K) (hB : 0 < B)
    (hr1 : 0 < r1) (hp1 : r1 ≤ p1) (hA1 : hS3 K p1 r1 ≤ A1) (hB6 : B6 ≤ hS6inf K)
    (h : ((A1 : ℝ) / Q + tailH K) ^ 2 ≤ 2 * B * ((B6 : ℝ) / Q))
    (c s : ℝ) (hc1 : (p1 : ℝ) / r1 ≤ c) : -B ≤ hcpEnergy c s := by
  have hQ : (0 : ℝ) < Q := by unfold Q; positivity
  have hq1 : 1 ≤ ((p1 : ℝ) / r1) ^ 2 := q_ge_one hr1 hp1
  have hc0 : 1 ≤ c := by
    have : (1 : ℝ) ≤ p1 / r1 := by
      have hr' : (0 : ℝ) < r1 := by exact_mod_cast hr1
      rw [le_div_iff₀ hr']; simpa using (show (r1 : ℝ) ≤ p1 by exact_mod_cast hp1)
    linarith
  set q1 := ((p1 : ℝ) / r1) ^ 2 with hq1def
  set q := c ^ 2 with hqdef
  have hq : 1 ≤ q := by nlinarith
  have hqq1 : q1 ≤ q := by
    have : (0 : ℝ) ≤ p1 / r1 := by positivity
    simp only [hq1def, hqdef]; gcongr
  obtain ⟨ss3, ts3⟩ := Fs_tail K hK 3 le_rfl hq
  obtain ⟨sc3, tc3⟩ := Fc_tail K hK 3 le_rfl hq
  obtain ⟨ss6, -⟩ := Fs_tail K hK 6 (by norm_num) hq
  obtain ⟨sc6, -⟩ := Fc_tail K hK 6 (by norm_num) hq
  -- monotonicity on the box
  have mono : ∑ n ∈ box K, (Fs 3 q n + Fc 3 q n) ≤ ∑ n ∈ box K, (Fs 3 q1 n + Fc 3 q1 n) := by
    apply sum_le_sum; intro n _
    have hc : (hcq n q ^ 3)⁻¹ ≤ (hcq n q1 ^ 3)⁻¹ := by
      have h0 := hcq_pos n (show (0 : ℝ) ≤ q1 by linarith)
      have hle : hcq n q1 ≤ hcq n q := by
        simp only [hcq]; nlinarith [sq_nonneg (2 * (n.2.2 : ℝ) + 1)]
      gcongr
    by_cases hn : n = 0
    · simp only [Fs, Fc, if_pos hn] at *; linarith
    · have hs : (hsq n q ^ 3)⁻¹ ≤ (hsq n q1 ^ 3)⁻¹ := by
        have h0 := hsq_pos hq1 hn
        have hle : hsq n q1 ≤ hsq n q := by
          simp only [hsq]; nlinarith [sq_nonneg (n.2.2 : ℝ)]
        gcongr
      simp only [Fs, Fc, if_neg hn]; linarith
  have bx1 := box3_le K p1 r1 hr1 hp1
  have hA1' : (hS3 K p1 r1 : ℝ) / Q ≤ (A1 : ℝ) / Q :=
    div_le_div_of_nonneg_right (by exact_mod_cast hA1) hQ.le
  set T3 := ∑' n, Fs 3 q n + ∑' n, Fc 3 q n
  set T6 := ∑' n, Fs 6 q n + ∑' n, Fc 6 q n
  have hT3 : T3 ≤ (A1 : ℝ) / Q + tailH K := by
    have hbox : ∑ n ∈ box K, (Fs 3 q n + Fc 3 q n) = ∑ n ∈ box K, Fs 3 q n + ∑ n ∈ box K, Fc 3 q n :=
      sum_add_distrib
    have : tailH K = 26 * ((3 / 4 : ℝ) ^ 3)⁻¹ / (3 * (K : ℝ) ^ 3)
        + 26 * ((3 / 4 * ((2 * K + 1) / (2 * K + 2)) ^ 2 : ℝ) ^ 3)⁻¹ / (3 * (K : ℝ) ^ 3) := by
      simp [tailH, cS, cC]
    linarith
  have hT3' : 0 ≤ T3 := add_nonneg (tsum_nonneg (Fs_nonneg 3 hq)) (tsum_nonneg (Fc_nonneg 3 (by linarith)))
  -- in-plane lower bound for T₆
  have inplane : (hS6inf K : ℝ) / Q ≤ ∑ n ∈ box K, Fs 6 q n := by
    rw [hS6inf, boxSum_cast, sum_div]
    apply sum_le_sum; intro n _
    obtain ⟨i, j, k⟩ := n
    simp only
    split_ifs with hk
    · subst hk
      by_cases hn : ((i, j, (0 : ℤ)) : ℤ × ℤ × ℤ) = 0
      · simp only [Prod.mk_eq_zero] at hn; obtain ⟨rfl, rfl, -⟩ := hn; simp [Fs]
      · have hcast : ((((2 * i + j) * (2 * i + j) + 3 * (j * j)).toNat : ℕ) : ℝ)
            = ((4 : ℕ) : ℝ) * hsq (i, j, 0) q := by
          rw [cast_toNat (by nlinarith [mul_self_nonneg (2 * i + j), mul_self_nonneg j])]
          simp only [hsq]; push_cast; ring
        have hx : 0 < ((2 * i + j) * (2 * i + j) + 3 * (j * j)).toNat := by
          have : (0 : ℝ) < ((((2 * i + j) * (2 * i + j) + 3 * (j * j)).toNat : ℕ) : ℝ) := by
            rw [hcast]; have := hsq_pos hq hn; positivity
          exact_mod_cast this
        have := floor_le_inv_pow hx hcast 6
        simp only [Fs, if_neg hn]
        exact this
    · simp only [Nat.cast_zero, zero_div]; exact Fs_nonneg 6 hq _
  have hB6' : (B6 : ℝ) / Q ≤ (hS6inf K : ℝ) / Q :=
    div_le_div_of_nonneg_right (by exact_mod_cast hB6) hQ.le
  have hT6 : (B6 : ℝ) / Q ≤ T6 := by
    have l1 := ss6.sum_le_tsum (box K) (fun n _ => Fs_nonneg 6 hq n)
    have l2 : 0 ≤ ∑' n, Fc 6 q n := tsum_nonneg (Fc_nonneg 6 (by linarith))
    linarith
  have htail : 0 < tailH K := by
    have : (0 : ℝ) < K := by exact_mod_cast hK
    unfold tailH cS cC; positivity
  have hU : 0 < (A1 : ℝ) / Q + tailH K := by
    have : (0 : ℝ) ≤ (A1 : ℝ) / Q := by positivity
    linarith
  have hL0 : 0 < (B6 : ℝ) / Q := by
    by_contra hc; replace hc := not_lt.1 hc
    have : 0 < ((A1 : ℝ) / Q + tailH K) ^ 2 := by positivity
    have : 2 * B * ((B6 : ℝ) / Q) ≤ 0 := mul_nonpos_of_nonneg_of_nonpos (by positivity) hc
    linarith
  have h6 : 0 < T6 := lt_of_lt_of_le hL0 hT6
  have key : T3 ^ 2 ≤ 2 * B * T6 := by
    have e1 : T3 ^ 2 ≤ ((A1 : ℝ) / Q + tailH K) ^ 2 := by gcongr
    nlinarith
  rw [hcpEnergy_eq c s hc0]
  exact energy_ge h6 key

end LJX
