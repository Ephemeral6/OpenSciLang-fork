import Ramp.Core
import Ramp.Defs

/-!
Mid-frequency check. Based on the Taylor and packing proofs of
UknownPerson, record 20261226-151820-uknownperson-5100 (CC BY 4.0).
For cosine coefficients we use a quarter turn of the sine calculation.
-/

namespace Ramp
open LJ LJ.Dual

lemma sumC_length (N : ℕ) (S : List Shell) (Z : List (ℤ × ℤ)) : (sumC N S Z).length = N := by
  have hlen : ∀ (A B : List ℤ), A.length = B.length → (add A B).length = A.length := by
    intro A
    induction A with
    | nil => intro B hB; cases B <;> simp_all [add]
    | cons a A ih => intro B hB; cases B with
      | nil => simp at hB
      | cons b B => simp only [List.length_cons, add] at hB ⊢; rw [ih B (by omega)]
  induction S generalizing Z with
  | nil => simp [sumC, tl_length]
  | cons s S ih => cases Z with
    | nil => simp [sumC, tl_length]
    | cons z Z => rw [sumC, hlen _ _ (by rw [tl_length, ih]), tl_length]

lemma cos_sum_term {S : List Shell} {Z : List (ℤ × ℤ)} {κ e T : ℝ} (h : States S Z κ e)
    (hT : |T| ≤ 1) :
    |ev (sw (sumC N S Z) 0) T
      - g N 0 * U * (S.map fun s => (s.A : ℝ) * Real.cos ((κ + T) * (s.n / Q : ℝ))).sum|
      ≤ g N 0 * U * (S.map fun s => (s.A : ℝ)).sum * η e := by
  induction h with
  | nil => simp [sumC, ev_sw_tl]
  | @cons s z S Z h1 h2 ih =>
    obtain ⟨⟨hA, h0, h6, -, -⟩, hz⟩ := h1
    have h3 := cos_term (A := s.A) h0 h6 hz hT
    rw [sumC, ev_sw_add _ _ (by rw [tl_length, sumC_length])]
    rw [abs_of_nonneg (by exact_mod_cast hA : (0:ℝ) ≤ s.A)] at h3
    simp only [List.map_cons, List.sum_cons]
    rw [abs_le] at h3 ih ⊢
    constructor <;> nlinarith [h3.1, h3.2, ih.1, ih.2]

lemma sumPC_eq {S : List Shell} {Z : List (ℤ × ℤ)} {κ e : ℝ} (h : States S Z κ e) :
    sumPC S Z = pack (sumC N S Z) := by
  induction h with
  | nil => simp only [sumPC, sumC]; decide +kernel
  | @cons s z S Z h1 h2 ih =>
    obtain ⟨⟨-, -, -, -, hc, hs⟩, -⟩ := h1
    rw [sumPC, sumC, pack_add, ih, hc, hs, ← pack_tl]
    congr 3 <;> ring

lemma sumC_mem {S : List Shell} {Z : List (ℤ × ℤ)} {κ e : ℝ} (h : States S Z κ e)
    (he : e ≤ 1 / 100) :
    0 ≤ (S.map Shell.A).sum ∧
      ∀ a ∈ sumC N S Z, |a| ≤ (S.map Shell.A).sum * (2 * U) * (6 * q) ^ N := by
  have hU : 0 < U := by norm_num [U]
  have hq : 1 ≤ 6 * q := by norm_num [q]
  induction h with
  | nil =>
    refine ⟨by simp, fun a ha => ?_⟩
    simpa using mem_tl (K := 0) hq N (n := 0) (x := 0) (y := 0) (by simp; linarith)
      le_rfl (by simp) (by simp) a ha
  | @cons s z S Z h1 h2 ih =>
    obtain ⟨⟨hA, h0, h6, -, -⟩, hz⟩ := h1
    obtain ⟨g1, g2⟩ := good_int hz he
    simp only [List.map_cons, List.sum_cons]
    refine ⟨by linarith [ih.1], fun a ha => ?_⟩
    have e1 : (s.A + (S.map Shell.A).sum) * (2 * U) * (6 * q) ^ N
        = s.A * (2 * U) * (6 * q) ^ N + (S.map Shell.A).sum * (2 * U) * (6 * q) ^ N := by ring
    rw [e1]
    refine mem_add (mem_tl hq N (by rw [abs_of_nonneg h0]; exact h6) (by positivity) ?_ ?_) ih.2
      (by positivity) (mul_nonneg (mul_nonneg ih.1 (by positivity)) (by positivity)) a ha
    · try rw [abs_neg]
      rw [abs_mul, abs_of_nonneg hA]; gcongr
    · try rw [abs_neg]
      rw [abs_mul, abs_of_nonneg hA]; gcongr

lemma unpackC_eq {S : List Shell} {Z : List (ℤ × ℤ)} {κ e : ℝ} (h : States S Z κ e)
    (he : e ≤ 1 / 100) (hb : (S.map Shell.A).sum * (2 * U) * (6 * q) ^ N < 2 ^ 639) :
    unpack N (sumPC S Z) = sumC N S Z := by
  have h1 := unpack_pack (sumC N S Z) fun a ha => ((sumC_mem h he).2 a ha).trans_lt hb
  rwa [sumC_length, ← sumPC_eq h] at h1

theorem poly_sound {D sA sP sN : ℤ} {S P Nn : List Shell} {M : ℤ} {z6 : ℤ × ℤ} {Z Y X : List (ℤ × ℤ)}
    (hD : 0 ≤ D) (hM : 0 ≤ M) (hA : ((S.map fun s => (s.A : ℝ)).sum) = sA)
    (hP : ((P.map fun s => (s.A : ℝ)).sum) = sP)
    (hN : ((Nn.map fun s => (s.A : ℝ)).sum) = sN)
    (hY : States P Y M (eM M)) (hX : States Nn X M (eM M))
    (hZ : States S Z M (eM M)) (h6 : Good z6 (M * ((6 * q : ℤ) / Q : ℝ)) (eM M))
    (hp : pos 16 (poly D sA sP sN (sumS N S Z) (sumC N P Y) (sumC N Nn X) M z6) = true) {T : ℝ} (hT : |T| ≤ 1) :
    0 ≤ psi D S P Nn (M + T) := by
  have hq : (0:ℝ) < q := by norm_num [q]
  have hU : (0:ℝ) < U := by norm_num [U]
  have hg : (0:ℝ) < g N 0 := by exact_mod_cast g_pos N 0
  have hu : 0 < u := by unfold u; positivity
  have hM' : (0:ℝ) ≤ M := by exact_mod_cast hM
  have hD' : (0:ℝ) ≤ D := by exact_mod_cast hD
  have q0 : (0:ℤ) ≤ 6 * q := by norm_num [q]
  have a1 := sum_term hZ hT
  have a2 := sin_term (A := -512 * D) q0 le_rfl h6 hT
  have a3 := cos_term (A := 384 * D) q0 le_rfl h6 hT
  have hsA : (0:ℝ) ≤ sA := hA ▸ states_nonneg hZ
  rw [hA] at a1
  have hsP : (0:ℝ) ≤ sP := hP ▸ states_nonneg hY
  have hsN : (0:ℝ) ≤ sN := hN ▸ states_nonneg hX
  have a4 := cos_sum_term hY hT
  have a5 := cos_sum_term hX hT
  rw [hP] at a4
  rw [hN] at a5
  have p := pos_sound hp hT
  rw [poly, zw_gs (sumC_length N P Y), zw_gs (sumC_length N Nn X), cellPoly, zw_gs (sumS_length N S Z), zw_gs (tl_length _ _ _ _), zw_gs (tl_length _ _ _ _),
    gN_eq] at p
  simp only [ev_smul, ev_add, ev_mul, ev_cons, ev_nil] at p
  have hη : 0 < η (eM M) := by unfold η eM; positivity
  have b2 : |((-512 * D : ℤ) : ℝ)| = 512 * D := by
    push_cast; rw [neg_mul, abs_neg, abs_of_nonneg (by positivity)]
  have b3 : |((384 * D : ℤ) : ℝ)| = 384 * D := by
    push_cast; rw [abs_of_nonneg (by positivity)]
  rw [b2] at a2; rw [b3] at a3
  set P1 := ev (sw (sumS N S Z) 0) T
  set P2 := ev (sw (tl N (6 * q) (-512 * D * z6.2) (-512 * D * z6.1)) 0) T
  set P3 := ev (sw (tl N (6 * q) (384 * D * z6.1) (-(384 * D * z6.2))) 0) T
  set s1 := (S.map fun s => (s.A : ℝ) * Real.sin ((M + T) * (s.n / Q : ℝ))).sum
  have hs1 : (S.map fun s => (s.A / q : ℝ) * Real.sin ((M + T) * (s.n / Q : ℝ))).sum = s1 / q := by
    rw [div_eq_mul_inv, ← List.sum_map_mul_right]
    congr 1; refine List.map_congr_left fun s _ => ?_
    ring
  unfold psi Phi cs
  rw [hs1]
  set s2 := Real.sin ((M + T) * ((6 * q : ℤ) / Q : ℝ))
  set c2 := Real.cos ((M + T) * ((6 * q : ℤ) / Q : ℝ))
  have hT' := abs_le.1 hT
  set κ : ℝ := M + T with hκ
  set G : ℝ := ((g N 0 : ℤ) : ℝ)
  have hκ1 : |κ| ≤ M + 1 := abs_le.2 ⟨by linarith, by linarith⟩
  have hηU : (U:ℝ) * η (eM M) = 2 ^ 39 + 30 * (M + 1) := by
    unfold η eM u; norm_num [U]; ring
  have c1 : |8 * κ ^ 2 * (P1 - G * U * s1)| ≤ 8 * (M + 1) ^ 2 * (G * U * sA * η (eM M)) := by
    rw [abs_mul, abs_of_nonneg (by positivity : 0 ≤ 8 * κ ^ 2)]
    have : κ ^ 2 ≤ (M + 1) ^ 2 := sq_le_sq' (abs_le.1 hκ1).1 (abs_le.1 hκ1).2
    gcongr
  have c3 : |κ * (P3 - G * ((384 * D : ℤ) * U) * c2)|
      ≤ (M + 1) * (G * (384 * D * U) * η (eM M)) := by
    rw [abs_mul]; gcongr
  set P4 := ev (sw (sumC N P Y) 0) T
  set P5 := ev (sw (sumC N Nn X) 0) T
  set c4 := (P.map fun s => (s.A : ℝ) * Real.cos (κ * (s.n / Q : ℝ))).sum
  set c5 := (Nn.map fun s => (s.A : ℝ) * Real.cos (κ * (s.n / Q : ℝ))).sum
  have c6 : |64 * κ * ((P4 - P5) - G * U * (c4 - c5))|
      ≤ 64 * (M + 1) * (G * U * (sP + sN) * η (eM M)) := by
    rw [abs_mul, abs_mul, abs_of_pos (by norm_num : (0:ℝ) < 64)]
    have hh : |(P4 - P5) - G * U * (c4 - c5)| ≤ G * U * (sP + sN) * η (eM M) := by
      rw [show (P4 - P5) - G * U * (c4 - c5) = (P4 - G * U * c4) - (P5 - G * U * c5) by ring]
      exact (abs_sub _ _).trans ((add_le_add a4 a5).trans_eq (by ring))
    exact mul_le_mul (mul_le_mul_of_nonneg_left hκ1 (by norm_num)) hh (abs_nonneg _) (by positivity)
  have key : 0 ≤ G * U * q * (κ ^ 3 + 8 * κ ^ 2 * (s1 / q) - 512 * (D / q) * s2
      + 384 * (D / q) * κ * c2 + 64 * κ * ((c4 - c5) / q)) := by
    have e : G * U * q * (κ ^ 3 + 8 * κ ^ 2 * (s1 / q) - 512 * (D / q) * s2
      + 384 * (D / q) * κ * c2 + 64 * κ * ((c4 - c5) / q)) = G * U * q * κ ^ 3 + 8 * κ ^ 2 * (G * U * s1)
        + G * ((-512 * D : ℤ) * U) * s2 + κ * (G * ((384 * D : ℤ) * U) * c2) + 64 * κ * (G * U * (c4 - c5)) := by
      push_cast; field_simp; ring
    rw [e]
    have k1 := (abs_le.1 c1).2
    have k2 := (abs_le.1 a2).2
    have k3 := (abs_le.1 c3).2
    have e4 : 8 * (M + 1) ^ 2 * (G * U * sA * η (eM M)) + G * (512 * D * U) * η (eM M)
        + (M + 1) * (G * (384 * D * U) * η (eM M))
        = (8 * (M + 1) ^ 2 * sA + (512 + 384 * (M + 1)) * D) * G * (2 ^ 39 + 30 * (M + 1)) := by
      rw [← hηU]; ring
    have e5 : 64 * (M + 1) * (G * U * (sP + sN) * η (eM M)) =
        64 * (M + 1) * (sP + sN) * G * (2 ^ 39 + 30 * (M + 1)) := by
      rw [← hηU]; ring
    have k4 := (abs_le.1 c6).2
    rw [e5] at k4
    push_cast at p
    have p' : 0 ≤ G * U * q * κ ^ 3 - (8 * (M + 1) ^ 2 * sA + (512 + 384 * (M + 1)) * D) * G
        * (2 ^ 39 + 30 * (M + 1)) + 8 * κ ^ 2 * P1 + P2 + κ * P3
          - 64 * (M + 1) * (sP + sN) * G * (2 ^ 39 + 30 * (M + 1))
          + 64 * κ * (P4 - P5) := by
      refine p.trans_eq ?_
      rw [hκ]; ring
    rw [← e4] at p'
    linarith only [p', k1, k2, k3, k4]
  exact nonneg_of_mul_nonneg_right key (by positivity)

theorem check_sound {D sA sP sN : ℤ} {w6 : ℤ × ℤ} {S P Nn : List Shell} (hD : 0 ≤ D)
    (hA : ((S.map fun s => (s.A : ℝ)).sum) = sA)
    (hb : (S.map Shell.A).sum * (2 * U) * (6 * q) ^ N < 2 ^ 639)
    (hP : ((P.map fun s => (s.A : ℝ)).sum) = sP)
    (hN : ((Nn.map fun s => (s.A : ℝ)).sum) = sN)
    (hbP : (P.map Shell.A).sum * (2 * U) * (6 * q) ^ N < 2 ^ 639)
    (hbN : (Nn.map Shell.A).sum * (2 * U) * (6 * q) ^ N < 2 ^ 639)
    (h6 : Good w6 (2 * ((6 * q : ℤ) / Q : ℝ)) (9 * u)) :
    ∀ (m : ℕ) (M : ℤ) (z6 : ℤ × ℤ) (Z Y X : List (ℤ × ℤ)), 0 ≤ M → eM (M + 2 * m) ≤ 1 / 100 →
      States P Y M (eM M) → States Nn X M (eM M) → States S Z M (eM M) → Good z6 (M * ((6 * q : ℤ) / Q : ℝ)) (eM M) →
      check D sA sP sN w6 S P Nn m M z6 Z Y X = true →
      ∀ κ : ℝ, M - 1 ≤ κ → κ ≤ M + 2 * m - 1 → (m ≠ 0) → 0 ≤ psi D S P Nn κ := by
  have hu : 0 < u := by unfold u; positivity
  intro m
  induction m with
  | zero => intro M z6 Z Y X hM he hY hX hZ hz hr κ h1 h2 h; exact absurd rfl h
  | succ m ih =>
    intro M z6 Z Y X hM he hY hX hZ hz hr κ h1 h2 _
    simp only [check, Bool.and_eq_true] at hr
    have hM' : (0:ℝ) ≤ M := by exact_mod_cast hM
    have he' : eM M ≤ 1 / 100 := by
      refine le_trans ?_ he
      unfold eM; push_cast; nlinarith [mul_nonneg (Nat.cast_nonneg (α := ℝ) m) hu.le]
    rw [unpack_eq hZ he' hb, unpackC_eq hY he' hbP, unpackC_eq hX he' hbN] at hr
    by_cases hκ : κ ≤ M + 1
    · have := poly_sound hD hM hA hP hN hY hX hZ hz hr.1 (T := κ - M)
        (abs_le.2 ⟨by linarith, by linarith⟩)
      simpa using this
    · have hm : m ≠ 0 := by rintro rfl; push_cast at h2; exact hκ (by linarith)
      refine ih (M + 2) _ _ _ _ (by omega) (le_trans (le_of_eq ?_) he) 
        (states_step hY he') (states_step hX he') (states_step hZ he') ?_ hr.2 κ
        (by push_cast; linarith) (by push_cast at h2 ⊢; linarith) hm
      · congr 1; push_cast; ring
      · have := good_cm hz h6 he'
        unfold Good at this ⊢
        refine le_trans (le_of_eq ?_) (this.trans (eM_succ M))
        congr 4; push_cast; ring

end Ramp
