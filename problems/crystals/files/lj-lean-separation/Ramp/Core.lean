import LJLean.Cells
/-!
Mid-frequency check. Based on the Taylor and packing proofs of
UknownPerson, record 20261226-151820-uknownperson-5100 (CC BY 4.0).
For cosine coefficients we use a quarter turn of the sine calculation.
-/

namespace Ramp
open LJ LJ.Dual

def sumC (N : ℕ) : List Shell → List (ℤ × ℤ) → List ℤ
  | s :: S, z :: Z => add (tl N s.n (s.A * z.1) (-(s.A * z.2))) (sumC N S Z)
  | _, _ => tl N 0 0 0

def sumPC : List Shell → List (ℤ × ℤ) → ℤ
  | s :: S, z :: Z => (-z.2) * s.pc + z.1 * s.ps + sumPC S Z
  | _, _ => 0

def poly (D sA sP sN : ℤ) (L LP LN : List ℤ) (M : ℤ) (z6 : ℤ × ℤ) : List ℤ :=
  add (cellPoly D sA L M z6)
    (add [-(64 * (M + 1) * (sP + sN) * gN * (2 ^ 39 + 30 * (M + 1)))]
      (mul [64 * M, 64] (add (zw LP gs) (LJ.smul (-1) (zw LN gs)))))

def check (D sA sP sN : ℤ) (w6 : ℤ × ℤ) (S P Nn : List Shell) :
    ℕ → ℤ → ℤ × ℤ → List (ℤ × ℤ) → List (ℤ × ℤ) → List (ℤ × ℤ) → Bool
  | 0, _, _, _, _, _ => true
  | m + 1, M, z6, Z, Y, X =>
      pos 16 (poly D sA sP sN (unpack N (sumP S Z)) (unpack N (sumPC P Y))
        (unpack N (sumPC Nn X)) M z6) &&
      check D sA sP sN w6 S P Nn m (M + 2) (cm z6 w6) (step S Z) (step P Y) (step Nn X)

end Ramp
