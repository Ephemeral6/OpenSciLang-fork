/-!
# Integer box sums evaluated by the kernel

Core Lean only (no Mathlib), so the kernel checks in `Check*.lean` load quickly.
`boxSum K g` is the sum of `g i j k` over the integer box `max(|i|,|j|,|k|) ≤ K`.
All divisions are natural-number divisions; division by zero gives `0`.
-/

namespace LJX

/-- `nsum f n = f 0 + ⋯ + f (n-1)`. -/
def nsum (f : Nat → Nat) : Nat → Nat
  | 0 => 0
  | n + 1 => nsum f n + f n

/-- Sum of `g i j k` over `-K ≤ i, j, k ≤ K`. -/
def boxSum (K : Nat) (g : Int → Int → Int → Nat) : Nat :=
  nsum (fun a => nsum (fun b => nsum (fun c =>
    g ((a : Int) - K) ((b : Int) - K) ((c : Int) - K)) (2 * K + 1)) (2 * K + 1)) (2 * K + 1)

/-- Fixed-point scale. -/
def Q : Nat := 2 ^ 40

/-- Upward-rounded quotient. -/
def cdiv (a b : Nat) : Nat := (a + b - 1) / b

/-! ## FCC: `|v|² = (i+j)² + (i+k)² + (j+k)²` -/

def fccX (i j k : Int) : Nat := ((i + j) * (i + j) + (i + k) * (i + k) + (j + k) * (j + k)).toNat

/-- `Q · Σ |v|⁻⁶` over the box, rounded up term by term. -/
def fccS3 (K : Nat) : Nat := boxSum K (fun i j k => cdiv (Q * 1 ^ 3) (fccX i j k ^ 3))

/-- `Q · Σ |v|⁻¹²` over the box, rounded down term by term. -/
def fccS6 (K : Nat) : Nat := boxSum K (fun i j k => Q * 1 ^ 6 / fccX i j k ^ 6)

/-! ## HCP at `c = p / r`

Same sublattice: `|v|² = xs / (4 r²)`; cross: `|v|² = xc / (12 r²)`. -/

def hxs (p r : Nat) (i j k : Int) : Nat :=
  ((r * r : Nat) * ((2 * i + j) * (2 * i + j) + 3 * (j * j)) + 4 * (p * p : Nat) * (k * k)).toNat

def hxc (p r : Nat) (i j k : Int) : Nat :=
  ((r * r : Nat) * (3 * ((2 * i + j + 1) * (2 * i + j + 1)) + (3 * j + 1) * (3 * j + 1))
    + 3 * (p * p : Nat) * ((2 * k + 1) * (2 * k + 1))).toNat

/-- `Q · Σ |v|⁻⁶` (both sublattice classes), rounded up. -/
def hS3 (K p r : Nat) : Nat := boxSum K (fun i j k =>
  cdiv (Q * (4 * (r * r)) ^ 3) (hxs p r i j k ^ 3) + cdiv (Q * (12 * (r * r)) ^ 3) (hxc p r i j k ^ 3))

/-- `Q · Σ |v|⁻¹²`, rounded down. -/
def hS6 (K p r : Nat) : Nat := boxSum K (fun i j k =>
  Q * (4 * (r * r)) ^ 6 / hxs p r i j k ^ 6 + Q * (12 * (r * r)) ^ 6 / hxc p r i j k ^ 6)

/-- `Q · Σ 6 β |v|⁻¹⁴` with `β = ∂|v|²/∂(c²)`, rounded down. -/
def hS7 (K p r : Nat) : Nat := boxSum K (fun i j k =>
  Q * (6 * (k * k).toNat) * (4 * (r * r)) ^ 7 / (1 * hxs p r i j k ^ 7)
    + Q * (3 * ((2 * k + 1) * (2 * k + 1)).toNat) * (12 * (r * r)) ^ 7 / (2 * hxc p r i j k ^ 7))

/-- `Q · Σ |v|⁻¹²` over in-plane same-sublattice vectors (`k = 0`), rounded down. -/
def hS6inf (K : Nat) : Nat := boxSum K (fun i j k =>
  if k = 0 then Q * 4 ^ 6 / (((2 * i + j) * (2 * i + j) + 3 * (j * j)).toNat) ^ 6 else 0)

end LJX
