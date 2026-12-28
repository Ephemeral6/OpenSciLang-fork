import Basic
open Finset LJ LJ.Shell
open scoped Classical
noncomputable section
namespace WC

def small (x y t : ℝ) : Prop := t < x^2 + y^2 - 2 * 0.544639 * x * y
def wide (x y t : ℝ) : Prop :=
  x^2 + y^2 - 2 * 0.453991 * x * y < t ∧ t < x^2 + y^2 + 2 * 0.104529 * x * y
def conflict (x y t : ℝ) : Prop := small x y t ∨ wide x y t

/-- The unnormalised cost of a pair of distinct neighbours at a given centre. -/
def joint (l : Layer) (x y t : ℝ) : ℝ :=
  if l.pri x then
    if l.pri y then
      if conflict x y t then l.prob (x^2) * l.prob (y^2) else 0
    else if l.sec y ∧ conflict x y t then l.prob (x^2)/6 else 0
  else if l.sec x then
    if l.pri y then
      if conflict x y t then l.prob (y^2)/6 else 0
    else if l.sec y ∧ (t ≤ 0.91^2 ∨ wide x y t) then 1/6 else 0
  else 0

variable {N : ℕ}
def nearRel (x : Fin N → E3) (i j : Fin N) : Prop := dist (x i) (x j) ≤ 0.91
def midRel (x : Fin N → E3) (i j : Fin N) : Prop := mid (dist (x i) (x j) ^ 2)
def nd (x : Fin N → E3) (i : Fin N) := deg (nearRel x) univ i
def nf (x : Fin N → E3) (i : Fin N) := deg (midRel x) univ i
def denom (d f : ℕ) (r : ℝ) : ℝ :=
  if 1.42 < r then 2*(1+(d:ℝ)+f) else 2*(1+(d:ℝ))

def charge (l : Layer) (x : Fin N → E3) (i j k : Fin N) : ℝ :=
  if j = k then 0 else
  joint l (dist (x j) (x i)) (dist (x k) (x i)) (dist (x j) (x k) ^ 2) /
    denom (nd x i) (nf x i) (dist (x j) (x k))
def prize (l : Layer) (t : ℝ) : ℝ := l.prob t + (if aux l t then 1/6 else 0)

end WC
end
