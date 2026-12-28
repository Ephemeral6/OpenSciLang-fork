import LJLean.Geometry

/- Weighted centre bound. The parameter t below is squared physical distance. -/
open LJ Finset
noncomputable section
namespace WC

structure Layer where
  a : ℝ
  m : ℝ
  b : ℝ
  y : ℝ

def Layer.A (l : Layer) := l.a ^ 2
def Layer.M (l : Layer) := l.m ^ 2
def Layer.Z (l : Layer) := l.b ^ 2
def Layer.k (l : Layer) := 2 * 0.544639 * l.y / (l.m + l.b)
def Layer.o (l : Layer) := l.y ^ 2 - l.k * l.m * l.b
def Layer.s (l : Layer) := 1 - l.k

structure Good (l : Layer) : Prop where
  ha : 0.948 ≤ l.a
  ham : l.a < l.m
  hmb : l.m < l.b
  hb : l.b ≤ 0.995
  hy : 1.007 < l.y
  hy' : l.y ≤ 1.017
  hm : l.m < 0.987
  hmid : l.M * 1.092018 ≤ 1.021 ^ 2
  hs : 0 < l.s
  htail : (0.987 ^ 2 - l.M) / (l.Z - l.M) ≥ 0.55
  hasym : 2 * 0.544639 * (max (l.M - l.A) (l.Z - l.M)) ^ 2 ≤
    0.910722 * l.A * (l.Z - l.M)

def up (m z t : ℝ) : ℝ :=
  if t ≤ m then 1 else if z ≤ t then 0 else 1 - ((t - m) / (z - m)) ^ 2

def dn (a m t : ℝ) : ℝ :=
  if m ≤ t then 1 else if t ≤ a then 0 else 1 - ((m - t) / (m - a)) ^ 2

def Layer.prob (l : Layer) (t : ℝ) :=
  if t ≤ l.M then dn l.A l.M t else up l.M l.Z t

def Layer.short (l : Layer) (t : ℝ) := up l.M l.Z (t / 0.910722) ^ 2
def Layer.ordinary (l : Layer) (t : ℝ) := dn l.A l.M (t / 1.092018) ^ 2
def Layer.mixed (l : Layer) (t : ℝ) := up l.M l.Z ((t - l.o) / l.s) / 6
def Layer.far (l : Layer) (t : ℝ) := up l.M l.Z (t / 2.209058) ^ 2

def Layer.pen (l : Layer) (t : ℝ) : ℝ :=
  if t ≤ 0.91 ^ 2 then 37/2
  else if t ≤ 1.35 ^ 2 then 5/2 * (l.short t + l.ordinary t + l.mixed t)
  else if t ≤ 1.42 ^ 2 then 2
  else if t ≤ 1.44 ^ 2 then 3/2
  else if t ≤ 1.50 ^ 2 then 5/6 * l.far t + 1/3
  else if t ≤ 2.209058 * l.y ^ 2 then 1/6 else 0

def mid (t : ℝ) : Prop := 1.07 ^ 2 ≤ t ∧ t ≤ 1.375 ^ 2
def aux (l : Layer) (t : ℝ) : Prop := 1.007 ^ 2 < t ∧ t < l.y ^ 2
open scoped Classical in
def Layer.g (l : Layer) (t : ℝ) : ℝ :=
  l.prob t + (if aux l t then 1/6 else 0) - (if mid t then 2 else 0) - l.pen t

def Layer.pri (l : Layer) (x : ℝ) : Prop := l.a ≤ x ∧ x ≤ l.b
def Layer.sec (l : Layer) (x : ℝ) : Prop := 1.007 < x ∧ x < l.y

end WC
end
