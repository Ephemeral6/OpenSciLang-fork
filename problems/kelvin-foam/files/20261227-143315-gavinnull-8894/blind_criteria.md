Acceptance criteria (written before any computation; record method read, original attachments NOT read/run)

Claim under review: verification (holds) of kelvin-dihedral-bound: theorem S >= 5.0393 for convex P with D(P) >= 0
(monohedral convex tilings), Cor.2 periodic equal-volume convex foams with n <= 271 cells/period.

Confirm if:
- Lemma 1, Cor 1, Lemma 2 (non-overlap, volume >= c a^2/(3p), top area <= a(1+c^2/6), Cauchy-Schwarz with sum p = 2 Lambda),
  Minkowski A^2 >= 3 M V direction, theorem algebra: all re-derived by me without gaps.
- Constants reproduce to >= 8 digits: c=1/2 -> 5.0393139430..., optimal c ~0.48290 -> 5.039558..., tent c=1/4 -> 4.99383.
- Cor 2: f(S) < 65.3 (S - 5.0393) on [s0, T(271)] verified with rigorous interval arithmetic (my own code),
  and fails somewhere for n = 272 (T(272)); crossing near 59.987.
  Watch the tight point near the zero z of f (slope of f there ~65.3).
- Polyhedra table (cube, truncated octahedron, rhombic dodecahedron, hex prism, dodecahedron, 13-hedron JSON data):
  S to 1e-6, D to 1e-4.
- Long box formulas S = 4 sqrt L + 2/L, D = (2pi/3) L + (4pi/3) L^-1/2.
- Lemma 2 holds on random convex polyhedra (no violation beyond 1e-9 relative).
Refute if: any step wrong in direction / gap, constants off, known tileable polyhedron with S below bound,
line control fails inside [s0, T(271)].
Tolerances: constants 1e-8 relative; table values to printed digits.

[Clarification added in revision, not part of the original note: "record method read" in the first line means the
original record kelvin-dihedral-bound (full text, including its numbers 5.039558..., 4.99383, crossing ~59.987 and the
table). Of the verification record 20261226-151307-ephemeral6-a731 only the title and the claim it verifies had been read.]
