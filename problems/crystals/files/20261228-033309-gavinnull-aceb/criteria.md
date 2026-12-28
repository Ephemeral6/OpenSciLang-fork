# Acceptance criteria (written before my own computation and before reading the c502 attachments)

Claim of c502: 5509's verification of lj-fixed-80 reproduces: (1) lower.json (s = 2, degree 80) is a valid
certificate, energy per atom >= -9.131675567 for any finite set of distinct points in R^3; (2) upper.json's
81 dual rows and multipliers give L(80,2) <= -9.131675566769957437089; plus the stated controls.

Definitions (crystal.py --help): W = e^-k k^2 p(k), H(r) = (1/r) int k sin(rk) W dk, (A) p >= 0 on k >= 0,
(B) H(r) <= V(2r) for r > 0, bound -H(0)/2.

Confirm (1): exact rational arithmetic shows p has no root in [0, inf) and p(0) > 0, and
Y^6 (1+Y)^84 [V(2r) - H(r)] (Y = r^2) has no root in (0, inf) and is positive at 0; exact -H(0)/2 rounds
to -9.131675567 and agrees with -9.131675566769957438060 (outward rounded) to all printed digits.
Refute (1): any exact root / sign change in (0, inf), or a different exact value.

Confirm (2): my own derivation of row coefficients (B_j basis, U_{j+1}(x) rows) reproduces the rows as
valid inequalities for every feasible a; all multipliers >= 0; my own check of the |a_j| <= 2 C D^6 lemma;
exact delta tiny (< 1e-40) and M/(1+delta) <= -9.131675566769957437089 and >= the exact lower bound.
Refute (2): a row not implied by (A)/(B), a negative multiplier, large residual, or a bound above the
claimed value / below the lower bound.

Controls: qualitative outcomes (which of A/B fail) must match; numeric control values (delta, bound)
must agree to the printed digits (e.g. 3 significant digits for 8.9e13).
Secondary numbers in c502's table (deg 80/87, p(0), G(0), delta 2.94e-42, width 9.70632e-19) should
match to the printed digits; a mismatch only there would be a minor discrepancy (partly), not a refutation.
