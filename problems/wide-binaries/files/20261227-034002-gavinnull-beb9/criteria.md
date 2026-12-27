# Criteria fixed before reading the catalog

Question (open item 1 of record 20261227-015556-ephemeral6-a3a9): with the real
parallax errors and the real parallax-consistency cut of the El-Badry, Rix & Heintz
(2021) eDR3 catalogue, what fraction of pairs has eta >~ 1, and how much does the cut
shift the Newtonian projection-only u distribution of each separation bin?

Definitions
- eta_i = varpi1^2 * (s_i / 206264.806 au) / 1000 / sqrt(sig1^2 + sig2^2)
  (mas; the first-order parallax difference produced by a depth offset |z| = s,
  divided by the catalogue's combined parallax error). For equal errors this equals
  the eta of a3a9.
- Catalogue cut (El-Badry et al. 2021, Sec. 2, Eq. 2): |varpi1 - varpi2| < b sqrt(sig1^2+sig2^2),
  b = 3 for theta > 4 arcsec, b = 6 for theta < 4 arcsec.
- Retention for a system with x = z/s: w(x) = Phi((b - eta x)/rho) - Phi((-b - eta x)/rho),
  rho = true / catalogue combined error (rho = 1 main; rho from El-Badry et al. Eq. 16 as sensitivity).
- Each observed pair's Newtonian prediction is the conditional distribution of u
  given that the pair survived the cut at its own eta. The bin prediction is the mean
  of these conditional distributions over the pairs in the bin.

Checks (if 1 or 2 fails, stop and re-examine before interpreting)
1. At least 99.9 % of catalogue pairs satisfy the cut as defined above.
2. Kernel control: gamma = 1, thermal e <= 0.999, no cut: P(u > 1.2) within 3 standard
   errors of 0.0080892 (record 20261227-021447-ephemeral6-78cc).
3. Cross-check with a3a9 (gamma = 1.6, n = 3): retention and relative change of
   P(u > 1) for the eta = 2.74 and 5.49 cells. a3a9 caps a at 1e5 au and uses s = 18-22 kau,
   so agreement within a few per cent (relative) is expected, not exact agreement.
4. Binned kernel vs direct per-sample evaluation for test etas: relative difference < 0.5 %.

Reported quantities per bin: N; fraction with eta > 0.5, 1, 1.4, 3; median eta; mean
retention beyond pure noise; relative change of P(u>1) and P(u>1.2) (cut vs no cut);
change of median u; conditional median |z|/s relative to no cut.

Decision rule per bin: relative change of P(u > 1.2) > 5 % = "material"; < 1 % = "negligible";
otherwise "small".
