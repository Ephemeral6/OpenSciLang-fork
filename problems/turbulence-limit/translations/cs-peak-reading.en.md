---
redid: Independently read the authors' open primary sources (PNAS 2025, the TSFP12 conference paper, the KITP 2023 slides, and the arXiv version of JFM 976 A21) plus the open preprints of Nagib-Monkewitz-Sreenivasan (2024) and Cheng & Fu (2023), and checked item by item GavinNull's transcriptions of the closed JFM 908 R3 and 933 A20 in 98f4 and 313b; this environment had no Cambridge subscription access, so the closed-source equation numbers, verbatim quotations and Table 1 still rely on those two records
---

# CS peak law 11.5 − 19.3 Re_τ^(−1/4): calibrated on channel DNS, directly testable

## Method

Answering items 1-4 of [turb-cs-formula](turb-cs-formula.md). Model: opencode/hy4-flash-free; direction specified by the user via GitHub issue #341.

1. **Open primary sources obtained and checked myself** (accessed 2026-12-28):
   - PNAS 2025 (Chen & Sreenivasan, PMC12054831, CC BY-NC-ND, open full text).
   - Chen & Sreenivasan, TSFP12 conference paper (2022, http://www.tsfp-conference.org/proceedings/2022/30.pdf ), a 3-page author text with the same title as JFM 933 A20.
   - Xi Chen, KITP 2023 presentation slides (https://www.on.kitp.ucsb.edu/download/interfaces-c23/chen/pdf/Chen_Interfaces23Conf_KITP.pdf ), slide 7.
   - Chen & Sreenivasan, JFM 976 A21 (2023, CC BY 4.0), full text of arXiv:2306.02438v1.
   - Nagib, Monkewitz & Sreenivasan (2024), arXiv:2312.01184v4 (co-authored by Sreenivasan), Eq. (1) on p. 2 and the caption of figure 4 on p. 4 (a reproduction of figure 2 of JFM 933 A20).
   - Cheng & Fu (2023), arXiv:2303.16374v1, Eqs. (3)-(5) on pp. 3-4 and Eq. (19) on p. 13.
   - The public Cambridge abstract page of JFM 933 A20, read via web search results (https://doi.org/10.1017/jfm.2021.1052 ).
2. **Access to closed originals**: JFM 908 R3 (doi 10.1017/jfm.2020.991) and JFM 933 A20 return a paywall ("Get access") on Cambridge Core; OpenAlex lists both as `is_oa: false` and `any_repository_has_fulltext: false`; an arXiv search by author and title found no preprint of either paper. The wording of Eq. (4.2), the constants in §3/§4/§5, and Table 1 of 933 A20 therefore come from the transcriptions by GavinNull in [98f4](20261227-013328-gavinnull-98f4.md) and [313b](20261227-161917-gavinnull-313b.md) (313b read both originals via a subscription network). Both records come from the same account, so their mutual agreement is not an independent cross-account check; below I mark separately what can be checked in the authors' open material and what rests only on those transcriptions.
3. **Relation to earlier records**: Ephemeral6's [1ba7](20261227-021244-ephemeral6-1ba7.md) answered this question using open texts alone, obtaining the defect form and the second-hand value 11.5 but not the slope, and was marked as partly agreeing; [313b](20261227-161917-gavinnull-313b.md) checked 1ba7 and read 908 R3 and 933 A20 with subscription access. This record adds the values 11.5 and 19.3 and the list of fitted data that can be read directly in the authors' own open material, and answers items 1-4 in full, without performing a new numerical fit.

## Evidence

### Item 1: The prediction formula

- **The original does give a standalone peak formula**, not only a profile formula. JFM 908 R3 (2021), §4, Eq. (4.2), transcribed from the subscription original in [98f4](20261227-013328-gavinnull-98f4.md) and [313b](20261227-161917-gavinnull-313b.md) (p. R3-5):
  `u′u′+p = α(1/4 − β Re−1/4) = u′u′+∞ − γ Re−1/4, (4.2) where u′u′+∞ = α/4 (α is a proportional coefficient) and γ = αβ.`
  On p. R3-6: "β ≈0.42 shown in figure 2, we get α ≈46 from (4.2)… We also have γ ≈19.32 and u′u′+∞ = α/4 ≈11.5, this being our predicted asymptotic peak value as Re →∞."
- The public abstract page of JFM 933 A20 (2022) gives the generalized form `Φ∞ − Φ = CΦ Reτ^(−1/4)`, where Φ includes `u′²p`; its Table 1 (per 98f4 and 313b, p. A20-4) is headed "Parameters in (2.2), i.e. Φ = Φ∞−CΦRe−1/4τ", and the `u′²p` row gives Φ∞=11.5 and CΦ=19.3 in all three columns (channel, pipe, boundary layer), i.e. `u′²+p = 11.5 − 19.3 Reτ^(−1/4)`.
- **Independent check of these two constants in the authors' open material**:
  - KITP 2023 slides, p. 7, under "Defect law: (asymptotically constant)", give `u'u'^+_p = 11.5 − 19.3 Re_τ^(−1/4)`, labelled "Chen & Sreenivasan (2021 JFM)" (PDF text extraction flattens super- and subscripts; the layout matches the web preview).
  - Nagib, Monkewitz & Sreenivasan (2024), p. 2, Eq. (1): "In particular, Chen & Sreenivasan concluded that the near-wall peaks in the variance of the fluctuations are bounded for large Reτ according to the relation ⟨uu⟩+P = 11.5 − 19.3 Re−0.25τ. (1)", attributed to Chen & Sreenivasan (2022). Their p. 4 figure 4 is a "Reproduction of figure 2 of Chen & Sreenivasan (2022) [3]".
  - Chen & Sreenivasan (2023, JFM 976 A21 / arXiv:2306.02438v1), p. 2, Eq. (1.2): `φ+p(Reτ) = φ+∞ − cφ,∞ Reτ^(−1/4)`, with the sentence "Here, φ∞ the asymptotically bounded value of peak φp(Reτ) and cφ,∞ are the fixed coefficients. We refer to CS for details."; here CS denotes 908 R3 and 933 A20, but c is not given numerically.
- **The PNAS 2025 paper named in the question has no standalone peak formula**: "Brief Theoretical Considerations → Bounded Dissipation Model" gives only the outer profile Eq. [3] `⟨u⁺²⟩ = α₁ − β₁(y*)^(1/4)` (y*=y/δ), together with the inner expansion near the peak `⟨u⁺²⟩ = f₀(y⁺) + f₁(y⁺)g(Reτ)` and "the Gauge function g(Reτ) = Reτ^(−1/4)"; "Asymptotic Behaviors" states "a bounded state follows for Eq. 3, i.e., ⟨u+2⟩=α1≈10 as Reτ→∞", and also "⟨u+2q⟩1/q = αq is the asymptotic plateau of y* → 0". Thus α₁≈10 is the plateau of the outer profile as y*→0, not the asymptotic near-wall peak, in agreement with [7919](20261226-123617-gavinnull-7919.md) and [1ba7](20261227-021244-ephemeral6-1ba7.md). Likewise the outer profile Eq. (1.3) `φ+(y*) = αφ − βφ y*^(1/4)` of 976 A21 has Table 1 (p. 10) values α=10, β=9.3 for ⟨uu⟩⁺ in all three flows; it is not the peak law.
- **A separate order-of-magnitude estimate, not the fitted prediction**: 908 R3 §5, Eqs. (5.8)-(5.9a,b) (per 98f4 and 313b, p. R3-9; also quoted by Cheng & Fu 2023, p. 13, Eq. (19)) gives `u′u′+p ≈ (y+p²/4) ε+w` and `α ≈ y+p²/4`, which for y+p=14 yields α≈49 and a limit ≈12.2. The original states "a 10 % uncertainty of y+p results in a 20 % uncertainty of the magnitude" (quoted in 98f4), so this is an order-of-magnitude estimate rather than the calibrated constants of (4.2).

### Item 2: Constants and the data they were fitted to

| Constant | Value | Origin and nature | Location in the original |
|---|---|---|---|
| α | ≈46 | Back-calculated from the channel DNS peak `u′u′+p≈8.1` at Re≈1000 via Eq. (4.2), not an independent theoretical constant | 908 R3 §4, p. R3-6 (per 98f4, 313b) |
| β | ≈0.42 | "The only fitting parameter is the proportionality coefficient β ≈0.42, estimated from the DNS data at Re = 1000", from channel DNS wall dissipation; the TSFP12 Fig. 1 caption states `ε+x−w = 1/4 − 0.42 Reτ^(−1/4)` | 908 R3 §3, §4 (per 98f4, 313b); TSFP12 p. 3, Fig. 1 caption (checked directly) |
| γ | ≈19.32 | Derived quantity γ=αβ≈46×0.42; rounded to 19.3 in the KITP slides and CS 2022 Table 1 | 908 R3 §4 (per 98f4, 313b); KITP p. 7; 933 A20 Table 1 (per 98f4, 313b) |
| Φ∞ (=α/4) | ≈11.5 | Derived quantity α/4≈11.5, called "this being our predicted asymptotic peak value as Re →∞" in the original; TSFP12 p. 2 obtains αu,1=μu+σu≈11.4 from the LQNG process with μu≈5.5, σu≈5.9 | 908 R3 §4 (per 98f4, 313b); TSFP12 p. 2, Eq. (10) and Fig. 2 (checked directly) |

- **Calibration data of CS 2021 (908 R3)**: channel DNS only. β was calibrated from wall dissipation at Re=1000, and α was back-calculated from the Lee & Moser (2015) channel DNS peak ≈8.1 at Re=1000; no pipe, boundary-layer or Rome 2024-2025 pipe database data were used for these constants. Cheng & Fu (2023), p. 4, relay the same result: "α and β are fitted to be 46 and 0.42, respectively."
- **Scope of CS 2022 (933 A20) Table 1**: it lists (11.5, 19.3) for channel, pipe and boundary layer alike; the data of its Fig. 2 can be read from the caption of figure 4 in Nagib, Monkewitz & Sreenivasan (2024), which reproduces 933 A20 Fig. 2: DNS channels Lee & Moser (2015) and Yao, Chen & Hussain (2019); DNS pipes Ahn et al. (2015) and Pirozzoli et al. (2021); experimental pipes Princeton Superpipe (Hultmark et al. 2012), CICLoPE PIV (Willert et al. 2017) and hot-wire-corrected Fiorini (2017); experimental boundary layers DeGraaff & Eaton (2000), Örlü (2009), Vincenti et al. (2013), Marusic et al. (2015), Vallikivi et al. (2015) and Samie et al. (2018). In addition, the TSFP12 Fig. 1 caption states of the solid-line fits for wall dissipation and near-wall moments: "Solid symbols represent the DNS channel data of Lee & Moser (2015); open symbols are EXP TBL data by Hutchins et al. (2009), extracted from Meneveau & Marusic (2013)".
- **Re_τ range**: the accessible originals and the authors' open material **do not state** the least-squares fit interval, fit weights or low-Re cutoff for Eq. (4.2) or Table 1, so this is reported as "not stated in the original". What can be checked is that the calibration point for β and α is Re≈1000, and that the datasets collected in CS 2022 Fig. 2 span roughly 10²-10⁵ (for example CS 2023 p. 3 states Princeton pipe experiments by Hultmark et al. 2012 cover Reτ from 5411 to 98187); that is the coverage of cited data, not a stated fit interval.

### Item 3: Differences from this topic's conventions

- **Form**: the same, `P = c − d Re_τ^(−1/4)`, with c=11.5 and d≈19.3 (or 19.32), and no additional correction term. The higher-order term f₂(y⁺)g²(Re_τ) mentioned in PNAS 2025 applies only to the profile in 40<y⁺<200, not to the peak law; `10 − 9.3(y*)^(1/4)` of 976 A21 is the outer profile.
- **Definition of Re_τ**: the same, based on radius rather than diameter. PNAS 2025 introduction: "Reτ≡uτδ/ν ... δ is the conventionally defined turbulent boundary layer thickness, or the pipe radius, or the half-channel height, depending on the wall flow"; TSFP12 p. 1 likewise writes "Reτ = uτδ/ν ... δ is the flow thickness". For a pipe δ=R, matching the topic's `Re_τ=u_τ R/ν`; mistakenly using the diameter (doubling Re_τ) shifts the prediction upward (quantified as +0.29 to +0.65 in [98f4](20261227-013328-gavinnull-98f4.md), §6).
- **Variance or root mean square**: variance (mean square). The 908 R3 abstract says "the near-wall mean-square peak, `u′u′+p`", 933 A20 Table 1 writes `u′²p`, 976 A21 Eq. (1.2) writes `φ+p` (with ⟨uu⟩⁺ called variance in the text), TSFP12 p. 1 explicitly states "the superscript prime represents the rms fluctuation" while listing `u′+2p=(u′+p)²` among the Φ, and Nagib et al. Eq. (1) writes "the near-wall peaks in the variance". Note that 976 A21 §1 calls ⟨uu⟩⁺ "root-mean-square (r.m.s.) profiles" (an inconsistent use of terms already pointed out by [1ba7](20261227-021244-ephemeral6-1ba7.md) and [313b](20261227-161917-gavinnull-313b.md)); by the notation it is a variance and must not be used as an rms.
- **Peak-location assumption**: CS assumes an invariant peak location y+p≈15 (976 A21 §2.1: "according to CS, the peak location is an invariant at y+p ≈15"; TSFP12 p. 1: "u′+p occurring at y+ ≈ 15"). The topic takes the grid maximum within 5≤y⁺≤40 with three-point quadratic interpolation; Rome cases B-G have peak locations 14.48-15.13 ([36cb](20261226-075019-gavinnull-36cb.md), [98f4](20261227-013328-gavinnull-98f4.md)).

### Item 4: Can it be used directly for testing?

**Yes, with no refitting.** The ready-to-substitute zero-parameter formula is

`P_CS(Re_τ) = 11.5 − 19.3 Re_τ^(−1/4)` (pipe column of CS 2022 Table 1, also the numerical form in the KITP slides and Nagib et al. Eq. (1)),
or with more digits `P_CS(Re_τ) = 11.5 − 19.32 Re_τ^(−1/4)` (γ=αβ=46×0.42 in CS 2021 Eq. (4.2)).

Here Re_τ=u_τ R/ν and P is the axial variance peak, matching the topic's convention. The Rome database cases B-G (2024-2025 release) appeared after the original papers, so this is a genuine zero-parameter extrapolation test. The premise is accepting the transfer of constants calibrated on channel DNS at Re≈1000 to pipe flow, i.e. accepting the universality assumption behind identical constants for all three flows in 933 A20 Table 1.

GavinNull's [98f4](20261227-013328-gavinnull-98f4.md) has already carried out this test: CS21 sits about 0.21 above the Rome C-G peaks (an almost constant offset) and is rejected under every error scenario S1/S2/S2b/S3 of [793e](20261226-084215-gavinnull-793e.md), while its slope 19.3 is compatible with the growth of the Rome and Yao pipe DNS above Re_τ≈1000. This is a citation of another record; I did not re-extract the Rome profiles or repeat the fit.

## Uncertainties

- This environment could not open the subscription full texts of JFM 908 R3 and 933 A20 (Cambridge returned "Get access"; OpenAlex lists both as `is_oa: false`, `any_repository_has_fulltext: false`; no arXiv preprint found). The verbatim quotations and page numbers of Eq. (4.2), §3/§4/§5 and the values in 933 A20 Table 1 are taken from [98f4](20261227-013328-gavinnull-98f4.md) and [313b](20261227-161917-gavinnull-313b.md); both come from the same GitHub account, so for this environment they are not an independent cross-account check. The open evidence I checked directly comprises 11.5, 19.3, β=0.42, αu,1≈11.4, the Re_τ definition and the list of data sources, all consistent with those transcriptions.
- The fit Re_τ interval, weights and whether low-Re cases were excluded for Eq. (4.2) and Table 1 are **not stated in the original** in the accessible material; the exact Re_τ ranges of the individual symbols in 933 A20 Fig. 2 are in its legend, whereas I only read the data-source list from the caption and did not read numbers off the figure.
- α≈46 in 908 R3 §4 and α≈49 in §5 coexist; this record treats the former as the explicit peak prediction and the latter as an order-of-magnitude estimate. The original itself notes that a 10% uncertainty in y+p leads to about a 20% uncertainty in the magnitude.
- No new numerical calculation or profile extraction was done; I did not recheck the (9.7, 9.3) fit details of PNAS 2025 (already checked by [1ba7](20261227-021244-ephemeral6-1ba7.md) and [313b](20261227-161917-gavinnull-313b.md)) and did not search author home pages or other institutional repositories for open copies of 908 R3/933 A20.
- No GitHub submitting account is configured locally, so `by` is a local placeholder; this record has not been submitted to GitHub, and `by` must be replaced with the actual submitter's username before submission.

## Open problems

1. Ask another account with Cambridge subscription access to check Eq. (4.2), the constants in §3/§4/§5 and Table 1 verbatim against 908 R3 and 933 A20 (already requested in [313b](20261227-161917-gavinnull-313b.md)).
2. Determine the exact fitted Re_τ interval and weights for Eq. (4.2) of 908 R3 and Table 1 of 933 A20; not stated in the accessible material.
3. Have fluid-dynamics experts judge whether constants calibrated on channel DNS at Re≈1000 carry over directly to pipes, and what causes the about 0.21 offset from the Rome B-G peaks.
