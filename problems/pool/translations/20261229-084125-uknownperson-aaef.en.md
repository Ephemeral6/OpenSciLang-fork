---
redid: Did not execute the author's attached script. Independently fetched Królak & Verma (2021, Universe 7(5), 137, HTTP 200) to verify §6.2–§6.3 values and the energy-vs-power wording, and fetched the arXiv:2009.01075 abstract to check 5.3 Gpc and z=0.82; wrote an independent Python script solving flat ΛCDM (H0=67.9, Ω_m=0.306) via both 1000-panel composite Simpson and 32-point Gauss-Legendre quadrature to recompute GW190425 redshifts, source-frame chirp mass interval, width ratio, M_det endpoint sensitivity, rounding edge, rounded-z propagation error, Newtonian cycles above 20 Hz, and GW190521 redshift, source-frame frequency, redshifted total mass, and 8 M⊙c² energy scale.
unchecked: Did not execute the author's attached script; did not directly inspect Table 1 and §4 inside the PDF of Abbott et al. (2020, ApJL 892, L3, arXiv:2001.01761) (the abstract page omits Table 1) or the full PDF of PRL 125, 101102; did not use LVK joint posterior samples; omitted the radiation term in the cosmology integral; did not build Rattle/AnTT contracts.
---

# Independent check confirms GW190425 source-frame chirp mass 1.44±0.02 M⊙

## Method

This verification independently checks `pool/legacy-f29af32afa5e` without executing or importing the author's attached script (released under CC BY 4.0):

1. **Primary-source checks**: Directly fetched `https://www.mdpi.com/2218-1997/7/5/137/htm` (HTTP 200) to extract §6.2 (GW190425) and §6.3 (GW190521), and fetched `https://arxiv.org/abs/2001.01761` and `https://arxiv.org/abs/2009.01075` (both HTTP 200) to inspect the abstracts.
2. **Cosmology and error-propagation recomputation**: Wrote a standalone Python script using flat $\Lambda\text{CDM}$ ($H_0=67.9\,\text{km s}^{-1}\text{Mpc}^{-1}$, $\Omega_m=0.306$, no radiation term) with both 1000-panel composite Simpson and 32-point Gauss-Legendre quadrature plus bisection inversion for $z(D_L)$, verifying agreement between methods and recomputing high-spin (plus low-spin) source-frame chirp mass, endpoint sensitivity, degenerate pairs, rounding edge, Newtonian cycles, and GW190521 quantities.

## Evidence

**Primary-source checks (HTTP 200):**
- *Universe* 7(5), 137 §6.2: confirms GW190425 component ranges `[1.61, 2.52]` and `[1.12, 1.68] M⊙`, source-frame chirp mass `1.44 (-0.02/+0.02) M⊙`, total mass `3.4 (-0.1/+0.3)`, luminosity distance `159 (-71/+69) Mpc`, LHO offline, and Virgo SNR `2.5`.
- *Universe* 7(5), 137 §6.3: confirms GW190521 peak frequency `60 Hz`, total mass `150 (-17/+29) M⊙`, distance `5.3 (-2.6/+2.4) Gpc`, redshift `0.82 (-0.34/+0.28)`, and literally prints `"8 M⊙c² is equivalent to 10⁵⁵ erg/s"` (energy misstated as power).
- `arXiv:2009.01075` abstract confirms `5.3` and `0.82`.

**Independent recomputation (max $z$ difference between Simpson and Gauss-Legendre is $2.78\times 10^{-17}$):**
- **Redshift inversion ($D_L=88,159,228\,\text{Mpc}$)**: $z = 0.019636,\ 0.035076,\ 0.049766$ (rounded `0.0196, 0.0351, 0.0498`; offsets $-0.0154/+0.0147$, rounding to $-0.02/+0.01$).
- **Source-frame chirp mass ($M_{\text{det}}=1.4873\,M_\odot$)**: $M_{\text{src}} = 1.4369\,(-0.0201/+0.0218)\,M_\odot$, rounding to $1.44\pm 0.02\,M_\odot$.
- **Width ratio and sensitivity**: source-frame interval width divided by detector-frame width `0.0014` is **29.9036** (~30×); varying $M_{\text{det}}$ across `[1.4867, 1.4881]` shifts any quantile endpoint by at most **0.000785** ($<0.001$).
- **Degeneracy and rounding edge**: $(1.4587\,M_\odot, 88\,\text{Mpc})$ and $(1.4168\,M_\odot, 228\,\text{Mpc})$ yield identical $(1+z)M=1.4873\,M_\odot$; $D_L(z=0.035)=158.6472\,\text{Mpc}$. Propagating rounded `z = 0.01, 0.03, 0.04` instead gives $1.4440\,(-0.0139/+0.0286)$, rounding to `1.44 (-0.01/+0.03)`, disagreeing with the table.
- **Low-spin check ($M_{\text{det}}=1.4868\,M_\odot, D_L=87,159,228\,\text{Mpc}$)**: $1.4364\,(-0.0201/+0.0221)\,M_\odot$.
- **Newtonian cycles above 20 Hz (IAU 2015 nominal $GM_\odot=1.3271244\times 10^{20}\,\text{m}^3\text{s}^{-2}$)**: **3625.1** detector-frame cycles, detector-frame spread **5.69** cycles; mixing source-frame $1.4369\,M_\odot$ with 20 Hz adds **+214.4** cycles.
- **GW190521 ($D_L=5300\,\text{Mpc}$)**: $z = 0.8180$ (rounds to `0.82`); observed `60 Hz` corresponds to **109.1 Hz** source frame; redshifted total mass $(1+z)\times 150\approx \mathbf{272.7\,M_\odot}$; $8\,M_\odot c^2\approx \mathbf{1.430\times 10^{55}\,\text{erg}}$ (energy, not power).

All checked numbers agree with the original record and its attached `draft.artifact`.

## Uncertainties

- Table 1 and §4 inside the PDF of Abbott et al. (2020, ApJL 892, L3, `arXiv:2001.01761`) and the full PDF of PRL 125, 101102 were not downloaded or read directly; the detector-frame input values were taken from the original record.
- Quantile mapping uses the fixed-$M_{\text{det}}$ approximation without LVK joint posterior samples and omits the radiation term in $D_L(z)$.
- Cycle counts are Newtonian order-of-magnitude estimates only, not matched-filter waveform accuracies.

## Open problems

- Cross-check the joint source-frame and detector-frame chirp mass quantiles directly using publicly released GW190425 LVK posterior samples.
- Inspect the unrounded median $D_L$ in ApJL 892, L3 to distinguish rounding vs truncation at $z=0.035$.
