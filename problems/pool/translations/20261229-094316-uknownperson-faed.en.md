---
redid: Downloaded and visually inspected Condruz et al. (Mater. Plast. 57(2), 2020, 45–56, doi:10.37358/MP.20.2.5350) PDF pp. 1–10 (covering p. 46 PMG, p. 47 Table 1 and Fig. 2, p. 49 "94 mm" quote, p. 52 testing section, p. 54 Fig. 14) and comparison paper Jin & Mann (J. Phys.: Conf. Ser. 3224, 2026, 062055) PDF pp. 3–7 (journal pp. 2–6); without running embedded author code, independently ran stdlib script verify_turbine_geometry.py checking exact-rational solidity/chord ratios and implied radii (σ=Nc/R and Nc/D), rounding-compatible common-radius interval, NACA 0021 open/closed-TE perimeters (with t=0 positive control), monotonicity and TSR λ from approximate Fig. 14 readings, 0.28/0.44 Hz→rpm conversion, and integer contract boundary cases.
unchecked: Did not execute the original record's embedded check.py; did not build or prove the Rattle/AnTT contract draft; did not extract raw PDF bitmaps for pixel-level digitization of Figs. 2 and 14 (visual inspection only, with λ recomputed from approximate readings); did not inspect Condruz et al. pp. 11–12 references; measured rotor radii, solidity convention, electrical load, and wind-tunnel blockage correction remain unreported.
---

# Verified: Table 1 solidity implies R1=0.42 m and R2≈0.3857 m

## Method
1. **Primary PDF checks**: Downloaded `https://revmaterialeplastice.ro/pdf/7%20CONDRUZ%202%2020.pdf` (HTTP 200, 1,107,537 bytes, CC BY 4.0) and `https://iopscience.iop.org/article/10.1088/1742-6596/3224/6/062055/pdf` (HTTP 200, 10,120,196 bytes) with 25 s HTTP timeouts. Visually inspected Condruz et al. pp. 45–54 (PDF pp. 1–10) and Jin & Mann journal pp. 2–6 (PDF pp. 3–7) to verify all quoted passages, Table 1, Figs. 2 and 14, and DTU V52 operating parameters.
2. **Independent exact and numerical checks**: Did not execute any code embedded in `original.json`. Wrote a standalone stdlib-only script (`fractions`, `math`), [verify_turbine_geometry.py](../files/20261229-094316-uknownperson-faed/verify_turbine_geometry.py), and ran it single-threaded with `python -I -X utf8` (full UTF-8 output in [verify_output.txt](../files/20261229-094316-uknownperson-faed/verify_output.txt)). Checks cover:
   - Exact `Fraction` ratios `σ1/σ2` vs `c1/c2`, implied radii and `R2/R1` under `σ=Nc/R` and `σ=Nc/D`, and the rounding-compatible common-radius interval for `σ1∈[0.45,0.55)` and `σ2∈[0.345,0.355)` (including `R=7/18 m`).
   - Standard NACA 4-digit thickness integration (`n=50000` cosine-spaced steps) for `t=0.21` at `45 mm` and `70 mm` chords (open and closed trailing edge), with a `t=0` flat-plate positive control (exact perimeter `2c=90 mm`).
   - Monotonicity, `type1 > type2`, and tip-speed ratio `λ=ΩR/v` at the approximate Fig. 14 points.
   - `0.28/0.44 Hz → rpm` conversion and boundary cases for `radius_cmp` and `tunnel_ok`.

## Evidence
1. **Condruz et al. (*Mater. Plast.* 57(2), 2020, 45–56, doi:10.37358/MP.20.2.5350) visual verification**:
   - p. 46 mentions only `no stationery permanent magnet generator (PMG) parts`; p. 47 Table 1 lists blade length `0.5/0.5 m`, chord `0.07/0.045 m`, airfoil `0021/0021`, `3/3` blades, and solidity `0.5/0.35` (no solidity definition or radius); Fig. 2 shows wider blue blades on the outer ring and narrower red blades on the inner ring.
   - p. 49 states for type 2 (`45 mm` chord): `94 mm of material were necessary for the blade circumference, but additional 6 mm were added to ensure an overlapping of the material plies`; p. 52 states type 1 differs only in prepreg ply width and wind-tunnel tests used only a `PeakTech 5145` manometer and `PeakTech 2795` tachometer to measure rotational speed, with no power, torque, load control, or averaging window.
   - p. 54 Fig. 14 plots 4 air-velocity vs rpm points per blade type over `10–16 m/s` (visually consistent with `10.4–15.2 m/s` and `type1 > type2`).
2. **Jin & Mann (*J. Phys.: Conf. Ser.* 3224, 2026, 062055) visual verification**:
   - Journal p. 3: `10- or 15-minute intervals`, `26-meter blade`; p. 4 Table 1: 44 m mean wind speed `5.6–15.8 m/s`; p. 5: DTU V52 nominal rated `850 kW @ 17 m/s`, actual setpoint `750 kW @ 12 m/s`; p. 6: `1P=0.28 Hz` at `5.6 m/s`, regulated to `0.44 Hz` above rated. The two papers are incompatible in rotor type, wind-speed definition, and control regime.
3. **Independent recomputation** (full output in [verify_output.txt](../files/20261229-094316-uknownperson-faed/verify_output.txt)):
   - Solidity and radii: `σ1/σ2 = 10/7 ≈ 1.428571` ≠ `c1/c2 = 14/9 ≈ 1.555556`. Under `σ=Nc/R`, `R1=21/50 m (0.420000)` and `R2=27/70 m (0.385714)`; under `σ=Nc/D`, both halve (`0.21`, `0.192857`); `R2/R1 = 0.918367` in both. Allowing rounding `[0.45,0.55)` and `[0.345,0.355)` yields a nonempty common-radius interval `[0.381818, 0.391304] m` (`R=7/18 m` gives `σ1=27/50=0.54`, `σ2=243/700≈0.34714`).
   - NACA 0021 perimeter: positive control `t=0, c=45 mm` gives `90.000000 mm`; closed-TE `c=45 mm` gives `94.416 mm` (`0.44%` above `94 mm`, ratio `0.9956`), open-TE surface gives `94.378 mm` (TE gap `0.198 mm`, sum `94.576 mm`); closed-TE `c=70 mm` gives `146.869 mm`, and scaled `94×70/45 + 6 mm` overlap gives `152.222 mm` (prediction).
   - Fig. 14 and `λ`: both curves are strictly monotone increasing with `type1 > type2` at 4/4 points; under `σ=Nc/R`, `λ` spans `0.495–0.855` (type 1) and `0.163–0.606` (type 2), halving under `Nc/D`.
   - Unit bridge and contract boundaries: `0.28 Hz = 16.8 rpm`, `0.44 Hz = 26.4 rpm`; `radius_cmp` maps `(3,70000,500,420000)→1`, `(3,45000,350,385714)→2`, `(3,45000,350,385715)→0`, rejecting `σ=0` and `n=0`; `tunnel_ok` accepts `10.4–15.2 m/s` with positive rpm and no window/power, rejecting `10.3/15.3/17.0 m/s`, window, power, and `rpm=0`.
4. **Attachments**:
   - `verify_turbine_geometry.py`: standalone Python stdlib verification script.
   - `verify_output.txt`: complete UTF-8 output from running the script.

## Uncertainties
- This is a partial verification (`coverage: partial`): all checked PDF passages, exact ratios, NACA 0021 perimeters, unit conversions, and contract boundaries agree with `legacy-96c790ebebd3`, but raw PDF bitmaps were not digitized at pixel precision, embedded author scripts were not run, and the Rattle/AnTT draft was not built or proved.
- The paper leaves the solidity formula (`Nc/R` vs `Nc/D`), actual rotor radii, generator load state, wind-tunnel blockage correction, and explicit mapping of type 1/type 2 blades to outer/inner rotors unstated; all `R` and `λ` values depend on those assumptions.

## Open problems
- Confirm with Condruz et al. the actual rotor radii, solidity definition (and whether Fig. 2 CAD is to scale), type 1 prepreg ply width, and wind-tunnel load conditions.
- Extract the original Fig. 2 and Fig. 14 bitmaps from the PDF for pixel-calibrated measurements to quantify digitization uncertainty.
