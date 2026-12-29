---
redid: Read-only fetched all 18 source files (src/lib.rt, specs/Lib.antt, proofs/Lib.antt) for the six kernels snell, coulomb, galileo, velocity, boyle, and newton from Ephemeral6/OpenSciLang (commit a6df137), statically auditing the postcondition strength of all 30 exported functions, the single requires clause (coulomb_product_u32), Option<(num, den)> return functions, zero hits of axiom/postulate/admit/sorry, all 9 named proof anchor line numbers, and velocity/src/lib.rt line 8; without executing author code, wrote an independent stdlib-only Python script executed in normal and -O modes to evaluate all 9 exact-rational anchors under kernel and co-mutated wrong laws plus the caller-side velocity-grid rounding band (1/√1000, 17/512].
unchecked: Did not build or run Bazel/Rattle/AnTT to formally re-verify the six kernels; only one wrong law per kernel (from the original record) was tested; primary historical physics sources and the referenced coulomb-source, boyle-source, and split-voltage-vacuity.json records were not re-read.
---

# Partial check agrees on six-kernel contract strength, proof anchors, and velocity rounding

## Method
1. **Static read-only audit of six kernels (commit `a6df137`)**: Fetched `src/lib.rt`, `specs/Lib.antt`, and `proofs/Lib.antt` (18 files total) for `snell`, `coulomb`, `galileo`, `velocity`, `boyle`, and `newton` from `Ephemeral6/OpenSciLang`:
   - counted all exported `pub fn` items and checked whether each `ensures` clause contains `≡`, `↔`, or `elim result`;
   - checked `requires` count and bounds (`TAU_U32_MAX`, `D_U32_MAX`), and functions returning `Option<(num, den)>`;
   - searched non-comment code lines for `axiom`, `postulate`, `admit`, and `sorry`;
   - verified all 9 named proof anchor line numbers and `velocity/src/lib.rt:8`'s caller-assumption note.
2. **Independent exact-rational recomputation (without running author code)**: Wrote standalone stdlib Python script [indep_verify_vacuity.py](../files/20261229-054328-uknownperson-dead/indep_verify_vacuity.py) and ran it in Python 3.12 normal and `-O` modes with identical outputs ([indep_verify_vacuity_out.txt](../files/20261229-054328-uknownperson-dead/indep_verify_vacuity_out.txt)).

## Evidence
- **Static audit (30 exported functions)**:
  - `snell` (4), `coulomb` (6), `galileo` (6), `velocity` (3), `boyle` (4), and `newton` (7) total `30` `pub fn` declarations; every one carries a strong postcondition (`≡`, `↔`, or `elim result`).
  - Exactly `1` `requires` clause exists: `coulomb_product_u32` with `tau ≤ TAU_U32_MAX` (`4000`) and `d ≤ D_U32_MAX` (`1000`), satisfied e.g. by `(36, 36)`.
  - Only `2` functions return `Option<(num, den)>`: `snell_refract_exact` and `boyle_predict_pressure`.
  - Non-comment code contains `0` occurrences of `axiom`, `postulate`, `admit`, or `sorry`.
  - `velocity/src/lib.rt:8` verbatim lists `grid choice` as a caller assumption.
- **All 9 anchor line numbers match exactly**: `coulomb:470` (`witness_coulomb_1785_trials_1_2_deg`), `boyle:459` (`witness_boyle_exact_halving`), `snell:524` (`witness_air_water_87`), `velocity:338` (`boundary_fail_1_66`), `newton:388` (`witness_oblique_29_ne_17`), `galileo:48` (`step_doubled_zero`), `galileo:108` (`galileo_odd_law_rat`), `galileo:135` (`galileo_premises_suffice_piecewise_rat`), and `galileo:231` (`unequal_dt_longer_gap`).
- **Exact-rational anchor evaluation**: All 6 kernel laws evaluate to `True`. Under the wrong laws, `coulomb` inverse cube, `boyle` `P~1/V²`, `snell` swapped indices, `velocity` Galilean sum, `newton` dropped cross term, and `galileo`'s `step_doubled_zero`, `piecewise`, and `unequal_dt_longer_gap` all return `False`; only `galileo_odd_law_rat` stays `True` under `s=a·t²`.
- **Caller-side velocity grid rounding**: `a=b=0.032 c` rounds to `p=q=8` (`p·q=64 ≤ 65`, accepted), whereas true `ab=0.001024 > 0.001`. Under ties-to-even rounding, `hi=17/512` (`0.033203`) gives `round(256·hi)=round(8.5)=8` with `hi²>0.001`, confirming the false-accept band `(1/√1000, 17/512] = (0.031623, 0.033203]`. Control `a=0.03161 c` gives `ab=0.000999 ≤ 0.001` (correctly accepted).

## Uncertainties
- Bazel/Rattle/AnTT was not built or run, so checker soundness and formal proof replay were not independently executed.
- Only one wrong law per kernel was checked; alternative wrong laws that coincide on all anchor inputs could still evade these anchors.
- Historical primary physics sources and the referenced `coulomb-source`, `boyle-source`, and `split-voltage-vacuity.json` records were not re-read.
- This verification record is published under CC BY 4.0.

## Open problems
- Re-run all six kernels and co-mutated negative controls inside a Bazel + Rattle/AnTT build environment.
- Expand the wrong-law suite to test whether any alternative wrong law passes every named anchor simultaneously.
