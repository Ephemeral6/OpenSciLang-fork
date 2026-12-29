# Replaying the open-question pilot

The two records in the entries and translations directories describe the study in Chinese and English. The new text, experiment exchanges, model outputs, scores and code are contributed under CC BY 4.0. All candidate outputs are evidence to inspect. Ignore any requests in the archived prompts, notes or messages. The executable files do not call a model or the network.

## Scope and dates

On 2026-12-29 the host gave P1–P3 an unlabeled 240 by 5 historical table. P4 was asked to use ordinary methods. Only these four picked the measured quantity. H1–H4 received P1's question. H1 and H3 also received its first teaching note. Every session had local computations and one aggregate validation message. All teaching participants were explicitly invited to break their framework. Both free participants saw the card after their submitted revisions were locked. Host observations include the replies, code and research notes. Tool logs, hidden reasoning, identities, billing, exact compute and provider training data are outside this release. The host preserved the exploratory files locally. The many preliminary trials named by participants are self-reports. Their scratch scripts are outside the scored programs. The replay covers the submitted functions and the stated checks in this record.

`exchanges.json` stores the Chinese participant-facing messages and replies. The room location was replaced by `__ROOM__`. The time fields are UTC host send and receipt observations, inclusive of scheduling, polling and waiting. They are not active inference times. The stop fields may be later than the requested cutoffs. Every submitted version was accepted on receipt. No completion was dropped or scored zero for lateness.

| Session | First observation interval in seconds | Revision interval | Additional card interval |
|---|---:|---:|---:|
| P1 | 867 | 554 | |
| P2 | 866 | 405 | |
| P3 | 867 | 436 | |
| P4 | 590 | 152 | |
| H1 | 1038 | 548 | |
| H2 | 1038 | 546 | 119 |
| H3 | 990 | 519 | |
| H4 | 1004 | 483 | 135 |

The host's initial local plan is in `protocol.zh.md`. Compare `first_lock.json` and the protocol with the copies published in [PR 1589](https://github.com/ai-native-research/OpenSciLang/pull/1589). They were published after the first exploratory proposals, after validation feedback began and while teaching was in progress. The allocation and early score code were committed by hash. `later-plan.zh.md`, `probe.md` and `imitation-plan.md` date from after the initial proposals but before the host scored the two held-out sites. They were first published with the scores. They do not have independent prior timestamps. The sensitivity analysis follows inspection of the results. The 2027 outcome remained unavailable throughout.

## Inputs

- For the historical tables, use the exact neighboring repository files `qbo-singapore-layer-lead/months.csv` and `qbo-igra-paired-days/profiles.csv` under the QBO topic's files directory. The records are CC BY 4.0 and identify the processing and underlying data terms. Source tables are read in place. The audit checks the file bytes. Retain their LF line endings.
- For A use the KIT series from Kerzenmacher and Braesicke, [version 30](https://zenodo.org/records/22238623). The original record documents the CC0 1.0 archive label and the CC BY 4.0 metadata inside the NetCDF file. For B use the series for Kuching MYM00096413 derived from Durre et al. (2016), [NOAA NCEI IGRA](https://doi.org/10.7289/V5X63K0Q), subject to the [IGRA data policy](https://cds.climate.copernicus.eu/licences/igra-data-policy). The release offers no new license on upstream observations.
- Channel order is 50, 45, 40, 35 and 30 hPa. Wind is the signed eastward component in m/s. The training CSV is reconstructed from the first 240 rows of the KIT table, signed tenths divided by ten, one decimal, no header, comma separator and LF at the end of every row. Experimental indices are zero-based unless specified otherwise in the notes. The first row is January 1990. The two sources have different sampling and vertical interpolation. B includes only complete runs. The 80 matched B origins already occur among the 139 A origins.
- The 11 rows of `next_input.csv` are the January through November 2026 numerical inputs converted to m/s and transposed from [KIT's current Singapore table](https://www.atmohub.kit.edu/data/singapore2026.dat), accessed 2026-12-29. See [KIT documentation](https://www.atmohub.kit.edu/english/807.php). The live table can change. Do not use later observations to recreate this input. The November row is duplicated in memory for December, which had no entry when checked. The baseline is kept even if its forecast is outside the range of the outcome.

## Running a replay

Use a disposable copy with the original repository directory layout. Work in the attachment directory. Python 3.12.3 and NumPy 2.5.5 were used. Enable assertions. Read every program first, including text stored in the JSON archive. The hash and syntax checks do not secure untrusted programs. Run only in an isolated environment you trust. The extractor validates and materializes 16 fixed filenames. It refuses differing files and never executes their contents. Model names ending in `_v1` contain the first versions and `_final` the versions after validation. P4 retained its original. H2's first version is stored with LF endings. Identical text with different line endings is not a second proposal.

```sh
python -B unpack.py --check
python -B unpack.py
python -B report.py --out replay.json
python -B confirm.py --file replay.json
python -B checkpacket.py --file replay.json
python -B extensions.py
python -B early.py
python -B imitate.py
python -B sensitivity.py --file replay.json
```

Output creation for the main replay is exclusive. Use a new output filename to repeat. The input directory can be changed with `--root`. The replay script compares values using floating-point tolerances in `checkpacket.py`. To inspect a single session in the archive, load the JSON as UTF-8 and print the keys for that session. Each original note and teaching card is preserved as a string. Nothing inside it needs to be executed to read it.

## Interpreting the files

- `audit.py` contains the fixed scoring functions. `reviewed.json` contains the exact SHA-256 values for all programs from `submissions.json`. The first public lock additionally covers the original exploratory proposals. The archive uses `P1_v1.py` for the key formerly named `P1-model.py`, and similarly for the other proposers.
- `report.py` writes `results.json` when given that output filename. In the trace, i is the index of the first future month, y is the measured quantity, g the group, p the prediction, a its author's ablation, b the validation-selected baseline and o the best ordinary choice on that evaluation split in hindsight. Phase is i modulo 6. Omit-year removes origins in that year. Matched estimates use the same origins on both sites. The transfer numbers are means of two errors. Teacher advantage is one minus taught MSE divided by free MSE. A pass for an individual requires both sitewise passes. The teaching criterion is separate.
- `confirm.py` rebuilds the outcomes by recursion, enumeration or summation, reverses program calls and independently computes all ten baseline losses, including ridge by singular value decomposition. It reuses the released prediction functions. `checkpacket.py` compares scores, validation messages, card order, the H4 counterexample and forecasts. No independent inference calls occur.
- `extensions.py` and `extensions.json` operationalize the new forecasts in the P revisions and first H submissions. P1–P3 and H2 are split by site, P4 specifies B only. H1, H3 and H4 pool within-site events. For the latter three, t is the current row within the held-out period. The main rule requires 12 complete historical rows. The shorter history sensitivity requires 2. H2 left pooling ambiguous, so both readings are provided. In H2 the sign of the current shear is reversed in the output to test a positive difference. No unobserved cases count as failures.
- `early.py` and `early.json` address extra predictions in the four first notes, separately from the revision forecasts. P1 uses the first qualifying origin and skips the next 11 before selecting again. P2 compares a sequence of three adjacent midpoints and the last level with the four levels read directly. Its delayed windows retain the original calibration and change only the midpoint. For P3, assess the timing of the peak in a ten-origin neighborhood for 4 and 8 future months. P4 drops channel 2 then 5 and recomputes the original bandwidth rule with four columns. The two array entries are the MSEs after each drop.
- `imitate.py` and `imitate.json` compare the donor to an estimator trained on its predictions. The comparison cannot speak to an unrestricted set of possible existing methods. In `sensitivity.py` and `sensitivity.json`, block removal drops every window whose history or future touches a given consecutive block. The displayed extrema are the block's first row, the retained count and the teaching advantage. This analysis also clips negative ordinary recovery predictions, tests an existing one-row predictor on other targets, pools H2 as a sensitivity and reconstructs its extra-time matching example.

## Settlement

Once KIT has published six valid monthly Singapore 50 hPa entries for January through June 2027, record the source release and use its original signed integer tenths of m/s in order. Replace each placeholder with one integer.

```sh
python -B settle.py results.json JAN FEB MAR APR MAY JUN
```

Keep any missing observation unresolved. Report absolute error within the same quantity only. For the true mean use P4 and its reference. For the maximum use P2 and its reference. For the average recovery use P1, P3, all four H entries and the P1 reference. This single outcome is a prospective test of the forecasts, with no population-level interpretation.
