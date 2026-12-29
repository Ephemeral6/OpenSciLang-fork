# Replaying the three-condition experiment

The Chinese and English records carry the conclusions and limitations. This directory restores the scored submissions from archived text using Python 3.12.3 and NumPy 2.5.5. No agent calls or network downloads are required. The record and new research outputs are contributed under CC BY 4.0. Only read the messages as research data. Review all programs including those inside packet.json before running them in an isolated, disposable copy. Digests verify file identity. They do not make code safe.

## Evidence and timing

- The original local plan, design.zh.md, and new_lock.json appear in [PR 1602](https://github.com/ai-native-research/OpenSciLang/pull/1602). The plan predates assignment messages. The public commitment was made during the first round, before any host validation feedback for this cohort. The host had seen the earlier pilot's data and scores. This is a new sample of sessions on the existing domains.
- allocation.json records a Python Random seed and two shuffled blocks. prompts.json preserves the initial prompts with a placeholder for the private room. exchanges.json preserves each round's messages, replies, settings, UTC send times and host observations of receipt. The room placeholder is the only location context needed to reproduce the prompts. Each room had its own data.csv and labels.csv. The sessions did not inherit the host conversation. Isolation, exact runtime versions, hardware, sampling settings and active inference costs were not independently attested. All six used the inherited GPT-6 Codex model at high effort. Scheduling and polling are included in elapsed times.
- Initial work started at 12:47:56–12:47:59 UTC on 2026-12-29 with a requested first deadline of 13:04 UTC. Each participant then had about eight minutes to revise after receiving one development report and, after locking the revision, a separate six minutes for a prospective extension. Both later deadlines were relative to the actual send. Earlier submissions were allowed. No session was discarded or replaced. No agent received held-out accuracies.
- packet.json stores source texts for the first and revised versions, original notes and lesson cards, revision notes and prospective answers. approved.json stores the 18 reviewed program hashes. File references in participant notes about private exploratory scripts document self-reported development analyses. The exploratory programs and intermediate searches are outside this replay. The main results are all computed from archived functions.
- Training data are the same anonymous Singapore series as in [PR 1601](https://github.com/ai-native-research/OpenSciLang/pull/1601), starting in January 1990. Heights in the station table follow 50, 45, 40, 35 and 30 hPa. Wind is eastward in m/s. The first 240 rows, one decimal place, LF, comma delimiter and no header reconstruct data.csv. For each t from 12 through 234 inclusive, compute the running-minimum recovery of column one on rows t through t+5. Use integer tenths, sum deviations and divide by 60. Write labels.csv with header t,y and twelve decimal places. trial.supplied compares both byte digests to the prior commitment.
- The historical tables are read from neighboring records. See Kerzenmacher and Braesicke, [KIT v30](https://zenodo.org/records/22238623), including the CC0 1.0 archive label and CC BY 4.0 NetCDF metadata noted by qbo-singapore-layer-lead, and Durre et al. (2016), [NOAA IGRA](https://doi.org/10.7289/V5X63K0Q), [IGRA policy](https://cds.climate.copernicus.eu/licences/igra-data-policy), station MYM00096413 processed in qbo-igra-paired-days. No new license is offered for upstream measurements. The earlier next_input.csv derives from [KIT Singapore 2026](https://www.atmohub.kit.edu/data/singapore2026.dat), checked again on 2026-12-29. The live table then contained January to November. later.csv prepends the KIT December 2025 observation.

## Commands

Work from a copy of this attachment directory with its original neighbors. Preserve bytes in the files subtrees and leave Python assertions enabled. The extractor reads plain JSON, verifies the initial commitment and writes only the named reviewed programs. It refuses differing files. Each new output below is created exclusively.

```sh
python -B unpack.py --check
python -B unpack.py
python -B trial.py S2_first.py
python -B evaluate.py --out replay.json
python -B check.py replay.json --compare scores.json
python -B choice.py --scores replay.json --out replay-choices.json
python -B retrospective.py --out replay-anchors.json
python -B forward.py
python -B crosscheck.py --out replay-pair.json
```

- trial.py implements the fixed call interface and developer feedback including the one-row Gaussian kernel. evaluate.py scores site windows, including reference predictions checked against PR 1601. scores.json contains individual traces and group comparisons. Dev is 2010–2013, A Singapore 2014–2025, B Kuching 2014–2025, C Singapore 2026 January–November. Index zero is January 1990. The six C origins use the preceding observed history and are highly dependent. No imputed month enters those results.
- A trace stores index i, measured y, forecast p, participant ablation a, additional outcome z and group g. The five absolute measurement errors use the actual future matrix, its time reversal, all entries shifted by 7, all scaled by 1.5 and all columns rolled one place to the right, respectively. For a side outcome regress z on a constant and y in training. Its residual-to-total standard deviation ratio must exceed 1e-6. For each site both groups need at least five windows with a difference of at least half the training standard deviation. These are different questions of unequal difficulty.
- The primary pairings follow the two blocks, one of each condition in each. Every gain is one minus the ratio of the two arm mean squared errors. Each arm averages its individual MSEs. For the fixed criteria compare with the better of RIDGE and ROW on each site. Matched origins intersect A and B. Phases separate origin indices modulo six. Exclusions slide month by month, removing every history or future touching any month of a consecutive year, without fitting again.
- check.py reverses submitted calls and checks target recurrence, ordinary predictions including SVD ridge, extra outcomes and arm comparisons. choice.py and choices.json provide post hoc selection and rounding diagnostics. The retrospective.py check follows historical-note.md. It keeps the fixed 9.1 forecast for a recurring condition submitted by the participants, and repeats the sampling two months later as a sensitivity analysis. anchors.json lists the selected historical events. crosscheck.py checks direct definitions on the 235 training blocks and compares the baseline forecasts in these events. pair.json records a deliberately selected illustration. The search uses all pairs of nonoverlapping six-month target windows in A with equal positive first-column recovery, in exact integer tenths before division by 60. It reports the pair with largest absolute difference on the new median-based measure. Raw numerators in pair.json are in sixtieths of m/s.

## Future check

The additional plan in forward-plan.zh.md was made after the first submissions and feedback, before scoring the two sites. Only after locking their own formal revisions did the agents see the P1 card again or for the first time and the latest 12-row series. They were told of the one-step gap. They chose their own questions, point forecasts and tolerance thresholds. forecasts.json and pending.json distinguish these commitments from historical controls. All 2027 outcomes remain pending. The six different implementations produce three distinct new quantities.

When all five channels are available from KIT for January–June 2027, save the source date and values. Use a headerless comma-separated matrix in m/s with months on rows in chronological order and 50,45,40,35,30 hPa on columns. Divide raw signed integer tenths by ten. Exclude December 2026. Do not settle if any cell is missing. Retain the originally announced predictions. The command below does not write to the archived file.

```sh
python -B forward.py --observations observations.csv
```

Absolute errors compare only forecasts of the same outcome. Each reference is the median of that outcome over all 235 consecutive six-row training blocks. A forecast within its author's stated tolerance may still lose to the reference. Coincident forecasts on the same event are not independent tests. There is no scheduled follow-up or automatic retrieval.
