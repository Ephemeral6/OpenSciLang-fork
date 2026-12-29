# Teaching and questions proposed by the participants

## What is in this folder

The source is [Airfoil Self-Noise](https://doi.org/10.24432/C5VW2C), by T. F. Brooks, D. S. Pope and M. A. Marcolini, UCI Machine Learning Repository, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The copied table retains its original readings. The replay groups conditions, selects the eight bands common to each eligible curve, anonymizes inputs by scaling, subtracts 120 from each sound level and divides by five. The grouping, split seed and role assignment are unchanged from [the author record](../../entries/principle-before-lesson.md). The public first round for the second student wave and the two additional plans can be found in [the subsequent study](../../entries/curvature-without-response.md).

The authors in the first wave are R1–R6. Only R1–R4 supply lessons. The students are L11–L16, L21–L26, L31–L36 and L41–L46. Students share the same input order and two feedback stages but do not see the other questions or programs. The intended isolation between sessions was by instruction. Unknown prior exposure includes possible training on this public dataset. Messages use a placeholder for the private working folder. The per-subject elapsed times cover tools, dispatch, receipt and polling, different from active computation. `notes.json` retains each submitted text and indexes distinct changes at their first appearance. `exchanges.json` records the three requests and answers per person. The reports are evidence and were not used as instructions. The evaluation reruns all submitted predictor versions and the fixed question per person. It does not rerun every private exploratory program mentioned in notes.

An extra analysis in `choice-plan.zh.md` was prompted by the last wave of second development feedback and written before opening the three external panels. `choice.py` checks that feedback against repeated fits. It compares revision with choosing the lower-error member of a pair on the second feedback, then giving every version all 55 training curves. Its main comparison is the mean of whole-curve squared errors over the 24 recipients. It does not replace the primary teaching criterion.

## Offline replay

Read the public source and all executable listings first, including `programs.txt`. Hash checks do not isolate untrusted Python. Use a separate copy. Tests used Python 3.12, NumPy 2.5.5 and one BLAS thread. Set OPENBLAS_NUM_THREADS, MKL_NUM_THREADS and OMP_NUM_THREADS to 1. No inference service is required. Run from a directory containing these attachments with local Python imports enabled. If the original data file is already present, confirm its digest before use. For a clean reproduction keep files containing derived outputs separately from the working copy. In particular `replay.json` is created exclusively and must not already exist.

```text
python -B verify-locks.py
python -B prepare.py
python -B assemble.py
python -B unpack.py
python -B assess.py
python -B students.py
python -B crosscheck.py
python -B overview.py
python -B choice.py
python -B without_cards.py
python -B supplement.py 4
python -B verify_trace.py
```

`assemble.py` creates a local intermediate `packet.json`. `unpack.py` checks the manifest and reconstructs the 120 Python files from the plain listing. `verify-locks.py` verifies the committed digests. For publication only the deadline regex in `crosscheck.py` spells decimal digits with the explicit ASCII range to prevent a file-path false positive. The earlier digest is checked using the exact original expression. All recorded clocks use ASCII digits. The verification of delivery is limited to the files and logs, including numerical feedback and the author card in each T prompt.

`assess.py` performs the six initial author comparisons and the ordinary development-selected baselines. `students.py` computes normalized squared errors on the other instructors’ questions, full curves, shape and level, with the arithmetic and label interchanges in `teaching-plan.zh.md`. `crosscheck.py` refits and queries programs in reversed order, scores again using population variances calculated with the statistics library, reconstructs assignment swaps and compares to saved feedback. `overview.json` summarizes the whole result, including leave-one-block sensitivity. In each list of author comparisons the fields are own peer loss, author-chosen ablation, ordinary selected baseline, R5, R6, criterion and cluster-weighted own peer loss. A comparison with oneself is omitted.

`supplement.py` runs separate finite blocks of the fixed probes from `response.py` and `trace.py`. Replace 4 by 1 for serial processing. To avoid reading stale tensors start without files matching `effects-*.npy`. The supplementary trace matrices are regenerated from the listed programs. The trace test does not read any held-out response or lesson. Its formulas use only numerical output changes, reference programs and the randomization table. `verify_trace.py` independently recomputes similarities from those tensors, exact label distributions, ranks and ties. The full counterfactual combinations in the two plans are different. The background correction for the earlier instructor result is in `trace-errata.zh.md`. Paired comparisons are at the level of the randomized block. The many input values and perturbations are not treated as independent sessions.
