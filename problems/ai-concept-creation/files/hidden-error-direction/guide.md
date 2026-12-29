# Preserving forecast scores and averaging repeated forecasts

These are two distinct information questions. The mirror test asks whether opposite error signs remain possible at the recorded score and other measured quantities. The observational test asks whether the differences removed by averaging duplicate forecasts help predict later, externally chosen quantities. Their registration times, outcomes and units of analysis differ. No new model sessions ran for these calculations.

The study uses research copies of NOAA/NWS SWPC [GOES magnetic fields](https://www.spaceweather.gov/products/goes-magnetometer) in the preceding studies. See the [NWS public-domain terms](https://www.weather.gov/disclaimer/). Study materials are under CC BY 4.0. These are research diagnostics without operational status.

## Preparation

These directions use sibling working directories. Keep the published outputs separately for comparison. Read all host and participant code first and work in clean directories. The host used Python 3.12.3 and NumPy 2.5.5 with BLAS and OpenMP threads limited to 1. Preserve the bytes of inputs covered by digests, including the original line endings. A hash verifies content identity only.

Prepare the parent directory first-program-later-questions as described in its guide, through recover.py, assemble.py and unpack.py. Keep the published D2 files there. In particular, assemble.py creates the expected packet.json locally from the readable source listing. In the earlier lessons-before-forecast archive use its published packet and reviewed digests. The baseline observations are in collective-answer-loss. Copy the attachments of this study into another directory named hidden-error-direction. Read the three local plans and the earlier observer protocol. The printed filenames in assignments are participant-facing instructions, not commands for the reader.

## Score-preserving tests

Run from the prepared first-program-later-questions directory. Programs in the following group write beside their own scripts. The last integer of the parallel commands sets the number of workers from 1 to 6. For a quick check that does not repeat searches, use recheck.py D2, post.py confirm D2, remaining.py D2 confirm and summary.py D2 on the saved result files.

~~~sh
python -B -I ../hidden-error-direction/roll.py dev 4
python -B -I ../hidden-error-direction/recheck.py dev
python -B -I ../hidden-error-direction/post.py dev 3
python -B -I ../hidden-error-direction/roll.py D2 4
python -B -I ../hidden-error-direction/recheck.py D2
python -B -I ../hidden-error-direction/post.py D2 3
python -B -I ../hidden-error-direction/remaining.py D2 6
python -B -I ../hidden-error-direction/summary.py D2
~~~

The initial two dev blocks at minutes 7920 and 7935 tested the implementation. The first test of X3 on these blocks was repeated with the batch. All full post-search comparisons of the remaining authors are for D2, with U2 intended later. The primary score-preservation test uses squared loss and also reports absolute loss separately. Multiplying a score by a constant changes numerical tolerances. The square and absolute value can have the same exact level set yet give different search behavior. There is no independent sampling of participants in this follow-up. Each fixed forecast comes from the second version submitted to the parent study for that task.

* reflect.py uses the unchanged X3 programs in versions two and three, two explicit cuts of the third version, the earlier generic solver and a solver that knows the center. The task author's third program is also included. For X3 its own entry is identical to free and is stored once. The first command launches these runs with roll.py. The reflect files contain returned arrays, counts and diagnostic elapsed times.
* recheck.py recomputes all measures and scores using an independent data reader with the same submitted new functions. It checks the bounds, opposite signs, the second forecast certificate and every saved decision. It runs forecasts in reverse order. In review-D2.json the methods early, free, local, flip, generic, oracle, own are as defined in mirror.zh.md. The flip cut stops after the first projected target if final acceptance has not already succeeded. It removes more than a single residual equation.
* post.py reuses already measured cases and adds X2 and X3 transfers, the X2 deletion and each target author's version four. remaining.py fills in the missing solver and target combinations for the unmodified third and fourth programs. Both rescore their new saved outputs. For each comparison the four counts are neither, second only, first only, both. The tag of a result file is the target author. The first key of pairs in all-D2.json identifies the solver. Earlier wins must be counted even when a new method succeeds.
* summary.py checks committed files and combines the three sets. Each authors row gives successes in version three and four over all tasks, then over peer tasks only. Any success includes comparison tools and edited programs. Prior and after refer to at least one unmodified solver in version three and four respectively. The named witness samples show forecasts, observed and constructed readings, losses and maximum standardized old-reading change. These constructed arrays are possible numerical inputs under specified constraints. They are not observations or models of the underlying magnetic field. Verification of returned arrays does not require reproducing exploratory scripts or querying private workspaces.

## Forecast archive readout

Run the following commands from the hidden-error-direction working copy. The observer scripts keep their own protocol and paths. Never combine the earlier and later studies' reviewed.json files by hand. The recovery script builds its own digest list here.

~~~sh
python -B -I recover.py ../lessons-before-forecast ../collective-answer-loss ../first-program-later-questions
python -B -I readout.py controls
python -B -I readout.py store train
python -B -I readout.py old train
python -B -I confirm.py train
python -B -I readout.py store D2
python -B -I readout.py old D2
python -B -I readout.py read D2
python -B -I confirm.py D2
~~~

Instead of rerunning the time-consuming original forecast generation, use the supplied original-train.csv and original-D2.csv and omit the corresponding store commands. The original files give forecasts at the target times and previous-day times. The old files measure the gain on old tasks after averaging, and the read files score the later questions. Confirm uses an alternative regression calculation and a separate check of archived predictions. The last and raw comparators do not depend on the archived forecast version. The six omitted-task means concern the six later targets in order and are not six separate studies.

## Future period

For U2 place the future measurement extracts, their capture record and each parent's U2-X file in the parent working copy. Follow the same steps with U2 in place of D2, retaining D2 in the scoring directories. Recover the observer files again so that the final extracts are available. No change is needed to the historical training prefix. Host clocks establish local order but are not a public registration service. The public release time of each record bounds what was committed by that date.
