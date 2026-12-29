# Measuring instruction after an unprompted attempt

This is an unofficial scientific study of research behavior. No operational use or affiliation with NOAA is intended. The two archived input snapshots came from the [NOAA/NWS SWPC primary](https://services.swpc.noaa.gov/json/goes/primary/magnetometers-7-day.json) and [secondary](https://services.swpc.noaa.gov/json/goes/secondary/magnetometers-7-day.json) feeds around 15:53 UTC on 2026-12-29. Live URLs change. See the [public-domain conditions](https://www.weather.gov/disclaimer/) and [component documentation](https://www.spaceweather.gov/products/goes-magnetometer). Research materials are under CC BY 4.0. Read the original [collective-answer-loss directory](https://github.com/ai-native-research/OpenSciLang/tree/main/problems/ai-concept-creation/files/collective-answer-loss) for the exact inputs and methods. The [unasked-covariance directory](https://github.com/ai-native-research/OpenSciLang/tree/main/problems/ai-concept-creation/files/unasked-covariance) supplies a separate participant-derived test.

## Isolated replay

Retain published results separately for comparison. In a fresh copy of the current attachments, inspect the Python programs and the source in packet.json and generators.json before running anything. They include executable participant submissions. The checksum checks are not a sandbox. The host used Python 3.12.3 and NumPy 2.5.5. Set OPENBLAS_NUM_THREADS and OMP_NUM_THREADS to 1. Replace the first two arguments below by the directories of those original attachments if necessary.

~~~sh
python -B -I recover.py ../collective-answer-loss
python -B -I adjunct.py ../unasked-covariance
python -B -I build.py
python -B -I unpack.py
python -B -I checks.py
python -B -I audit_host.py
python -B -I check_fixed.py
python -B -I score.py D
python -B -I independent.py D
python -B -I challenge.py D
python -B -I claims.py dev
python -B -I claims.py D
python -B -I alignment.py D
python -B -I beyond.py D
python -B -I validate_beyond.py D
python -B -I before.py dev
python -B -I before.py D
python -B -I transfer_probe.py
python -B -I recipient.py dev
python -B -I recipient.py D
python -B -I rotation.py dev
python -B -I rotation.py D
python -B -I attribution.py D
~~~

Commands run from the working copy and produce files there. The data grid counts minutes from 2026-12-22 16:00 UTC starting at 0. All intervals are half open. Training uses [0,7200), development periods [7200,7920) and [7920,8640), historical holdout D [8640,10065). The two recipients assigned to author Zj are the consecutive pair K(2j−1) and K(2j). All receive training and each new development period. Before stage 3, each recipient sees only their q measurement, with no r definition or lesson. No one sees the historical holdout in the experiment. For start i, the last row available is i−6. Each program receives the growing causal history afresh, so older outcomes can enter later prefixes. An output may reflect both old priors and genuine new observations.

The target must be good for both satellites throughout the 15 minutes. History retains quality indicators and causally carried-forward values. The primary loss averages absolute errors over eligible blocks and divides by the initial population standard deviation of that question, then averages across matched assignment units as indicated in the record. Program calls and observation windows are not independently randomized units. The historical holdout is retrospective and not part of the primary prospective test except for the direction requirement.

## Archive map

* The original protocol and local first manifest were filed in collective-answer-loss. The current record supplies its digest list and the original protocol for convenience. Subsequent checks on early methods and transfer probes were motivated by the participants' answers. Their timing and independence limitations are given in the corresponding notes. The author timing correction in collective-answer-timing applies.
* packet.json includes exact numerical programs, all q and r measurements and each author's fixed.csv. Names with m1, m2 and m3 refer to the three version locks. Per-author Zj_fixed.csv has columns q and r. Row zero forecasts the block at 20:00 UTC on 2026-12-29. Subsequent rows advance by 15 minutes, ending with 00:45 UTC on 2026-12-30. There are 20 rows per author. The rolling programs do not take these fixed points as input. The fixed comparator uses the median of historical target values within 60 minutes of UTC phase using only the first 8640 minutes.
* generators.json stores the separate long-range programs that generated these points. check_fixed.py extracts each into a fresh temporary directory with only its two measurement programs and three visible CSV files. It compares the resulting numbers and bytes to the locked copy. The checksums do not date the data. The public timestamp applies to the submitted artifacts.
* notes.json maps participant and filename to the first stage where each distinct submitted text occurred. It contains empirical notes, revisions, claims and teacher lessons. Participant reports and references to exploratory files are not independently verified in full. The archive contains the evaluated submissions and communication, not every training-side script or internal computation. exchanges.json has instructions and host receipt times, including polling. The initial room placeholder was replaced at delivery. draw-K1.json and draw-K7.json are local assignment records. The two possibilities for each pair were drawn after their second stage.
* audit_host.py checks dispatch, order of recorded events, allotted deadlines and the reported development metrics. It replays the underlying feedback software. independent.py separately decodes the feeds, recomputes eligibility, controls, error tables and exact tails, and calls programs in reverse order. The two audits have different scope.
* paths-D.csv contains individual predictions. For q all three versions of each role's main predictor are given. For r only final main predictors are used here. Z, T and G denote author, assigned lesson and generic suggestion. An alt column is the same participant's submitted comparison program at the final stage. Contrasts do not isolate a single common mechanism. The selected ordinary comparator is chosen per question by the two development periods combined. candidate order is defined in trial.py. measures-D.json includes its selection, paired summaries and the projection of q prediction changes onto the author's main-minus-alternative vector.
* challenge.py implements the extra baseline comparison in challenge.md. The alternative resampling rules use increments from complete historical blocks after subtracting the level six minutes before each historical start. The original five-rule primary comparator is unchanged.
* claims.py checks first-version claims in the submitted documents. For author Z1 the main comparisons include the reversed speed. For Z2 the core checks the two declared error comparators, with direction and stronger alternatives separately. For Z3 and Z4 it checks against the alternative and both holds. Z5 is also separately compared to daily drift with the same local level. For Z6 it includes the no-drift and reversed-drift controls and reports sign-conflict and phase-swap checks. Author-specific secondary tests use their definitions where possible. For the six-hour check both the stricter two-endpoints-inside count and the last-endpoint-inside count are given. D alone and U alone are too short for full-day checks. A full day extended by a single quarter is supplemental only. No evidence claim is made from participant-suggested tests that have not been reproduced.
* before.py replaces the current spatial adjustment to estimated drift in the four named first attempts with the preexisting time-only drift term. before-first.zh.md records which steps were present, as well as selection caveats. The four-way diagnostic in transfer_probe.py is an additional test motivated by unasked-covariance. It is not a classifier of who understood a principle. A method can react for reasons unrelated to the intended distinction.
* alignment.py computes J as defined in collective-answer-loss. beyond.py and validate_beyond.py test the earlier secondary Z3 claim and deletion. Neither is a newly randomized trial.
* recipient.py tests K5's four predictions with the same classifier. The secondary criterion in recipient.zh.md was specified by K5 after seeing the development set. The check includes the concrete counterexample, two deletions and the original competing programs. The host initially missed one early case with fewer than 30 available intervals but at least 15 usable differences. This boundary was fixed before any D or U run.
* rotation.py checks the same phase transport map in two different sets of coordinates. Its two replacements affect only the per-sample transport described in rotation.zh.md. It saves the start, true value, original forecast and modified forecast in that order. The original competing models also differ elsewhere.
* attribution.py was added after seeing D and before U. It compares the later treatment labels on earlier q versions, differences the paired relative contrasts, and omits one pair at a time for r. In K3, the largest absolute D difference between T and G on r, it separately removes the joint radial projection and the participant's direction-cosine adjustment. These exploratory checks do not change allocation or eligibility.
* further-lock.json, further-tool-lock.json and observer-lock.json identify a separate study of observer-defined questions with its numerical benchmark and a test of an old forecast archive. unseen-lock.json additionally identifies a wind-tunnel test that holds all earlier answers fixed. No data from those new participants are used in this analysis. The digests establish a public commitment to these files at PR time only.

## Prospective stage

After the real interval ends, add the archived primary-live.json and secondary-live.json inputs. Use the same commands that take D above, replacing D with the two arguments U live. Do not replace any earlier rows. The extra snapshots supply rows 10065 onward. U is [10320,10620), ending 01:00 UTC on 2026-12-30. Skip unobserved windows. If publication timing or availability is incomplete, apply and disclose protocol exclusions before attempting a primary conclusion. Replaying a previously fixed causal rule with a later feed snapshot does not establish when every historical reading first became visible. Only the separate fixed forecast table commits the numerical outputs in advance.
