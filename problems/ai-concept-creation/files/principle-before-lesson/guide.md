# Replaying the pre-instruction study

These are research materials supplied under CC BY 4.0. The raw table airfoil_self_noise.dat is from Brooks, T., Pope, D., and Marcolini, M. (1989), Airfoil Self-Noise, UCI Machine Learning Repository, [doi:10.24432/C5VW2C](https://doi.org/10.24432/C5VW2C), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The original report is [NASA RP 1218](https://ntrs.nasa.gov/citations/19890016302). The submitted .dat file is unchanged. The regrouping, sample selection, transformations, observations and experiments here are our own. There is no endorsement by the source.

Use a fresh working copy, Python 3.12 and NumPy. Set OPENBLAS_NUM_THREADS and OMP_NUM_THREADS to 1 for timing and numeric stability. Review all scripts and source inside packet.json before using them. The digest checks do not provide isolation. The evaluation executes numerical submissions. Follow the commands from this directory. No network or inference service is needed.

~~~sh
python -B prepare.py
python -B unpack.py
python -B response.py test
python -B response.py authors
python -B isolated.py
~~~

The first command reconstructs and hashes all panels. Compare hashes to panels.json. None of the evaluation scripts here use the measured test responses. In B they read only the four inputs. The second command recovers the exact submitted numerical programs. The third checks affine and nonlinear controls. The fourth recomputes response-authors.json and can take a few minutes. The fifth checks all the first-version R6 feature contrasts, fitted coefficient reconstruction and two development panels. Save copies of the two published numerical JSON outputs before comparing. Compare numerically, allowing small BLAS-dependent rounding error. The shared feature weight is a conditional effect given the other kernel terms. It is not unique among programs representing a quadratic trend.

## Record structure

The room labels R1 to R6 are arbitrary. Each got an initial training table, was asked to work separately with local numerical tools, and received two successive development tables and feedback on the previous program. See exchanges.json for messages and host-side receipt times, notes.json for submitted empirical reports, question explanations and lesson texts keyed by first stage where each distinct version appeared. The room placeholder was substituted at delivery. The submitted procedures are in packet.json keyed by name, with model version numbers 1, 2 and 3. The packet contains evaluation code, not the many exploratory scripts or a verified process trace. The host used experiment.py for development feedback. The aggregate participant reports have not all been reproduced.

The order is important. The original split and goals were recorded before the first session. A digest in the earlier record unknown-scale-verification was published before any development feedback. The later teaching comparison was planned locally during stage 1 before reading the submissions. Its randomization is supplied for provenance. No recipient has been evaluated here. The diagnostic response-plan.zh.md was written after examining the authors' submissions and before computing the response table. The isolated feature analysis was motivated by that table. None of these local times independently attests to data blindness. The separate magnetometer-lock.json stores only an earlier local manifest for another prospective experiment. It has no role in the calculations here.

The frequency grid in the assignment was rounded to nine decimal places after division by 1400. For group probes, the log coordinate is centered and scaled using the population standard deviation. In response-authors.json each pair is main then participant's alternative. A repeat_blocks array has 24 by 2 by 14 entries in order of shift 0 to 5, signed size −1, −0.5, 0.5, 1, program and group. The 28 bend_blocks entries follow target group then size 0.12 and 0.30. In isolated.json direct_means are the average **whole output** sensitivities before and after removing the term. The individual full and deleted mean fields refer only to the first cosine mode. All other modes cancel in the contrast. Initial and refit probe groups differ in size. Development error pairs always use the initial version fitted to 43 rows, first with, then without, the one term.
