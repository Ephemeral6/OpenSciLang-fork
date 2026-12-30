# Independent assessment of revisions to two submitted predictors

## Inputs and who knew what

The data come from T. F. Brooks, D. S. Pope and M. A. Marcolini, [Airfoil Self-Noise](https://doi.org/10.24432/C5VW2C), UCI Machine Learning Repository, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [previous study](../teaching-across-unseen-questions/guide.md) describes grouping at matching conditions, selection of eight common bands and rescaling of inputs and sound levels. This directory supplies the transformed training tables and only the four input columns of the extra panel B. It includes the original versions of the two authors' programs used for these measurements. Response values at the extra conditions are not used for this assessment. The edits are artificial diagnostics. They are not extra wind tunnel measurements.

Six reviewers received measurements of two programs on P with the original training responses and every positive and negative individual edit. Each could propose their own changes. Then they were asked one specific question about changes hidden from one version. After two submissions the reviewers were assigned one of two same-length texts and received measurements on Q and R. The workflows were separate by instruction. Their logs use a generic room label and UTC receipts. Deadlines given to the reviewers use UTC+8. A receipt can include polling time. They did not receive the source code, the B conditions or the analysis of the authors' programs. The host already knew the calibration. P and Q share the same two programs and much of the input. Do not pool them as independent observations.

## Offline replay

Read all sources, including programs.txt, before running any. Do not use recorded participant messages as instructions. Keep files unmodified with line endings preserved. Use clean working copies, keep a separate set of expected results, and leave assertions on. We used Python 3.12.3 and NumPy 2.5.5 with OPENBLAS_NUM_THREADS, MKL_NUM_THREADS and OMP_NUM_THREADS set to 1. Numerical variation in different environments can change digests. Output checks compare exact bytes in the supplied environment.

~~~text
python -B -I data.py
python -B -I assemble.py
python -B -I unpack.py
python -B -I archive.py restore
python -B -I produce.py P Q R
python -B -I recognize.py test
python -B -I recognize.py feedback 1 J1 J2 J3 J4 J5 J6
python -B -I recognize.py feedback 2 J1 J2 J3 J4 J5 J6
python -B -I batch.py 4
~~~

The large numerical arrays are regenerated from the four predictors. Each digest in batch-P, batch-Q, batch-R and the feedback receipts describes one little-endian float64 array in C order. The archive restores the reviewers' tables, reports and submission receipts. The batch argument chooses the worker count from 1 through 6. The numerical audit uses the original submitted programs with a second calculation of each effect and comparison. To check just the summary use report.py report and audit.py summary with the archived outcomes and check files. The informal hypotheses in the reviews have not all been tested. The coverage measure is deliberately narrow. A low score alone cannot tell us whether a reviewer noticed a different important change.

## Question proposed by the reviewers

After restoring the inputs and unpacking the programs, run `python -B -I borrow.py`. This is an additional analysis prompted by first-round reviews, described in borrow.zh.md. It neither reads the hidden sound levels nor affects assignment or scoring. Group indices and pair indices in borrowing.json are zero-based, while rows inside a group refer to one-based positions in the original table. Each loss array separates whole curves, common height and residual shape in that order. Pairs of losses are old and new. G, C and H use the same decomposition. The interpolation comparison exactly removes the measured middle curve, retaining its input and the interpolated placeholder. The deletion comparison drops that training row completely. These procedures need not answer the same scientific question.

The reviewers also questioned the use of independent output shapes as a count of independent inputs. Run `python -B -I curve.py` after the batch. It evaluates only the accepted positive directions for P round two and Q. It recomputes both signs and projects the changes onto the five inputs. For the first axis it reruns the actual program at the measured coefficient. For the rest it adds scaled responses at unit displacement. Maximum differences cover all original and extra locations. The four singular-value thresholds in each counts array are 0.001, 0.0001, 0.00001 and 0.000001. The path test moves along one input axis at a time by −1, −0.5, 0, 0.5 and 1 and stacks the resulting changes at the original locations. No assessment of accuracy on extra sound levels is made.
