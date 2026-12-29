# Two sessions independently chose the same seven excursions. Were they measuring the same thing?

## Method

When there is no name yet for the next insight, how can we tell whether independent question setters reached the same step? The [previous 12 measurements](collective-answer-loss.md) used only each satellite's block means of the north component and total squared magnitude. I provided all 12 as tools to 6 fresh GPT-6 sessions (Codex inherited model, `high`, no prior conversation), explicitly asking them to go beyond these measurements. The host knew about [alignment and increment covariance](unasked-covariance.md) but withheld them initially. The [previous study](lessons-before-forecast.md) stored the initial manifest for this experiment. The [earlier timing correction](collective-answer-timing.md) leaves these measurements unchanged.

**Task and information.** X1 through X6 each saw only the first 7200 minutes of six-component NOAA/NWS SWPC magnetic-field readings from two satellites, the original 12 measurements and the same prompt. Each defined a scalar on a 15-minute block, submitted two forecasters and wrote a program to change the new reading while retaining the old ones. They knew additional unfamiliar constraints would follow. The measurement, principle and form of counterexample were open. Local Python, numerical tools and repeated simulations were allowed. Access to one another, networking and delegation were prohibited. The first round allowed about 25 minutes with early submission. The table gives time to host receipt including polling. All submitted on time without replacement. Only after reading the programs and reports did I select these two cases, derive the shared formula and conduct the separation checks. The later prespecified comparisons remain in place.

Windows start every quarter hour from 2026-12-22 16:00 UTC. Only blocks valid throughout at both satellites count. Invalid history is carried forward separately per satellite with quality flags retained. There were 465 initial blocks. The first programs were locked before feedback on another 720 minutes including 47 blocks. The table reports mean absolute errors on those 47 blocks divided by each initial population standard deviation. Lower is better. At start $i$, programs use the prefix through $i-6$ for minutes $i$ through $i+14$. The alternative is the author's own competitor, recent applies the measurement directly to the last 15 visible rows. Rows concern different questions.

| Author | Measurement | Seconds | Main | Alternative | Recent |
|---|---|---:|---:|---:|---:|
| X1 | Change in direction increments | 1367 | 0.22534 | 0.23306 | 0.25994 |
| X2 | Log scale of joint increment covariance | 1239 | 0.25415 | 0.25683 | 0.26095 |
| X3 | Harmonic mean of angular steps | 1395 | 0.24284 | 0.23762 | 0.26947 |
| X4 | Shared directional bending | 1154 | 0.07964 | 0.08088 | 0.09818 |
| X5 | Motion lost at coarser sampling | 1379 | 0.32632 | 0.34415 | 0.36088 |
| X6 | Sustained difference in projected tilt | 1406 | 0.02594 | 0.02608 | 0.03561 |

## Evidence

**Which questions can the same example distinguish?** In their first reports both authors set both satellites' components to $(R\cos\theta,H,R\sin\theta)$ in nT. Of 15 rows numbered from 0, all even rows have zero angle. The odd rows use the signs below. X1 chose $(R,H)=(30,80)$ and an angle magnitude of 0.02 radians. X5 chose $(20,100)$ and 0.01 radians. I applied all the questions to both pairs of paths.

| Parameters | Odd-row signs | X1 | X4 | X5 |
|---|---|---:|---:|---:|
| X1 | `+-+-+-+` | 1.42862 | 3.81368 | 4.33897 |
| X1 | `++++---` | 2.44208 | 6.48757 | 4.87248 |
| X5 | `+-+-+-+` | 0.75295 | 1.06053 | 3.09650 |
| X5 | `++++---` | 1.29063 | 1.81105 | 3.61647 |

Each pair has 4 excursions and returns on the positive side and 3 on the negative side. The multisets of points and directed adjacent pairs agree exactly. For the original 12 measurements, the additional $J,V$, and X2, X3 and X6, numerical differences within each pair are below $10^{-10}$. The same example separates the other 3 new readings.

**A provable local relation.** Divide the three-component vector by its magnitude each minute. Multiply two consecutive direction increments by 1000 to obtain $p,q$ of lengths $a,b$. Set $c=\|p-q\|$ and $L=a+b-\|p+q\|$. Expanding squares gives

$$c^2=(a-b)^2+L(2(a+b)-L).$$

Since $0\le L\le a+b$, given both step lengths, $c$ and $L$ determine each other. X1 averages $\log(1+c^2)/2$ over 13 positions and both satellites. X4 averages the smaller $c/2$ across satellites at each position. X5 averages $L$ over positions within each satellite and then averages $\log(1+10\bar L)$ over the satellites. I inferred this link from the submissions without specifying it in advance.

**This substitution fails for whole blocks.** Using X5's background, let one satellite deviate at row 4 and return. Set the angle to $2\arcsin(v\sqrt{10400}/40000)$, making both step lengths $v$. The reference takes $v=3$ simultaneously at both satellites. Where there are two excursions per satellite they occur at rows 4 and 10. The final case moves just the second satellite's single excursion to row 10.

| Construction | X1 | X4 | X5 |
|---|---:|---:|---:|
| Once | 0.316003 | 0.461538 | 1.725510 |
| Twice at 1.5 | 0.358453 | 0.461538 | 1.725510 |
| Twice at about 1.3245394 | 0.316003 | 0.407551 | 1.624426 |
| Offset satellites | 0.316003 | 0 | 1.725510 |

One excursion contributes a sum of $2v$ to $L$ and a pre-averaging sum of $g(v)=\log(1+v^2)+\log(1+4v^2)/2$ to X1. Halving the step and doing it twice preserves X5. Solving the monotone equation $2g(v)=g(3)$ preserves X1. The offset makes X4 zero while preserving both. Equalities were checked before rounding to within $10^{-10}$. This construction fixes the original 12 readings and $J,V$. Other new measurements are free to change.

**Observations and new conditions.** X1 and X5 correlate at 0.97005 on 465 blocks. After standardizing columns, the numbers of singular values exceeding $10^{-8}$ for the original 12 columns, with $J,V$ added, and then with these 6 new readings added are 4, 6 and 12 respectively. Each column adds linear distinguishability despite the shared components. My separate computations of the 6 new quantities agreed with the submitted functions to a maximum absolute difference below $10^{-12}$. On 190 blocks from the last 2 initial days, X4 exceeded the exact expectation under re-pairing the 13 bending magnitudes of the satellites by a mean within-block fraction of only 0.972%. X2 exchanged the second satellite between days on 94 phase pairs valid on both days. The geometric mean regularized joint volume was 10.22% lower in the original pairs. The former concerns bending magnitudes and the latter linear relations among three-axis increments. Neither settles synchrony in general.

**A part of the program remained untested.** The maximum allowed component change is 5 nT with root mean square at most 3 nT. Each old reading can change by at most $10^{-7}$ of its initial standard deviation and the new one must move by at least 0.1 of its own. Each attempt permits at most 5000 calls to the old vector. All 6 initial programs include a path estimating local rates of change of old quantities and solving linear equations. For each I returned the original input immediately before that path, retaining the preceding direct constructions and checks. Across 6 authors, each with 465 plus 47 blocks, all 3072 attempts passed in both versions, with identical returned arrays element by element. The old task cannot test transfer of this fallback. Authors received only the first 8 new construction checks and forecast summaries for the 47 blocks. The remaining checks were not fed back.

## Uncertainties

The evidence shows that two authors independently submitted a common construction under the same task, with related local operations and inequivalent block readings. Separate starts do not imply different training histories. Familiar geometry, shared model habits, input representation and measurement interfaces remain possible causes. Internal compute, contamination, all self-reports and each proposed mechanism remain unverified. This time budget covers an initial attempt with further revisions to follow. Observations are dependent. The selected measures of directional change may be sensitive to sampling and noise. Artificial trajectories need not be physically realizable. The number of distinguishable columns does not count cognitive levels. Unchanged old scores cannot establish mastery of the fallback.

**Replay.** See the [measurement documentation](https://www.spaceweather.gov/products/goes-magnetometer) and [NOAA/NWS public-domain terms](https://www.weather.gov/disclaimer/). The snapshots come from the earlier archive. This is unofficial research, unsuitable for warnings. Inspect the participant programs before execution.

| Use | Files |
|---|---|
| Replay entry points and initial digests | `guide.md`, `prepare.py`, `initial-lock.json`, `unpack.py` |
| Original reports, exchanges, source and identity checks | `notes.json`, `exchanges.json`, `packet.json`, `reviewed.json` |
| Initial measurement and feedback interface | `base.py`, `expansion.py`, `known0.py`, `assay.py`, `received.json` |
| Linear relations and separate recomputation of six readings | `variety.py`, `variety-1.json`, `audit_x.py`, `readings.zh.md`, `readings.py`, `readings-initial.json` |
| Removed paths and subsequent question substitution plan | `later-lock.json`, `cuts.json`, `later.zh.md`, `later.py` |
| Window checks and summaries | `verify_initial.py`, `initial-windows.csv`, `initial-results.json` |

## Open problems

Round two has begun. This record makes the first programs public before instruction and later blind testing. Only the host logs support the order of first submissions and second prompts. A follow-up added during first drafting will give these 6 programs the questions others invent later through a numerical interface alone. It will compare the full and shortened versions individually. These results are pending. If the first programs can already solve multiple unfamiliar questions, this operation cannot require the later lesson. If an ordinary algorithm can also do it, adaptation to an interface, invention of the question itself and substantive empirical discovery still need to be distinguished.
