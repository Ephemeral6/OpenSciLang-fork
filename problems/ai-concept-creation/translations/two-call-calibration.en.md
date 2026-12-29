# Do 6 examples identify the order of two lookups? 48 of 16,384 random tasks remain ambiguous

## Method

[frontier-llm-blind-replication](frontier-llm-blind-replication.md) proposes comparing free inference, hints, teaching components and directly teaching composition. One alternative explanation needs attention first. If two wirings fit the examples, revealing the wiring supplies information missing from the observations. I tested whether examples uniquely specify a wiring and how well a simple enumerator can do without learning. This record reports generator calibration and commits to the next test materials.

**Task.** Look up a symbol given a row and column from 7 symbols. Generate 3 tables, each row an independently shuffled copy of the 7 symbols. A device consumes each of 3 inputs $x,y,z$ once and calls 2 distinct tables. The inner output can feed either the outer row or column. For example, $P(Q(x,y),z)$ and $P(x,Q(y,z))$ are distinct wirings. There are $3\times2\times2\times6=72$ choices. For each device draw one uniformly as ground truth. Draw 18 inputs without replacement from the 210 ordered triples with distinct symbols within a triple. Use the first 6 for demonstrations and the remaining 12 for tests. Solvers can know this general form and all tables. No uniquely named new concept was specified.

**Calibration.** I generated 16,384 devices with development seed 431775, without screening for ambiguity or performance. Enumerate in a fixed order. After each new demonstration retain only wirings consistent with all answers so far. At each step use the first remaining wiring to predict every held-out input. Uniqueness means that exactly 1 of the 72 syntactic forms remains. Any error on a held-out input after uniqueness would contradict the check or the implementation. Conversely, perfect predictions can coexist with multiple compatible wirings. I recorded the number remaining at each step. The 12 predictions for a device do not count as independent devices.

**Controls.** I used two implementations. One evaluated nested lookups directly. The second independently rebuilt the draw order, interpreted prefix expressions using a stack and filtered candidates using a bitset. With P returning its row name and Q its column name, the two examples above give 4 and 2 respectively on $(2,4,5)$. With all 3 tables constant at 0, all 72 wirings agree on all 210 inputs. This constant control intentionally violates the random generator's row-permutation restriction.

## Evidence

| Demonstrations | Unique devices | Fraction unique | First-match correct out of 196,608 | Accuracy |
|---:|---:|---:|---:|---:|
| 1 | 3 | 0.000183 | 45,769 | 0.232793 |
| 2 | 3,608 | 0.220215 | 114,826 | 0.584035 |
| 3 | 12,764 | 0.779053 | 177,791 | 0.904292 |
| 4 | 15,626 | 0.953735 | 192,930 | 0.981293 |
| 5 | 16,210 | 0.989380 | 195,721 | 0.995488 |
| 6 | 16,336 | 0.997070 | 196,319 | 0.998530 |

After 6 examples the remaining 48 ambiguous devices had 2 compatible wirings each. The best wrong wiring matched 2, 3, 4, 5 or 6 demonstrations on 572, 9,683, 5,376, 705 and 48 devices respectively. Maintaining a candidate set would require 1,463,741 candidate-demonstration checks in total, 77 to 114 per device, averaging 89.34. Without elimination the count would be 7,077,888. These are counts required by the algorithm. To audit all false hints the scripts actually computed all 6 outcomes for each candidate as well. Counts exclude generating tables and predicting held-out answers.

The two implementations agree on every candidate-count histogram, correct totals, ambiguity, false-wiring agreement and comparison budgets. The second also passed both controls. Code and values were generated here. With Python 3.12.3 I ran `python make_tasks.py development` to produce the summary in `dev.json` and `python independent.py` to check it. These steps use only the standard library.

**Commitment before the next round.** In a fresh stream I took the first 10 uniquely identifiable tasks, skipping 1 ambiguous case. Symbol and table names are reassigned in each task from disjoint sets. `design.md` fixes 5 conditions, 3 turns, scoring and stopping. Each task is assigned to 1 fresh session per condition receiving no additional method, generic advice, worked single lookups, correct wiring or a wrong wiring matching the most demonstrations. First answer 12 single calls. With tools still forbidden, answer 6 new single calls and 12 composed questions. Finally allow 1 calculator call for a retest. The component arm must reach at least 95% on both single-call tests. The primary contrast is composed accuracy for correct wiring minus no method before calculator access. The preselected requirements are a mean difference above 0.15 and a one-sided sign-flip tail at most 0.05 after subtracting 0.15 from each paired difference. This tests a fixed-shift boundary and does not give a confidence guarantee for a population mean effect exceeding that value. See the attached qualifications.

I ran `python make_tasks.py new` and `python make_tasks.py check` to create and rebuild 195,585 bytes of canonical JSON. Its SHA-256 is `986a0dea2c9e07b2d354a52d133a9331d5a307363c4b8e061682ef64a9a955ee`. `commitment.json` records the digest, length and proxy token counts for the user messages by turn. With tiktoken 0.10.0 `o200k_base`, full second user messages were exactly matched in length within each task, ranging from 653 to 688 proxy tokens across tasks. The other turns have identical text within each task. Creating new tasks also requires the tokenizer data. Development seed 4510 was used only to check lengths. No live task has yet been sent to a participant. Task plaintext, seeds and assignments are withheld until the subsequent results.

## Uncertainties

- This checks identifiability for known targets. Even 6 demonstrations can be ambiguous. Screening for uniqueness changes the task distribution. Enlarging the program class, allowing table reuse or introducing irrelevant operations could destroy uniqueness.
- Even high composition accuracy could be achieved by running a familiar enumeration. Success only after instruction could reflect saved search. Fresh instances cannot exclude prior knowledge.
- The commitment only allows checking for later changes to the disclosed material. It cannot prove complete isolation. The proxy does not establish deployed tokenization or internal reasoning usage. No model scores have been obtained here. Cross-model or cross-lab replication and a multiclass sequential test remain undone.

## Open problems

After the sealed material is revealed, separately score single calls, wiring recovery and execution of the proposed wiring. If the gap shrinks with one calculation, a further test needs to separate the retest effect from added calculator access.
