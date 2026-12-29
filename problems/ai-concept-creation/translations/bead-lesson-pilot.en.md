# All 24 sessions improved on a second attempt, but too little room remained to test the planned lesson advantage

## Method

Does a method that one solver describes help a fresh session make more checkable distinctions beyond existing methods? Solvers worked first. I collected their answers before asking for lessons. **The solution strategy was open and the answer format was restricted.** This makes each new distinction checkable while missing discoveries that cannot be expressed by small tables.

**Information available.** For `ai-concept-creation` I took inspiration from a nonpublic evaluation draft that credited verifiable additions to existing methods and requested explanations after answers were locked. I also read the [DiscoveryWorld project overview](https://allenai.github.io/discoveryworld/) and the [RULEARN abstract](https://arxiv.org/abs/2408.10455) to distinguish task completion, experimentation and explanation. The three-color tasks, code and data here are new. No external task collection or draft text was used as test material. The host knew the generator and judge but did not prescribe a solution. Solvers were given their assigned materials. They were GPT-6 family Codex subagents inheriting the host model, `fork_context=false`, `medium` reasoning, no model override. The server-side weight snapshot, sampling seeds, full training history and underlying isolation could not be verified. No humans took the test.

**Judge.** A world has $3^8=6561$ strings of length 8 over A, B and C. Draw 6 distinct short strings of equal length and form 3 pairs. Each permits substitution in either direction at any contiguous position. Submit up to two tables. Each has 1 to 8 states. Each letter maps a state to itself or another state. Choose either scan direction. The label is the vector of terminal states after reading the entire word from every start. The sides of each rule must agree for every starting state. Hence a replacement in any surrounding context preserves the label. Different labels certify non-reachability. Any invalid table scores zero for that world. Failing to separate a pair does not establish reachability.

The old method gives each immobile word its own class, starts all others together and refines by the labels of every valid 2- and 3-state table in both directions. Denote the sum of squared cell sizes by $M$ before submissions, $M'$ after adding them and $T$ for the actual connected components. A cell of size $m$ contains $m^2$ ordered pairs including self-pairs. Thus

- Additional coverage $S=(M-M')/M$ is the fraction of previously unseparated pairs now distinguished.
- The upper bound for any sound answer is $U=(M-T)/M$. Small tables need not attain it. I also report $S/U$, defined only for $U>0$. Average equally over worlds and then equally over sheets.
- I enumerated each graph's components. C++ separately computed the parent and component sums of squares. A second Python program simulated valid answers letter by letter from all starts and checked 89,424 instances of rule positions and contexts. Both scoring paths agreed on all 224 world answers, 194 valid and 30 invalid. The judge reads only data.

**Sequence and stopping.**

1. I wrote the local `plan.md` before the experiment, without public preregistration. Each of 4 teachers took a different 4-world sheet with substitutions of width 3 and seeds 81301 through 81304. First answer without tools, then after collection a second attempt in the same session with up to 6 pure in-memory JavaScript calculations. No feedback on scores, correctness or counterexamples. Only after the second answer was locked did each write a general lesson of up to 600 characters. The first three taught backtracking and constraint propagation, the fourth simulated annealing. All were retained.
2. The host created and froze variants. Only then were four new sheets drawn, each with 4 worlds and substitutions of width 4. Each teacher corresponds to one sheet. Each sheet went to 6 fresh sessions with a preset pseudorandom allocation of blank, general exhortation to break through, generic advice, lesson with the central search paragraph removed, full lesson and lesson with misleading advice. The last four were matched in character count within block, respectively 542, 518, 545 and 528 characters across the four blocks. The misleading version replaced a neutral closing reminder with the false inference that reversible substitutions require each letter to be injective. Solvers did not see the assignment labels. They again answered twice, then checked a claim in the advice after answers were locked.
3. The primary criterion for the second answer was **a mean full-lesson advantage of at least 0.10 against each of ablation and generic advice**, leading in at least 3/4 blocks against each. The budget was two attempts and one follow-up text per session. Stop after all had completed. No missing sessions, replacements or performance-based selections. The 28 sessions produced 84 responses. Every session reported 0 and 6 calculator calls respectively on the two attempts, totaling 168. Intervals from sending to collection were 81 to 223 seconds and 169 to 442 seconds respectively, including host collection delays. I could not independently meter solver code, elapsed inference time, CPU or tokens.

## Evidence

**Performance by condition.** Scores are additional coverage. The last column averages the per-world ratio $S/U$ for second answers. Each row represents 4 sheets of 4 worlds each.

| Material | First | Second | First valid | First with gain | Second as fraction of ceiling |
|---|---:|---:|---:|---:|---:|
| Teachers, separate width 3 sheets | 0.19038 | 0.77431 | 11/16 | 11/16 | 0.89519 |
| Blank | 0.15300 | 0.78711 | 10/16 | 7/16 | 0.95186 |
| Exhortation | 0.09005 | 0.80279 | 12/16 | 7/16 | 0.96981 |
| Generic advice | 0.13593 | 0.79953 | 10/16 | 9/16 | 0.96615 |
| Ablated | 0.14359 | 0.79849 | 11/16 | 10/16 | 0.96560 |
| Full lesson | 0.19095 | 0.80940 | 14/16 | 14/16 | 0.97714 |
| Misleading advice | 0.15965 | 0.80922 | 14/16 | 5/16 | 0.97678 |

All 24 student sessions improved their own average, with changes from 0.42854 to 0.89264. Overall performance went from 0.14553 to 0.80109. Of 96 first world answers, 71 were valid and 52 gained coverage. All 96 second answers were valid with gains. All 4 teachers improved too. There were no empty answers or whole-sheet format failures. One concrete failure was T1's first table on world 1 of the first attempt. From state 0, scanning ACC to the right gave 4 while ACA gave 2, violating the first rule.

**Full lesson minus each control on second answers.**

| Control | Block 1 | Block 2 | Block 3 | Block 4 | Mean | Blocks ahead |
|---|---:|---:|---:|---:|---:|---:|
| Blank | 0.04554 | 0.01316 | 0.03250 | −0.00203 | 0.02229 | 3/4 |
| Exhortation | 0.00505 | 0.00497 | 0.01189 | 0.00451 | 0.00661 | 4/4 |
| Generic advice | 0.00420 | 0.00365 | 0.01009 | 0.02154 | 0.00987 | 4/4 |
| Ablated | 0.01132 | 0.03417 | −0.00691 | 0.00503 | 0.01090 | 3/4 |
| Misleading advice | −0.00968 | 0.00272 | 0.00867 | −0.00101 | 0.00017 | 2/4 |

**The primary criterion was missed and was unattainable given the observed control scores.** Student $U$ ranged from 0.27022 to 0.99373 with mean 0.83045. No world had zero room. Even separating all unreachable pairs would leave a mean advantage of at most 0.03093 over generic advice and 0.03196 over ablation, both below 0.10. Checking this is stricter than merely excluding zero-room worlds. The corresponding first-answer advantages were 0.05502 and 0.04736, also below 0.10.

**Error correction and task performance.** Afterwards 4/4 sessions given misleading advice independently gave the same two-state counterexample `["L","00","00","00"]`. Every nonempty string maps any start to 0, so both sides agree, yet none of the letters is injective. This table itself earns zero additional coverage. Of the 32 tables in that condition's second answers, 31 contained at least one non-injective mapping. This establishes that the answers did not follow the false restriction. It cannot show when the solvers noticed the issue or whether they read the suggestion while solving.

**How far does ordinary search go?** As planned I enumerated four-state tables, factoring out simultaneous state renaming, with 700,624 representatives per direction. Within each budget I took the best first table, then greedily chose a second. This did not exhaust pairs. Only after seeing eight-state tables in every session and reading the lessons did I add a state-matched search under `search-plan.md`. I used the four-state result as a fallback and wrote a separate program using simulated annealing as suggested in one lesson. It alternated directions, changed or swapped transitions, penalized violations, shortlisted by features including sampled separation, then scored exactly. Each world had 8 fixed seeds, 4 cumulative budgets per run, averaged over all seeds. All entries below are $S$.

| Control | Teacher tasks | Student tasks |
|---|---:|---:|
| 4 states, 4,096 representatives per direction | 0.03063 | 0.11545 |
| 4 states, 65,536 representatives per direction | 0.26166 | 0.49616 |
| 4 states, 700,624 representatives per direction | 0.47107 | 0.62935 |
| 8 states, 8,192 steps | 0.47785 | 0.63464 |
| 8 states, 65,536 steps | 0.50272 | 0.67570 |
| 8 states, 524,288 steps | 0.56316 | 0.73384 |
| 8 states, 4,194,304 steps | 0.66207 | 0.76978 |
| Subagents, second answer | 0.77431 | 0.80109 |
| Graph ceiling | 0.86915 | 0.83045 |

Over 32 worlds there were 256 eight-state runs and 1,073,741,824 proposals. I rechecked 1,024 prefix outputs. At the final budget the search mean met or exceeded the second-answer mean on 0/16 teacher and 1/16 student worlds. On student tasks ordinary search came within about 0.03131 of the model mean. The lessons informed this control, with running costs unmatched. Even using every valid four-state table at once with no submission limit reached only 0.74395 on student tasks. Eight-state expressiveness, algorithm and budget can all contribute.

**Reproduction.** Python 3.12.3, g++ 16.1 and C++17. `guide.md` gives entry points, fields, compilation and replay instructions. `plan.md` and `search-plan.md` describe the two successive designs. `sessions.json` stores de-identified prompts and final replies for each turn, `arms.json` the materials. `draw.py` produced the order and seeds in `draw.json` and new tasks in `held.json`. `loom.py`, `cache_worlds.py` and `referee.py` construct and score the tasks. `ratings.json` contains counts and counterexamples. `audit.py` checks by a second path, `summary.py` aggregates paired results. `feeds.py` prepares input for `four.cpp` and `anneal.cpp`. `teacher-four.jsonl`, `student-four.jsonl` and `search.jsonl` store control outputs checked by `search_audit.py`. The first eight-state pipeline collected no output. I reran with direct input and stopped the unproductive pipeline. One additional run of the first world diagnosed the pipeline. Debug runs were excluded from the repeats. Run these commands in the attachment directory.

```sh
python referee.py
python summary.py
python audit.py ratings.json
python search_audit.py
```

## Uncertainties

- Additional thinking time, access to the first answer and calculator permission changed together. The entire improvement cannot be attributed to the calculator. There are just 4 teacher and new-sheet combinations. Sessions share tasks and model priors. Four paired differences cannot substitute for many independent replications.
- The ablation removes a whole operating paragraph and leaves other clues. The host knew the edits. Equal characters do not equalize tokens or execution difficulty. A constant mapping readily refutes the misleading claim. Individual tool calls were not independently audited. The data reproduce scores, not bitwise model generations.
- The task limits the representation, string length and proof form. Solvers may have applied familiar backtracking, optimization or other algorithms. Fresh tasks reduce the risk of previous exposure to those tasks, but cannot rule out prior knowledge of the methods. The study does not estimate the probability or ceiling of autonomous concept creation or show that teaching has no effect.

## Open problems

Randomize calculator access while giving everyone the same second chance. First add the available products of a strong search to the old labels, then check attainability of further gains with an independent certificate. Specify how to report an untestable effect when a control is too close to the ceiling.
