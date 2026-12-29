# Extra non-model control

The initial plan set a four-state control before the agents answered. The agents
often submitted eight-state tables and described random backtracking or simulated
annealing. After seeing the first results, add one fixed, non-model control at
the same maximum number of states, using the latter familiar method. This is
deliberately informed by the lessons and does not estimate untreated performance.
Fix it before inspecting its own outcomes. Count search steps, not purportedly
matched model compute. No solutions or particular task labels are used to steer it.

For each of 32 worlds use 8 fixed independent search seeds. Start with the
greedy two-table result of the full four-state run as an available fallback.
In each run search eight-state tables in alternating directions, with 4096
single-entry or transposition proposals per restart. Use prefixes of 2, 16,
128 and 1024 restarts. Use only the common old partition to draw a fixed
uniform sample of 256 of its ordered pairs per run. Favor a low number of rule
disagreements, many images and high sample coverage. Only accept valid final
certificates for exact scoring. Recheck validity on every start. To choose
two, keep a diverse shortlist by sampled coverage, compare candidates by
exact full coverage and greedily add one complementary table. At each
budget compare against the last retained pair to avoid losing a previous
improvement. No oracle room information enters optimization. Score all
runs, not just the best of eight. Archive machine tables, prefix results and
counts for independent checking. This is not a search for a mathematical
optimum or a general algorithmic claim.

Compare mean per-world gain across seeds to the model's direct and extended
answers, using separate teacher and student sheets. The model does not see
these outputs. A similar aggregate score or a better score with the search
procedure keeps the simple search explanation open. It does not show that
the model used the same implementation, only that this metric can also be
achieved in such a way. Do not pool seeds and arms as independent discoveries.
