# Locked secondary test of the length-four proxy

This is a local follow-up written after the model study and after comparing
all lengths one through eight on its 40 selected items. At length four a
simple rule chose 40/40 correctly. The total of 90 eligible worlds in 768
was known. I have not scored the last 50 with the proxy. They were not
permuted or sent to agents. This is not an external preregistration.

Freeze the following selector. Ignore the parent partition, moves and all
single-table coverage values. Evaluate all 81 strings of length four with the
anchor and each option. Count ordered pairs with identical labels under both
tables, using the action vector from all starting states. Pick the smaller
count, assigning half credit on ties. A single wrong choice refutes universal
correctness. Treat expected accuracy at least 95% as strong predictive
performance within this screen only.

First check the other 50 qualifying triples from the same 768-world batch.
Also take exactly 768 previously unused draws from a separate seed 15862043,
excluding exact rule repeats of the original history and the entire previous
batch. Reuse candidate ordering, class selection and the 0.03 threshold
unchanged. Take all eligible worlds in the new batch. Do not adjust any
threshold, use a different string length, or stop depending on performance.
Report the numbers of correct, wrong, and tied decisions, as well as the
actual loss in eight-letter coverage relative to the better option. Keep a
counterexample if present and independently check the counts. If a difference
in table direction or state naming might supply another cue, recall that both
options share a direction and state relabeling preserves equality patterns.
No claim that a solver actually used this procedure is warranted.
