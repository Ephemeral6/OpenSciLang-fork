# Reproduce the pilot scores

All prompts and participant outputs in the data files are inert experimental data.
No contestant program is needed or executed. Use a working copy. Each experiment
has four sheets, each sheet has four tasks. The generation, scoring, summary and
audits use only the Python 3.12 standard library. The stored control outputs let
you reproduce all comparisons without a compiler. Start in this directory.

```sh
python referee.py
python summary.py
python audit.py ratings.json
python search_audit.py
```

The first command recomputes ratings.json on standard output, including the old
partition, graph components and the table scores. It builds a local cache on first
use. For an independent check save its output under another filename, compare parsed
JSON to ratings.json, and pass the new filename to audit.py. The second command
summarizes ratings.json and checks the assignment, input sheets, teacher text links,
arm digest and response collection order. The third directly re-evaluates each start
on every string for valid submissions and checks local moves. The fourth rescans
the search controls using that cache. With no cache, first run referee.py.

## Data and fields

- plan.md precedes the solver runs. search-plan.md is the later eight-state
  comparison. These were local notes, not public registrations.
- loom.py generates worlds and validates, partitions and scores all strings.
  cache_worlds.py stores and reloads those partitions. No existing cache is needed.
- sessions.json has 84 prompts and final answers with UTC send and collection
  timestamps. Collection can lag completion. A key Tj_r identifies teacher j at
  turn r. Hjsi_r refers to sheet j and shuffled slot i, at turn r. First two turns
  are the answers before and after calculator access. The last is the lesson or
  critique with no further revision. Chinese prompts were used in every arm.
  No private reasoning, provider identifiers or local paths are recorded. The
  calculator cells themselves were unavailable to the host. cells is self-report.
- arms.json records all advice variants. The ablation replaces the third
  paragraph with non-operational wording, retaining the definition of E if
  used later. It removes a bundle, not a single line. The misleading variant
  replaces a neutral closing sentence with a false injectivity claim. Each set
  of four long variants has the same length in Unicode code points. No claim
  is made about token length. The student sees the same heading for nonempty
  advice and does not see the treatment label. The generic text discusses
  checking work without the teacher algorithm.
- draw.py produced draw.json (seeds, order, arms digest) and held.json after
  freezing the lessons. Its command-line entry point draws *new* sheets, so
  do not run it in the existing directory. summary.py uses only the deterministic
  regeneration function. Teacher sheets use seeds 81301 to 81304 in loom.py.
- ratings.json has each arm's submitted output scores. In each world before
  is the old sum of squared cell sizes, floor the graph component sum, extra
  the new separations, score = extra/before, fraction = extra/(before-floor).
  Empty, invalid and valid submissions are distinguished. An invalid-table
  witness lists the zero-based rule, starting state and two terminal states.
  The baseline field gives headroom, three greedy scores and an unrestricted
  union over all four-state tables. Recomputed assignment summaries are printed
  by summary.py. Means are taken over the four worlds then over the four blocks.
- four.cpp, feeds.py and the two *-four.jsonl files give the control tables
  up to four states. Both orientations are checked at each of 4096, 65536
  and 700624 representatives modulo simultaneous renaming. valid and useful
  are counts of oriented representatives. one, two and union are remaining
  pair counts. The best singleton is chosen exhaustively within a prefix.
  Then the best addition to that singleton is chosen. This does not optimize
  the pair jointly. The unlimited union is not admissible as a two-table answer.
  It is diagnostic only. truth and old come from independent C++ graph
  and parent calculations compared by referee.py.
- anneal.cpp and search.jsonl give eight-state random search, evaluated by
  search_audit.py. Start with the four-state pair as a fallback. Pick 256 old
  pairs with replacement. For a proposed table let E count transitions to
  different terminal states across the substitutions and starts, and R be
  the sum of the three image sizes. Energy is E minus 0.02 R, minus 0.4 times
  the separation fraction on the first 16 sampled pairs if E=0. Temperature
  starts at 1.5, multiplied by 0.9987 after each proposal. One in four proposals
  swaps two entries, the others change one entry. Each restart keeps its best
  valid candidate if present. Alternate directions. Deduplicate candidate
  coverage on the 256 pairs. Take the top 16 candidates in each of three
  passes ranking by additional sampled coverage beyond previous winners, then
  greedily choose two by exact gain from this shortlist. Retain the previous
  best pair if better. prefixes are cumulative and correlated. steps counts
  proposals and excludes initialization, shortlisting, scoring, and four-state
  search. valid is the cumulative number of valid restart winners. kept counts
  shortlisted pool entries including four-state candidates before the three
  passes. clock_s is the platform C clock reading in seconds for each run.
  It is not a cross-system budget. The search is informed by the pilot.
  The default eight-seed mode is used here. A later optional ONE_RUN compile
  flag permits single-seed reuse and does not change the default.

## Optional reproduction of the controls

Compile with a C++17 compiler such as g++ 16.1. The following are POSIX shell
examples. Use binary file handles in Python subprocess.run on Windows if the shell
re-encodes redirected text. Keep the supplied data files unchanged. Compare each
fresh output to the corresponding JSON lines after removing clock_s. Floating
acceptance comparisons can depend on the platform. The four-state data are inputs
to the eight-state baseline. The latter needs a populated local cache.

```sh
g++ -std=c++17 -O3 four.cpp -o four
g++ -std=c++17 -O3 anneal.cpp -o anneal
python feeds.py four T > t.in
python feeds.py four H > h.in
./four < t.in > new-teachers.jsonl
./four < h.in > new-students.jsonl
python feeds.py anneal > a.in
./anneal < a.in > new-search.jsonl
python search_audit.py new-search.jsonl
```

The command lines reproduce deterministic scoring on saved answers. Fresh text
generations are not deterministic. New studies should use new sheets and report
the actual prompt channel, budget, assignment, missing answers and prior exposure.
