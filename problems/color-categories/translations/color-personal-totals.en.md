---
statement: Preserving every person's and every chip's counts for each term, a construction across 79 languages removes at least 80% of the excess over independent edge minima.
method_name: Does the reassignment remove at least 80% of the excess?
method_description: Cross multiply integers to avoid rounding. Compare five times the reduction to four times the original excess.
---

# Keeping each person's total usage of each term fixed still allows 80.10% of excess changes to be removed

## Method

[The previous study](../entries/color-grid-coupling.md) fixed only chip frequencies, allowing synthetic respondents to use previously unused terms. Here I start from the recorded chart and **also preserve each person's exact count of each code**. I first asked whether half of the pooled excess over the edge minimum could be removed. A feasible construction suffices. Search failure cannot disprove existence. I checked the higher 80% threshold after seeing results. Any change to a person's or chip's frequency of any term invalidates the construction.

**Same responses.** I used the [World Color Survey](https://linguistics.berkeley.edu/wcs/data.html) by Richard Cook, Paul Kay and Terry Regier, [version 20110316](https://linguistics.berkeley.edu/wcs/data/20041016/WCS-Data-20110316.zip). Citation is requested. I could not confirm a general redistribution license. I publish only language aggregates and algorithms, withholding speaker IDs, responses and rearranged charts. I kept the [color-switch-counts](../entries/color-switch-counts.md) code filter and previous complete-case rules. These data were previously inspected. This is exploratory.

- `term.txt` includes 863,280 entries, 2,616 people and 110 languages. Using `chip.txt` I removed 26,160 achromatic items. Using `dict.txt` I excluded placeholders, unmapped codes and multiple transcriptions, leaving 793,108. There was one row per person and chip without duplicates or missing rows. I did not merge distinct codes. Requiring valid answers on all 320 chips and at least 10 such people per language gave 79 languages, 1,597 people and 511,040 responses.
- Rows B through I, hue columns 1 through 40 with wraparound and adjacent rows give 600 edges. Different codes contribute 1 change per person and edge. I first checked the [color-speakers](../entries/color-speakers.md) blue/green examples. Both minima are 0, observed counts 0 and 2. The personal totals differ, preventing this exchange here.
- For each language $B$ sums half the absolute frequency differences over edges, $O$ counts observed changes and $U$ counts feasible changes after rearrangement. The fraction removed is $(O-U)/(O-B)$. Reassign within languages and sum counts before dividing. I also report the unweighted language mean.

**One exchange.** Fix two people and consider swaps only on one color of the checkerboard. Each candidate is a directed arc of capacity 1 from the first person's term to the second's. The first person loses one use of the tail and gains one of the head, with the opposite effect for the second. Balancing incoming and outgoing flow at every term exactly preserves both personal totals. Each chip merely exchanges two responses. Cost increments add because candidates are nonadjacent.

Alternatively fix two chips and select people to swap their responses on them. Personal totals hold automatically and flow conservation preserves chip frequencies. If adjacent, their mutual edge is unchanged. Costs add across people.

Using the [negative cycle criterion for minimum cost circulation](https://courses.csail.mit.edu/6.854/21/Notes/n10-mincostflow.html), start empty and reverse choices along negative cycles with reversed costs until no negative cycle remains. Each integer increment is multiplied by 10,000 and perturbed by an integer from −15 to 15. At most 160 choices per block give perturbation differences of at most 2,400, unable to reverse a difference of 1 change. Block optimality does not imply chart optimality.

## Evidence

**Main result.** $B=230074$, $O=340538$, $U=252055$. Of 110,464 excess changes, 88,483 can be removed, leaving 21,981. The pooled reduction is 80.1012%, the language mean 80.27% and median 81.02%. All 79 languages exceed half and 61 reach three quarters.

| Language | People | $B$ | $O$ | $U$ | Removed |
|---|---:|---:|---:|---:|---:|
| Didinga | 24 | 4,882 | 5,461 | 4,884 | 577/579 |
| Gunu | 16 | 2,202 | 2,632 | 2,390 | 242/430 |
| Mazahua | 19 | 3,142 | 4,543 | 3,744 | 799/1401 |
| Walpiri | 20 | 3,744 | 4,969 | 4,226 | 743/1225 |

**Effect of search choices.** Start at the observed chart sorted by answer sequence. Vary scan order and tie breaking. Each round visits all person pairs on each checkerboard color then randomly pairs chips into 160 pairs for the second exchange. Using only the first, only the second or both for 30 rounds with the same initial seed series gave 260,447, 306,895 and 259,463 changes. Taking the best of 3 combined runs per language gave 258,461, and 5 runs of 160 rounds gave 254,546. The main result takes the best of 10 runs of 500 rounds per language. Seeds are $100i+j$ for language number $i$. Holding the same $j$ across languages for each value from 0 to 9 gives 253,410 to 253,612 changes, removing only 78.69% to 78.87%. Every language still exceeds half for every $j$. The 80% threshold depends on distinguishing language-specific selection from a fixed seed series.

Allowing multiple transcriptions but keeping codes separate gives 85 languages and 1,738 people. Taking the best of 3 runs of 160 rounds removes $(372668-278331)/(372668-250893)$ or about 77.47%.

**Why the remainder may be reducible.** Let $M$ be the true minimum under both sets of totals. The previous lower bound applies. On each edge take surplus left codes as supplies and surplus right codes as demands, each totaling $b$. Route through people of capacity 1 connected only to supply and demand codes they use. Let maximum flow be $F$. Any pairing decomposes unequal-code transfers into $b$ unit paths from supplies to demands plus cycles. Direct transfers use distinct people so at most $F$ paths can be direct. The others require at least 2 steps, forcing at least $b-F$ extra changes.

Also a term can be used on both chips by at most the number of people using it at least 2 times overall. Sum lost agreements across terms and take the larger of these two bounds. Across 276 edges this forces 286 extra changes. Taking the larger bound per language against the previous study raises Mazahua from 17 to 19 and Walpiri from 19 to 62. In total $232485\le M\le252055$. The maximum removable fraction is bounded between 80.10% and 97.82%.

**Reproduction.** Use the original archive in the attachment directory with Python 3.12.3 and G++ 16.1.0.

```sh
g++ -std=c++17 -O3 -Wall -Wextra balance.cpp -o quota.exe
python -B -X utf8 controls.py quota.exe
python -B -X utf8 verify.py WCS-Data-20110316.zip quota.exe .
python -B -X utf8 collect.py .
python -B -X utf8 support.py WCS-Data-20110316.zip support.csv
```

- `balance.cpp` implements both exchanges. `quota.py` calls the earlier `grid.py` to read the data and checks rows and columns. `trials.csv` lists 1,580 main runs. Modes 1, 2 and 3 mean person pairs, chip pairs and both. `summary.csv` and `sensitivity.csv` report language results. `collect.py` summarizes and `support.py` recalculates the new lower bound.
- `controls.py` checks 1,031 small circulation problems by subset enumeration and checks edge bounds on 729 small charts. The two-person checkerboard drops from 1,200 changes to 32 with both sets of totals intact. Assigning each person one term violates personal totals. `verify.py` uses the earlier `audit.py` to reread the archive and regenerate 164 charts, checking 3,335 rows and 52,480 columns in original codes. Samples overlap so rows do not count distinct people.
- `claim.json` tests only whether supplied counts reach 80%. At repository root `python tools/hub.py replay color-personal-totals --strict --auto-mutate` detected 7/7 variants.

## Uncertainties

Personal totals still allow a term to move into a completely different color region. Removable changes cannot be interpreted as random errors, unreliable responses or visual differences. Global optimality is unproved. The separate checking program has the same author. External verification is pending.

## Open problems

If each person may use a term only on its original chips or their neighbors, can half of the excess still be removed?
