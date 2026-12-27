---
statement: The same m respondents each give one answer at each of four chips on a cycle. Given only the four histograms and no other restrictions, the minimum total number of changes is max(s,2*n,3*m-z), with s, n and z defined in the text.
method_name: Minimum number of name changes on a four-chip cycle
method_description: Take the maximum of the separate-edge bound, the nonconstant-row bound and the four oriented bounds. Each edge has equal weight.
---

# The four separate minima for name changes around a square of color chips can be incompatible

## Method

Two people name four chips. In clockwise order, the pairs of names at the four chips are `AB AC AD BD`. Each edge shares exactly one term, so its minimum is one change. To get just one change on every edge, the A on all of the first three chips must belong to one person. That person cannot match either neighbor at the fourth chip. To provide one match on each of those edges, the other person would have to name the fourth chip both B and D. The true minimum is **5 changes**, attained by the two rows `ACDD` and `BAAB`.

This addresses the compatibility question at the start of the mathematical appendix to `color-switch-counts`. A change means that the same respondent used different codes on neighboring chips, including the last chip back to the first. This order describes the grid, independently of presentation order. Keep only the histogram at each chip and freely permute each column, requiring one joint assignment for all edges. A cheaper assignment or margins for which the formula cannot be attained would refute the result. I first checked the two one-blue, one-green cases from `color-speakers`, then derived the cycle bound, constructed assignments and searched exhaustively for counterexamples.

**Survey test.** I reused Richard Cook, Paul Kay and Terry Regier's [World Color Survey Data Archives](https://linguistics.berkeley.edu/wcs/data.html), `WCS-Data-20110316.zip`. The archive requests attribution. I could not confirm a blanket redistribution license and report only aggregates. I had seen these responses in the previous study. This is a new descriptive analysis. Before computing square outcomes I recorded the filters and decision rule locally. If mandatory extra changes account for less than 5% of the observed excess over the separate-edge minimum, I discard the conjecture that closing each square alone accounts for at least 5%.

- In `chip.txt` take consecutive rows B through I and neighboring columns 1 through 40, including 40 to 1. That gives 280 squares per language. Traverse top left, top right, bottom right and bottom left. A square denotes grid positions without assuming equal perceptual distances.
- `term.txt` contains 863,280 rows from 2,616 respondents across 110 languages. I checked codes against `dict.txt` and excluded column 0, placeholders, unmapped codes and codes with multiple transcriptions, retaining 793,108 records. I kept distinct codes separate. Repeated respondent-chip keys would be dropped entirely. None occurred. Each square uses the same respondents on all four corners, with at least 10 valid on all four. Cohorts may differ across squares. Respondents need not complete the entire survey.
- In each square I calculated the sum $s$ of individual edge minima, the joint minimum $M$, the observed count $O$ and the closure cost $g=M-s$. I report totals and rates averaged equally over squares within each language and then equally over languages. Squares share edges and respondents, so they are dependent observations.

## Evidence

### Exact formula for four chips

The four columns have $m$ responses each on a common vocabulary. For term $x$, read its counts clockwise from vertex $i$ as $(a,b,c,d)$ and put $f_x=\min(a,b,c,d)$ and $n=m-\sum_x f_x$. Vertex indices are modulo 4. Each edge minimum is half the sum of absolute differences in its two count vectors, the previous study's total variation times $m$. Define

$$
z_i=\sum_x\big[\min(a,b,d)+\min(b+d,c+f_x)\big],\qquad z=\min_i z_i.
$$

**The minimum total number of changes is**

$$
M=\max(s,2n,3m-z).
$$

**Lower bound.** At most $m-n$ rows can be constant. Every nonconstant row has at least two changes. For the last bound, view one row as four 0/1 indicator histograms. A constant row contributes 3 to $z_i$. Rows with at least three changes need only contribute a nonnegative amount. If there are exactly two changes and the third position matches either neighbor, the second minimum contributes 1. If it matches neither, both changes are used up, so positions one, two and four agree and the first minimum contributes 1. Summing minima over rows gives at most the minimum after pooling. Hence the cost is at least $3m-z_i$.

**Attainment.**

1. Remove $f_x$ constant rows of each term. Each remaining term is now absent from at least one column. Call the residual counts $h_i(x)$ and let $e_i(x)=\min(h_i(x),h_{i+1}(x))$, $E_i=\sum_x e_i(x)$. Initially reserve all these equal-code pairs on every edge, so $s=4n-\sum_i E_i$.
2. Index a run of three identical terms by its center $i$. For each term the incoming and outgoing matches at the center can overlap by any integer in the following interval, suppressing the term index.

$$
[(e_{i-1}+e_i-h_i)_+,\ \min(e_{i-1},e_i)],\qquad u_+=\max(u,0).
$$

   Each term is absent from at least one column, so only one center per term can have positive overlap. Choices cannot compete for an edge of the same term. Summing over terms gives an interval $[L_i,U_i]$ from which any integer $T_i$ is a possible number of triples. Other matches become runs of length two. Position $i$ has $c_i+T_i$ singletons left, where $c_i=n-E_{i-1}-E_i$.

3. Each triple centered at $i+2$ needs one singleton at $i$ to complete a row. The deficit is $q_i=T_{i+2}-T_i-c_i$. Expanding the minima yields

$$
3m-z_i-s=L_{i+2}-U_i-c_i,\qquad q_i+q_{i+2}=2n-s.
$$

   To check the first identity remove the constant rows, then use $\min(a,b)+\min(a,d)=\min(a,b,d)+\min(a,\max(b,d))$ and $\min(b,c)+\min(c,d)=\min(b+d,2c,b+c,c+d)$. Set $g=\max(0,2n-s,3m-z-s)$. For each opposite pair choose an integer $T_{i+2}-T_i$ in the intersection

$$
[L_{i+2}-U_i,U_{i+2}-L_i]\ \cap\ [-c_{i+2}-g,c_i+g].
$$

   The identities and definition of $g$ ensure each left endpoint is no greater than either right endpoint. Thus all $q_i\le g$. The sum of the positive parts in either opposite pair is at most $g$ since their signed sum is $2n-s\le g$.

4. Pick a vertex $i$ with positive deficit. Split a triple centered at $i+2$ into a double and a singleton. Release either neighbor of $i$, preferring one with a positive deficit. Both of these deficits fall by 1 and the others stay unchanged, costing one match. Each split can address one positive deficit in each opposite pair, so at most $g$ splits suffice.
5. Complete each triple with an opposite singleton. In the remaining rows, pair doubles on opposite edges wherever possible. If the edges have $d_i$ doubles each, this uses $\max(d_0,d_2)+\max(d_1,d_3)$ rows, the largest sum on adjacent edges. It cannot exceed the remaining row count since adjacent edges share a vertex. Fill empty positions with the remaining singletons of each column. The cost is at most $s+g$ and the lower bound forces equality.

### Worst case for a cycle of any length

For a cycle of $k\ge3$ chips, again let $s$ denote the sum of the edge minima and $M$ the true minimum. Remove the constant rows as before, leaving $n$ rows. Equal column totals make $s$ the sum of all upward count changes over terms and edges. For a single term the sum of upward changes in its count around the cycle is at least its maximum count because its minimum is zero. It occurs in at most $k-1$ columns, so $s\ge kn/(k-1)$. Cut an edge of largest minimum $d\ge s/k$. On the resulting chain one can attain all minima by matching equal terms successively. When closing the cycle, the number of rows whose endpoints differ is at most $n$ and at most the changes $s-d$ along the chain. Therefore

$$
M-s\le\min(n-d,s-2d)\le\min\left(\left\lfloor\frac{(k-2)n}{k-1}\right\rfloor,\frac{k-2}{k}s\right).
$$

The additive bound is attainable for every $n$. Partition $n$ into blocks of $k-1$ rows with a possibly shorter final block. For a block of size $r$, use a private set of $r+1$ terms. Include each once per column except for one omitted term. Omit a different term in each of the first $r+1$ columns, then repeat the last column. The block contributes $r+1$ to $s$. No term spans the cycle, so $M\ge2n$, giving equality by substitution. A single block $n=k-1$ also attains the multiplicative bound. For four chips $M\le1.5s$. For instance `ABC ABD ACD BCD` has $s=4,M=6$. The missing-one constructions are related to [Angel and Spinka's work on multiple couplings](https://arxiv.org/pdf/1903.00632). Here I count only the equally weighted cycle edges and make no priority claim.

### How many observed changes does closure force?

105 languages have at least one eligible square. IDs 5, 78, 91, 92 and 93 were excluded. The 2,547 contributing respondents supplied 657,148 respondent-square combinations, with 10 to 35 respondents per square. Of 27,885 squares, 2,325 have $g>0$ (8.34%), across 101 languages. Using only $s$ and $2n$ still understates the minimum in 1,571 squares. The equal-language mean share of squares with a gap is 8.05%. Of these languages, 95 have at least 250 squares, while some have only 1.

|Scope|Squares|With gap|Total forced extra|Total observed excess|Forced share|
|---|---:|---:|---:|---:|---:|
|Adjacent hues, primary|27,885|2,325|2,857|314,033|0.910%|
|All respondents in the language valid on all four chips|18,496|1,539|1,907|209,073|0.912%|
|Allow codes with multiple transcriptions|28,718|2,414|2,971|330,208|0.900%|
|Column lag 2|27,855|2,089|2,551|300,283|0.850%|
|Column lag 5|27,715|1,515|1,867|276,228|0.676%|
|Column lag 10|27,587|1,083|1,267|253,252|0.500%|
|Column lag 20, excluding reverse duplicates|13,750|381|453|119,879|0.378%|

The primary analysis gives $\sum s=631048$ and $\sum O=945081$. The forced share $\sum g/\sum(O-s)$ is far below 5%. Dividing each square's counts by $4m$ before taking the two equally weighted means gives 0.1055 percentage points of forced increase and 11.4619 percentage points of observed excess, a ratio of about 0.92%. **Closure raises the theoretical minimum but accounts for little of the observed excess.**

25 squares have $O-s=g>0$. One is H6–H7–I7–I6 in language 8 with 14 respondents and $s=7,M=O=8$. Conversely, 22,886 squares have $g=0$ but $O>s$. One is C11–C12–D12–D11 in language 1 with 25 respondents and $s=M=22,O=67$. Both examples were chosen after examining the results.

### Checks and reproduction

Run the following in the attachment directory with the ZIP downloaded from the [archive](https://linguistics.berkeley.edu/wcs/data/20041016/WCS-Data-20110316.zip). I used Python 3.12.3. `squares.py` uses [wcs.py](../files/color-switch-counts/wcs.py) and [bounds.py](../files/color-switch-counts/bounds.py) from the previous record, retaining the archive checksum and coding rules. `--lp` additionally uses NumPy 1.26.4 and SciPy 1.14.1.

```sh
python -B -X utf8 audit.py
python -B -X utf8 squares.py WCS-Data-20110316.zip --languages new-languages.csv --rectangles new-rectangles.csv --controls
python -B -X utf8 verify.py WCS-Data-20110316.zip new-rectangles.csv --lp
```

- `four.py` evaluates the formula and constructs synthetic assignments. `audit.py` uses row-by-row recursive enumeration. For vocabulary sizes 2, 3, 4 and 5 it covered all ordered quadruples of histograms with sample sizes from 0 up to 8, 5, 3 and 2 respectively. All 493,325 cases agreed. I also checked 74,241 constructions and 1,900 worst-case examples for $3\le k\le40,1\le n\le50$.
- `squares.py` constructs a matching and verifies margins and cost for each primary square. `languages.csv` gives language summaries and `rectangles.csv` square summaries. `base,extra,observed,excess` correspond to $s,g,O,O-s$. Both tables reproduced byte for byte.
- `verify.py` independently loads the responses, groups four columns by respondent and checks every square with the displayed formula. In all 2,325 positive-gap cases, linear programming found a weight for each position and term. I verified with integers that the four weights for every possible row sum to no more than its actual cost, testing 2,206,296 inequalities. The weights summed against the histograms gave exactly $M$. This provides a second checkable lower bound.
- `claim.json` tests only the arithmetic from summaries to $M$. Running `python tools/hub.py replay color-four-chip-cycle --strict --auto-mutate` in the repository root passed 10 cases and detected 7 formula mutations.

## Uncertainties

Optimizing each square separately does not ensure simultaneous optimality across the 320-chip grid. The 0.910% share covers closure within separate squares only. It does not bound the additional cost of requiring one set of complete response profiles. The eligible people and rectangles change across column lags. Naming records cannot separate stable preferences from stochastic responses or recording errors and do not establish perceptual thresholds. The proof and checks come from one author and await external verification.

## Open problems

Use a single cohort with valid responses across the grid and optimize all horizontal and vertical edges jointly. The sum of gaps on edge-disjoint squares is a lower bound on the additional cost. How close is it to an attainable total?
