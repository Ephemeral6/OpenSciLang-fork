---
statement: Among the 103 labeled ingots, under the three-block rank distance in the text, KW 2365 is a nearest neighbor of KW 2329 at relative weights (1,4,12). Changing only the element weight to 11 or 13 removes it.
method_name: Is KW 2365 among the nearest neighbors of KW 2329?
method_description: Compare the distance differences defining the three sides with zero. Weights are proportional and equality allows ties.
---

# Each of three wedge ingots can have a neighbor in its group, but no common weights work with all columns

## Method

Following the item-level questions in [bronze-age-tin](../entries/bronze-age-tin.md), I asked whether each member of a chemically similar group could have another member as its nearest neighbor **under the same comparison rule**. I checked the cutoff and paper inputs, then compared equal weights, omission of each block and continuous variation of weights across three blocks. I focused on P2B after seeing the results, adding intersections, column and sample omissions, and all triples.

I used the [workbook](https://github.com/MichaelHoltonPrice/uluburun_tsne/blob/346b49cefb85884e2e9a3a66e8a31d8f9c3cbb96/Supplemental%20Data%20Table.xlsx) from [Price's archive v1](https://zenodo.org/records/7072821) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The attachments are my code, derived tables and plot, retaining original IDs and labels. `Sheet1` range `A1:Z106` has no formulas. Read-only imports with Artifact Tool and openpyxl and the raw XML agreed on 2,730 values in 105 rows as text or double precision numbers. I checked all IDs, labels and column E against [Powell et al., Table S1, pp. 2–3](https://pmc-oa-opendata.s3.amazonaws.com/PMC9710885.1/sciadv.abq3766_sm.pdf). The printed ratios differed from the workbook by at most 0.000501. I calculated with the stored XML decimals. Trailing digits beyond measurement precision serve reproducibility only.

- Columns A and B are `Museum #` and `Group`. Each of 105 IDs appears once. Form and fraction in C and D do not enter the distance. All E through Z values are numeric. KW 0403 and KW 0516 are Unknown and reported separately. The main comparison fixes the remaining 103 items and uses labels only to assess neighbors.
- E through G are `206/204`, `207/204` and `208/204`, dimensionless ratios with the indicated lead isotope in the numerator and $^{204}\mathrm{Pb}$ in the denominator. Following [Powell et al., Results and Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC9710885/), I read `124/116` in H as the δ value of $^{124}\mathrm{Sn}/^{116}\mathrm{Sn}$ relative to NIST 3161A in ‰, including negatives. Their additional lead measurements used NBS 981. Precision on this standard cannot be assigned to the entire table.
- I through Z are `Mn Co Ni Cu Zn As Nb Ag Cd In Sb Te Ta W Au Pb Bi U`. I use ppm following the concentration scales in their Fig. 2 and fig. S1. The methods list 68A-A, 68A-B and 68A-C for calibration. The worksheet headers lack per-column units. Strictly increasing conversions within columns preserve ranks. Te has 27 zeros. I found no per-item detection-limit flags. I assign tied lowest ranks and separately omit the column. I neither fill blanks with zeros nor interpret zero as absence.
- The archive columns alone supply the original values. I applied no smelting or lead mixing correction, so there are no corrected measurements. Ranks and distances are separate calculations. Subtracting the same constant from all tin values has no effect.

Assign ascending midranks within each column. Define $d_{ij}$ with 3 components, each the mean absolute rank gap within one of E through G, H, and I through Z, multiplied by 36 to give integers. Pb concentration belongs to the element block. Compare $w\cdot d_{ij}$, where $w=(p,s,e)$ gives nonnegative weights to lead ratios, tin and element concentrations, normalized to $p+s+e=1$. Exclude self. Ties with another group member among the nearest are feasible. For each candidate $j$, intersect the triangle with all half-planes $w\cdot(d_{ij}-d_{ik})\le0$. Store vertices in integer homogeneous coordinates and compute rational areas. Keep points and line segments in feasibility tests. Exclude zero-area regions from area totals. No distinct candidates tied over positive area. Any common feasible point would refute the infeasibility result below.

## Evidence

**Conflicting weights.** P2B consists of the 3 Wedge entries. For KW 2329, KW 2332 and KW 2365 respectively, the shares of weight space with a within-group nearest neighbor are 0.0921%, 9.6144% and 38.2498%. Weights $(1,4,12)$, $(1,1,3)$ and $(1,1,1)$ work individually, yielding KW 2365, KW 2365 and KW 2332 respectively. None of the regions reaches an edge and the three have no common point.

![Each corner uses one block alone. Left uses all columns. Right omits 207/204. Dark fill marks simultaneous success and the white dot a feasible example.](../files/tin-weight-triangle/weights.png)

Here is a short inequality check. KW prefixes are omitted. For each proposed pair subtract each competitor's distance vector from the target vector, then sum with the multipliers shown. Feasibility requires the dot product of this sum with $w$ to be nonpositive.

| Target | Competitors | Multipliers | Resulting vector |
|---|---|---|---|
| 2329→2332 | 0412, 0643 | $2,1$ | $(360,36,686)$ |
| 2365→2329 | 0133, 2332 | $2,3$ | $(708,36,98)$ |
| 2329→2365 | 0412, Lot 9267 | $751/24,67/8$ | $(4570,1713,-1144)$ |
| 2365→2332 | 0400, 2887 | $653/12,568/3$ | $(-225187,-75624,73939)$ |

The first two rows have strictly positive components, ruling out those pairs. The last two require $e-p\ge1713/2857$ and $e-p\le75624/149563$, respectively. The lower limit exceeds the upper by $40143651/427301491$. These 4 rows suffice to rule out a common solution.

**Column omission counterexample.** Omit only `207/204` and split the lead block evenly between its remaining ratios. The common feasible area is 1.311%. At $(1,5,1)$ the neighbors are KW 2332, KW 2329 and KW 2329, respectively. Of 21 single omissions that retain all three blocks, removing `207/204`, `208/204`, Mn, Nb, Ag or Ta admits a common solution. Removing Te still gives none, but raises the individual share for KW 2329 to 9.4068%. Omitting each of the 100 outsiders in turn and reranking also admits a solution when KW 0412, KW 2887 or Lot 9267 is omitted.

I enumerated 176,851 triples at fixed distances. In 2,366 triples, every member can have another member nearest on a set of positive area. Also requiring that no member can do so even in a tie on the triangle boundary leaves only P2B and the triple replacing KW 2329 with KW 1760. Neither admits common weights. The conditions were selected after inspection. These proportions have no significance-test interpretation.

**Full cohort comparison.** Start with 3 equally weighted blocks and split the weight equally between the remaining two after each omission. −Pb removes only lead ratios. Each row covers 103 items. The last column counts changes in the set of nearest IDs. None of the 5 tied sets mixed same-group and other-group neighbors.

| Blocks | Within group | Within to outside | Outside to within | ID set changed |
|---|---:|---:|---:|---:|
| 3 | 85 | 0 | 0 | 0 |
| −Pb | 55 | 34 | 4 | 79 |
| −Sn | 74 | 17 | 6 | 79 |
| −I:Z | 85 | 6 | 6 | 47 |

KW 0399, KW 0718 and KW 2365 changed from within to outside under all three omissions. KW 0399 had a same-group neighbor over 25.65% of the triangle, yet even its equal-weight result switched to outside when Te was removed. In all, 12 ingots had a within-group share of 100%. Only KW 0644 had 0%. Area ignores isolated ties.

**Why check a single cutoff and the figure inputs?** The Results in Powell et al. describe variable enrichment in P1. [Berger et al.](https://www.frontiersin.org/journals/earth-science/articles/10.3389/feart.2023.1211478/full) mention a ratio above 19 when discussing radiogenic lead in this group. This description in column E does not classify individual items. In P1, 22/26 exceed 19. Exceptions KW 0206, KW 0399, KW 0511 and KW 2924 give 18.81193, 18.949, 18.81461081 and 18.784. Elsewhere 29/77 labeled items exceed it, with counts of 17, 3, 2, 2, 2, 0 and 3 for MC1A, MC1B, MC1C, MC2A, MC2B, P2A and P2B. Another 2/2 Unknown exceed it. None equals it. The 100 distinct labeled values give 101 possible splits. Assigning P1 above a threshold gives at least 15 errors, attained at 19.06. `pairs.csv` pairs 15 different low P1 items with distinct higher non-P1 items. At least one per pair must be wrong. The reverse direction gives at least 26 errors. This rule must not be attributed to the authors as their grouping algorithm.

[Archived R script lines 72–90](https://github.com/MichaelHoltonPrice/uluburun_tsne/blob/346b49cefb85884e2e9a3a66e8a31d8f9c3cbb96/do_uluburun_tsne_analysis.R#L72-L90) and the Fig. 3 caption indicate E, F, G, H. The Methods indicate E, G, H, X, replacing F with Pb concentration. After column standardization and Euclidean comparison in the original space, 46 of 105 change neighbor and 7 change neighbor label (including Unknown). Recomputing with 103 leaves 50 and 5. I inspected the relevant input and calculation code without running R or reconstructing the embedding.

**Reproduction.** Run in the attachment directory with Python 3.12.14 and a new `out` directory. The optional plot used Python 3.12.3 and Matplotlib 3.7.5.

```sh
python -B audit.py "Supplemental Data Table.xlsx" out
python -B joint.py "Supplemental Data Table.xlsx" out
python -B verify.py "Supplemental Data Table.xlsx" out
python -B plot.py "Supplemental Data Table.xlsx" new.png
```

- `source.py` reads and pins the input, scans cutoffs and compares standardized specifications. `triangle.py` computes ranks, neighbors and regions with dominance, tie and known-area controls. `audit.py` produces the pair table, `standardized105.csv`, `standardized103.csv`, `neighbors.csv`, `regions.csv` and `sensitivity.csv`. S, D and T mean within, outside and mixed tie. Normalize each vertex by its component sum.
- `joint.py` produces `p2b.csv` and `stress.csv` with closed-set tests. `verify.py` reranks by pairwise comparisons, checks 412 neighbor sets and enumerates line intersections for 6 directed pairs, also checking the table above. For seeds 17, 2022 and 876966, 10,000 uniform draws of weights each gave KW 2329 success counts of 9, 7 and 8. Joint successes were 0 in each. `plot.py` draws `weights.png`.
- `claim.json` tests only KW 2329 to KW 2365. The 3 constraints comparing against KW 0412, KW 0518b and Lot 9267 already give the entire small triangle. Direct comparisons across the other 102 items give case expectations. At repository root `python tools/hub.py replay tin-weight-triangle --strict --auto-mutate` finally detected 16/16 variants. Initially 3 variants divided by zero. I reversed the order of factors and retained zero-weight cases.

## Uncertainties

The comparison concerns similarity within this workbook. Isotopes informed the labels, group sizes vary, lead ratios share a denominator, and equal weighting within blocks and the rank transform matter. Area measures sensitivity to weights and cannot supply provenance probabilities. I did not validate instrument records, error covariance or independent ore samples of known origin. [Williams et al.](https://doi.org/10.15184/aqy.2025.41) also discuss extraneous lead. No mining district can be excluded or trade route inferred here. Interpretation requires specialist review.

## Open problems

Could replicate measurements of independent ore samples estimate lead isotope error covariance, allowing weights to be fixed before holding out entire mining districts to test whether the rule recognizes sources outside its reference library?
