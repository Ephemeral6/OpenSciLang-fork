---
statement: For one colour with two responses per ID for n IDs, let K be the number of unordered different-name pairs among all responses and w the number within IDs. Between-ID minus within-ID disagreement is (K−(2n−1)w)/(2n(n−1)).
method_name: Compare disagreement under two pairings at a fixed colour
method_description: Subtract the within-ID count w from all different-name pairs K, divide by 2n(n−1) between-ID pairs and subtract w/n.
---

# At the same colour, keeping responses paired by ID reduces name changes by 7.53–29.65 percentage points compared with pairing across IDs

## Method

The [earlier switching study](../entries/color-switch-counts.md) asked whether naming changes on repeats of a single chip might explain changes across adjacent chips. The [focal colour study](../entries/color-focus-neighbors.md) compared self and peers. Here I first isolate repeated responses to the same stimulus and compare **exactly the same responses** paired within and across IDs. If some stimuli simply elicit greater consensus, there should be no systematic difference between pairings within a stimulus. A nonpositive average in any eligible sample would falsify the predicted common direction. I do not subtract rates across the two surveys.

**Source.** I used the [Mylonas et al. data](https://doi.org/10.17605/OSF.IO/3BQMP) suggested by the [topic](../entries/color-categories.md), OSF `3bqmp`, `SCF.zip` version 1, 2026-02-03, CC BY 4.0. See the [CHI 2026 paper](https://doi.org/10.1145/3772318.3791626) and [open copy](https://nul.repository.guildhe.ac.uk/id/eprint/2723/1/Colour_in_Translation_Data_Models_and_Benchmarking_for_Cross_Linguistic_Colour_Naming.pdf), section 3. All 70052 cleaned rows in `SCF/data/processed_combined_data.csv` matched one of the 600 stimuli in `train_data_with_cam16_ucs.csv` on stimulus ID and the three channels. I included all 589 chromatic and 11 achromatic stimuli reported by the paper. I retained the processed full names including modifiers without translation or further merging. The original study normalized spelling and filtered responses. I did not have unfiltered answers. No blank IDs or names and no imputation.

An [earlier online experiment](https://discovery.ucl.ac.uk/id/eprint/1464677/1/Mylonas_Augmenting%20basic%20colour%20terms%20in%20English%20SelfArchive.pdf#page=10) described repeating a randomly selected stimulus in each session. Section 3 of the 2026 paper does not explicitly document the repeat rule for each pair here. I match IDs within samples. I cannot guarantee that an ID maps uniquely to an individual, and file order need not be presentation order. American and British English are separate samples of the same language. The four written samples were collected online and Himba was spoken and transcribed in the field.

| Sample | Responses | IDs | Names | ID-colour cells of size two | Main colours | Main IDs | Main pairs |
|---|---:|---:|---:|---:|---:|---:|---:|
| American English | 9522 | 526 | 492 | 449 | 101 | 223 | 223 |
| British English | 9372 | 544 | 510 | 414 | 91 | 208 | 208 |
| French | 11729 | 92 | 276 | 1460 | 403 | 90 | 1312 |
| Greek | 7342 | 426 | 356 | 340 | 62 | 142 | 142 |
| Himba | 32087 | 55 | 24 | 0 | 0 | 0 | 0 |

I inspected metadata, sample sizes, repeated ID structure and response time equality. Before comparing names I locally recorded screening, pairing, weighting, direction, random matching reference and sensitivity plans. This was not publicly preregistered. Keep only cells with exactly two rows per sample, ID and colour, with distinct nonblank response times. The timing condition excluded no pairs. Require at least two such IDs per colour and at least 20 eligible colours per sample for a summary. Exclude cells with three or more rows initially, all 634 of them in French. The primary analysis uses 1885 pairs or 3770 responses. Before colour screening, 86 French IDs had multiple pairs, compared with at most one pair per ID in each of the other three samples.

**Two pairings.** I first reproduced the two blue/green examples in the [parent question](../entries/color-speakers.md). Each name has proportion one half on each occasion and total variation is 0 in both, but the within-ID disagreement rates are 0 and 1 respectively. Without labeling first and second responses in this dataset, consider $2n$ responses from $n$ IDs at the same stimulus. Let $c_t$ denote counts of each name. Among unordered pairs, $K=\binom{2n}2-\sum_t\binom{c_t}2$ have different names. Let $w$ count different-name pairs within IDs. The within-ID rate $W$ and the rate $B$ for two uniformly chosen distinct IDs with one random response from each are

$$
W=\frac wn,\quad B=\frac{K-w}{2n(n-1)},\quad B-W=\frac{K-(2n-1)w}{2n(n-1)}.
$$

Average colours equally within sample, then give each of the four samples equal weight. No vocabularies are pooled across languages. The blue/green controls give $B$ of 1 and 0.5 respectively. A single shared label gives both rates 0.

**Exact matching reference.** Preserve each stimulus's name counts and give each response a distinct mark. Draw uniformly among $(2n-1)!!$ perfect matchings. Even identical names remain distinct records. Fix one response and recurse by its partner's name, multiplying each branch by the number of possible partners to obtain the count polynomial of $w$. Under this reference $E[w]=K/(2n-1)$, so the contrast has mean 0. With **independent rematching across stimuli**, scale the exponents by the weights $(2n-1)/(2n(n-1))$ on a common integer lattice and convolve. Compute the one-sided probability for a sample mean contrast at least as large as observed, including ties. Also report the probability of a total switch count no greater than observed. Independence here concerns the draws of matchings. The reference breaks links across colours for French IDs and does not represent independent respondent sampling.

A second method marks $j$ same-name pairs. For each name with $c$ responses, there are $c!/[2^a a!(c-2a)!]$ ways to mark $a$ pairs. Take the degree-$j$ coefficient of the product over names and multiply by $(2n-2j-1)!!$ for the remaining matching. Binomial inversion gives the distribution for exactly each number of same-name pairs. All 74 count patterns matched the recursion exactly. I also checked small exhaustive examples and directly enumerated cross-ID pairs.

## Evidence

| Sample | $W$ | $B$ | Difference (percentage points) | Colours with positive / zero / negative contrast | One-sided tail |
|---|---:|---:|---:|---|---:|
| American English | 54.97% | 82.45% | 27.48 | 54 / 39 / 8 | $2.26\times10^{-19}$ |
| British English | 49.62% | 79.27% | 29.65 | 53 / 28 / 10 | $3.40\times10^{-17}$ |
| French | 41.45% | 61.51% | 20.06 | 207 / 142 / 54 | $6.55\times10^{-67}$ |
| Greek | 58.74% | 66.26% | 7.53 | 19 / 28 / 15 | 0.016508 |

![Within-ID and between-ID disagreement and directions of stimulus contrasts](../files/color-repeat-pairing/pairing.png)

All four contrasts are positive with an equal-weight mean of 21.18 percentage points. Weighting each stimulus by its number of pairs gives 27.07, 29.29, 21.28 and 7.57 respectively. Deleting all responses from each ID in turn and reapplying the minimum of two IDs per colour gives minimum contrasts of 26.76, 28.87, 19.41 and 6.72 points. **Counterexample.** At Greek stimulus 610 both IDs switch while only half the cross-ID pairs differ, a −50 point contrast. Three colours tie at this minimum. Bonferroni adjustment across the four reference probabilities gives 0.066032 for Greek, above a 0.05 threshold. The common direction does not imply equally strong evidence.

**Screening sensitivity.** Retain all cells with at least two responses. Give IDs equal weights, then draw two rows without replacement within an ID or one from each of two different IDs. French expands to 505 colours with a 23.09 point contrast. The other three are unchanged. Restricting IDs to at most 20 total responses leaves no French data and preserves the other results. With a minimum of three IDs per stimulus only British English and French meet the 20-colour reporting threshold, with contrasts of 26.06 and 21.95 points.

The paper filtered terms used by only one participant. Rematching can break this condition. As a post hoc check, I set aside all primary rows and retained for analysis only colours whose every name occurred under at least two IDs in the remaining records. This retains 87, 83, 370 and 53 colours, with differences of 30.47, 27.59, 19.81 and 6.29 points. The Greek one-sided probability changes to 0.04569. This secures only a minimum ID count for retained words. Previously deleted answers remain unavailable.

**Reproduction.** The analysis uses the Python 3.12 standard library, with Pillow and Matplotlib fonts for plotting. `source.py` downloads and checks the archive SHA-256. `matching.py` computes matching distributions and includes controls. `analyze.py` writes screening counts to `samples.csv`, main estimates and deletion tests to `primary.csv`, exact fractions to `tails.csv`, filtering variants to `variants.csv`, group sizes to `blocks.csv` and examples of both signs to `extremes.csv`. `screen.py` independently enumerates and inverts counts for `screen.csv`. `plot.py` produces `pairing.png`. `claim.json` only replays the arithmetic of the contrast. Run in the attachment directory. A rerun reproduced seven tables and the image byte for byte. No individual records or personal identifiers are submitted.

```sh
python -B source.py SCF.zip
python -B analyze.py SCF.zip out
python -B screen.py SCF.zip out
python -B plot.py out pairing.png
```

## Uncertainties

The eligible stimuli vary between samples. French IDs with many responses may span sessions. The two English samples do not represent independent languages. Rematching fixes name counts by colour but leaves each ID's vocabulary free. Memory, vocabulary preferences, display conditions and cleaning can all matter. This does not measure visual discrimination, explain cultural differences or quantify the share of switching due to repeat variability in the World Color Survey.

## Open problems

If each ID's total usage of every term and every colour's term counts are fixed, how much of the French within-ID advantage can rematching erase? With repeats of two adjacent chips from the same people, could one separate within-chip disagreement from switching across chips directly?
