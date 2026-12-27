---
statement: On 57 chips matched by full Munsell notation, the leave-one-language-out error gain passes a permutation threshold within direction and distance bands, but fails the same threshold when shuffling chips within lightness rows.
method_name: Did error decrease and pass the permutation threshold?
method_description: Compare the two MAEs and compare the inclusive upper-tail fraction (g+1)/(n+1) to 1/20.
---

# Photograph foreground frequency slightly improves predictions across languages, with unstable results on held-out hue sectors

## Method

Following [color-need](../entries/color-need.md), I compared two models differing in one variable. I checked color IDs, pixel provenance and terms of use, then recorded pair selection, filters, models, holdouts, permutations and criteria locally before joining pixels to responses. I had seen WCS responses in previous work. Changes in sector origin and assignment by midpoint were added after inspecting results.

**Foreground measure independent of naming.** [Gibson et al. (2017)](https://pmc.ncbi.nlm.nih.gov/articles/PMC5635863/) used 20,000 photographs of salient objects curated by Microsoft from over 200,000 images and assigned pixels to 80 colors by CIE xy chromaticity. Their [public research materials](https://github.com/languageMIT/color/blob/1b132a4945b3dac49fe6951d4c9ce85752a70fb9/README.md) give [counts](https://github.com/languageMIT/color/blob/1b132a4945b3dac49fe6951d4c9ce85752a70fb9/foreground_background_pixels.csv) totaling 921,108,823 foreground and 1,545,960,358 background pixels. I used the smoothed share $q=(F+1)/(F+B+2)$ before normalization in [lines 358–367](https://github.com/languageMIT/color/blob/1b132a4945b3dac49fe6951d4c9ce85752a70fb9/allfigs.R#L358-L367), with $F,B$ the foreground and background counts for a color. The pair predictor averages its two $q$ values. I did not assign 0.5 to a color with no pixels. Naming outcomes did not define the measure. I read the relevant code without running the original R analysis or resegmenting images.

**Resolving color identifiers.** I used the [World Color Survey](https://linguistics.berkeley.edu/wcs/data.html) of Richard Cook, Paul Kay and Terry Regier, [20110316 archive](https://linguistics.berkeley.edu/wcs/data/20041016/WCS-Data-20110316.zip), [mapping table](https://linguistics.berkeley.edu/wcs/data/cnum-maps/cnum-vhcm-lab-new.txt) and [notes](https://linguistics.berkeley.edu/wcs/data/cnum-maps/cnum-vhcm-lab-new-README.txt). WCS requests citation. Coordinates are reference values under illuminant C. Researchers make both sets of materials public for research. I could not confirm a general redistribution license. Attachments give my matching audit, derived statistics and code, omitting original tables, images and individual responses.

- The [team's chip numbers](https://github.com/languageMIT/color/blob/1b132a4945b3dac49fe6951d4c9ce85752a70fb9/chip.csv), WCS `chip.txt` and coordinates agreed on all 330 IDs. I separately checked the [conversion table](https://github.com/languageMIT/color/blob/1b132a4945b3dac49fe6951d4c9ce85752a70fb9/Munsell_WCS_codes.csv). For the 80 `grid_location` values in the pixel file I matched Munsell hue, value and chroma in `OtHer code` exactly. Ignoring decimal formatting gave 58 unique matches. All 58 are in the same row as the listed `WCS` entry and 1 hue column higher. For instance A2 has `10R9/2` and lists B3. The official table gives B4 for this notation. This cannot identify the original physical chip with certainty.
- The primary `exact` analysis excluded 22 unmatched IDs and A10 with 0 foreground and background counts, leaving 57. The `listed` comparison kept those IDs but used the [WCS column used for filtering and joining](https://github.com/languageMIT/color/blob/1b132a4945b3dac49fe6951d4c9ce85752a70fb9/allfigs.R#L645-L685). The `expanded` sensitivity analysis used that column for all 79 nonempty IDs, including ambiguous ones. Both A3 and B3 list B5 in the conversion table, but only B3 appears among the pixel keys.
- On the photo study's checkerboard of 8 rows and 20 columns, pair each chip with the next in its row (2 columns, wrapping) and both diagonals offset by 1 column in the next row. This gives 220 pairs. The primary set has 42 same-row and 74 diagonal pairs, with 104 omissions individually flagged. Use CIEDE2000 distance $d$ with unit weights of 1, range 3.14–25.70.

**Target and models.** I retained the [color-grid-coupling](../entries/color-grid-coupling.md) and [color-switch-counts](../entries/color-switch-counts.md) filters. In `term.txt` there are 110 languages and 2,616 people. Remove grays, placeholders, unmapped and multiply transcribed codes using `dict.txt`. Do not merge distinct codes. Require one response per chip and person. There were no absent or duplicated rows. Requiring all 320 chips valid and at least 10 such people per language gives 79 languages and 1,597 people. The 57 primary chips give 91,029 responses. Shared chips do not create independent observations for each pair.

1. Within each language compute total variation $D$ of term frequencies at each pair. Hold out 1 language and target the mean $D$ of the other 78 for each training pair. Baseline features are $d,d^2$, the mean and absolute difference of lightness $L^*$, and the mean and absolute difference of chroma $C^*=\sqrt{a^{*2}+b^{*2}}$. Add only the foreground predictor.
2. Standardize with training-pair means and population standard deviations, zeroing constant columns. Minimize the sum of squared residuals plus the sum of squared slopes, with no intercept penalty. Clip predictions to $[0,1]$. Average absolute errors over pairs within each held-out language, then equally over languages. Gain is baseline minus augmented error. Positive values mean improvement.
3. The primary criterion requires positive gain and an upper-tail share at most 5% after shuffling the predictor within direction and $\lfloor d/5\rfloor$ bands. Use PCG64 seed 179 for 4,999 permutations shared across languages and refit. Include the original and a $10^{-12}$ comparison tolerance. Also use seed 2026 to shuffle chip $q$ values within lightness rows before computing pair averages, preserving shared endpoints. Similar gains under shuffling or failure on new stimuli would weaken stable generalization.

## Evidence

**Primary analysis.** Holding out languages only, training error fell from 0.196654 to 0.193199. Held-out error fell from 0.196897 to 0.193490, a decrease of 0.003407 (1.73%). Errors decreased in 62/79 languages. Cakchiquel improved by 0.01502. Bauzi, Halbi and Wobe worsened by 0.00574, 0.00562 and 0.00550 respectively. Repeating cross-validation after deleting each language gave gains of 0.003218–0.003553 and a language jackknife standard error of 0.000686. Related languages and repeated stimuli make this descriptive uncertainty only.

**The two permutation results differ.** There were 10 direction and distance blocks with 114 pairs exchangeable. In 29 shuffles gains were at least as large, giving $30/5000=0.006$. Within-row chip shuffling yielded 292, or $293/5000=0.0586$. The first passed the preset threshold and the second did not. The distance-band result using `listed` codes was 0.121.

| Mapping | Pairs | Language held out | Also omit training pairs touching either chip | Also hold out a hue sector |
|---|---:|---:|---:|---:|
| exact | 116 | +0.003407 | +0.002251 | −0.000555 |
| listed | 116 | +0.001109 | −0.001573 | −0.004289 |
| expanded | 216 | +0.002061 | +0.001199 | −0.011140 |

All entries are error gains. Both final columns also hold out the language. The last assigns pairs by first endpoint to 5 sectors of 4 original hue columns each. Test a whole sector and exclude training pairs touching any test endpoint. For `exact` error increased from 0.216109 to 0.216663. The 4 distinct sector origins gave −0.000555, +0.001691, −0.007987 and −0.008915. Sector assignment by circular pair midpoint gave mean gain −0.003503.

![Left compares holdouts, showing the decrease in error times 1,000. Right shows both primary permutation distributions with the observed gain marked.](../files/color-foreground-transfer/foreground.png)

**Unstable direction.** Holding out languages only, CIE76 still gave 0.002689 improvement and exact expected distance over matched subsamples of 10 respondents gave 0.003496. But adding mean $a^*,b^*$ to both models changed the mean standardized foreground slope from +0.04604 to −0.05147, still improving error by 0.001649. Ordinary least squares predicting foreground frequency from the baseline features increased in-sample $R^2$ from 0.3455 to 0.8075. Incremental prediction cannot establish that frequent object colors are necessarily named more finely.

**Reproduction.** In the attachment directory put the two Gibson tables, `chip.csv` and official mapping file under `data` with original names and bytes. Use a new `out` directory. I used Python 3.12.3, NumPy 1.26.4, scikit-image 0.25.0, Matplotlib 3.7.5 and one OpenBLAS thread.

```sh
python -B -X utf8 compare.py WCS-Data-20110316.zip data out
python -B -X utf8 sectors.py WCS-Data-20110316.zip data out
python -B -X utf8 rebuild.py WCS-Data-20110316.zip data out
python -B -X utf8 plot.py out new.png
```

- `board.py` checks coordinates and calls the earlier `wcs.py`. `crosswalk.csv` flags each ID and `coverage.csv` each pair. `fit.py` and `compare.py` fit and permute, producing `errors.csv`, `languages.csv`, `edges_exact.csv`, `edges_listed.csv`, `edges_expanded.csv`, `permutations.csv` and `draws.csv`.
- `sectors.py` produces `offsets.csv`, `sectors.csv` and `slopes.csv`. Repeating full fits gave byte-identical tables. `plot.py` draws `foreground.png`.
- `rebuild.py` checks distance on a [Sharma, Wu and Dalal reference pair](https://www.hajim.rochester.edu/ece/sites/gsharma/ciede2000/) and recalculates all pairs by scalar formula. It uses the earlier `audit.py` to reread responses, computes distances via overlaps and appends penalty rows for least squares. All 711 held-out comparisons and 54 sampled permutation refits agreed with ten-decimal tables. I also checked identical colors, informative and uninformative synthetic features and small subsample enumerations. `claim.json` tests only the error and shuffle count criterion. At repository root `python tools/hub.py replay color-foreground-transfer --strict --auto-mutate` detected 8/8 variants.

## Uncertainties

Salient-object photographs need not represent daily environments in these languages. Chromaticity binning ignores luminance. Pixel totals cannot substitute for independent image counts, and image-level sampling error cannot be inferred from this aggregate table. Color distance only approximates discriminability. Coordinate selection, model specification and shuffle scheme matter. This tests a different outcome, adjacent naming differences. It does not adjudicate the paper's informativeness analysis. External verification is pending.

## Open problems

Can a separate set of photographs with individual masks and documented color management supply fresh foreground statistics for identical physical chips, followed by a whole-sector test?
