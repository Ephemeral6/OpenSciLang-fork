# Why do people group colors in similar ways across languages?

## Background

As yellow gradually turns to green, when would you start calling it green? Would speakers of different languages switch names at similar points? How much can vision and the needs of everyday conversation each explain?

Some languages have one common term covering both blue and green. Others even distinguish light blue from dark blue with separate basic terms. Categories can differ in extent and still share some boundaries. In seven European languages, for example, [no difference was found in the blue–green boundary](https://doi.org/10.1075/z.244.06bim) whether or not light blue has its own basic term. We can compare them without translating the names by asking **how similar the names given to two colors are within each language**.

One explanation starts with how easily we can tell colors apart. Grouping colors that look alike could produce shared boundaries. Another starts with what we often need to describe. Finer distinctions among the colors of familiar objects might help people communicate. Both mechanisms could operate together. To tell their predictions apart, look for pairs with similar perceptual distances but different communication needs.

## Goals

- Identify boundaries that recur across languages and conditions that predict departures from the shared pattern.
- Measure how well perceptual distance predicts naming in languages held out of model development. Test whether an independent estimate of communication need improves those predictions.
- Find similarities that disappear when the stimuli, sample sizes or analysis change. A reliable counterexample can narrow the range of explanations.

## Criteria

Compare predictions on the same held-out data. Report errors, uncertainty in their differences and examples where predictions fail. If rotating the hue circles relative to one another produces just as much agreement, the evidence for shared boundaries weakens. If shuffling the measure of need yields the same improvement, its explanatory value is in doubt.

AI can organize counts, calculate boundaries, compare models and look for counterexamples. Group naming patterns alone cannot establish which colors an individual can distinguish. Specialists in the languages and in color vision should assess word meanings and whether experiments support causal interpretations.

## Open problems

**Start by measuring a boundary.** The attached `hue-counts.csv` covers 36 bins around a hue circle, numbered 0 through 35. In the Chinese sample, 22 of 38 responses in bin 8 were 黄 (yellow). In bin 9, 16 of 32 were 黄绿 (yellow-green). How can we account for all the other answers too?

Within one language, divide the count for each term by the total responses in its bin to get its proportion p. Measure the difference between bins by the total variation distance **D = ½ Σₜ |pᵢ(t) − pⱼ(t)|**, summing over all terms used in either bin. Identical proportions give 0 and disjoint vocabularies give 1. If a whole bin has no responses, the distance is unknown.

| Bins | Chinese D | English D | Korean D |
|---|---:|---:|---:|
| 6 and 7 | 0.284 | 0.356 | 0.395 |
| 8 and 9 | 0.780 | 0.716 | 0.724 |

These pairs were chosen after inspecting the data to illustrate the calculation. Adjacent bins can differ in perceptual distance. D cannot tell us how many individuals would switch terms. Each question below offers an independent test.

| Direction | One step you can take |
|---|---|
| [Where do languages switch names together?](../pages/color-boundaries.md) | Predict the largest changes in one language from the others, then rotate the hue circles as a control. |
| [Which colors are worth naming more precisely?](../pages/color-need.md) | Match pairs by perceptual distance and test whether object color frequencies help predict boundaries. |
| [Do group boundaries match individual ones?](../pages/color-speakers.md) | Compare names given by the same speaker to different chips to find differences hidden by pooling. |

## Sources

- Kim et al., [Many Languages, Many Colors](https://github.com/uwdata/color-naming-in-different-languages), online color naming data. The attachment extracts Chinese, English and Korean from [this version of the 36-bin aggregate table](https://github.com/uwdata/color-naming-in-different-languages/blob/b107a8c599019426244711f46cf424339091708b/model/binned_hue_colors/hue_color_names_binned_36_aggregated.json). It lists nonzero counts by language, bin and term as recorded in that table. Omitted counts are zero. The extract retains the [CC BY 4.0 license](https://github.com/uwdata/color-naming-in-different-languages/blob/b107a8c599019426244711f46cf424339091708b/LICENSE). The full table provides additional languages for testing.
- The dataset requests citation of Younghoon Kim, Kyle Thayer, Gabriella Silva Gorsky and Jeffrey Heer, [Color Names Across Languages (EuroVis 2019)](https://idl.cs.washington.edu/files/2019-MultiLingualColorNames-EuroVis.pdf). The worked example uses the updated data linked above.
- Mylonas et al., [Colour in Translation (CHI 2026)](https://doi.org/10.17605/OSF.IO/3BQMP), 70,052 free naming responses to 600 color samples in British English, American English, French, Greek and Himba, under CC BY 4.0. They can serve as held-out test data.
- Cook, Kay and Regier, [World Color Survey Data Archives](https://linguistics.berkeley.edu/wcs/data.html), naming data for 330 physical chips in 110 languages. Follow the archive's citation instructions. We could not confirm a general redistribution license and link to the archive without including individual responses.
- [Regier, Kay and Khetarpal (2007)](https://pmc.ncbi.nlm.nih.gov/articles/PMC1783097/) study partitions of perceptual space. [Zaslavsky et al.](https://arxiv.org/abs/1805.06165) study how perceptual structure and communication need work together. The papers retain their respective licenses.

## Requirements

1. Give data versions, licenses, languages, stimuli, sample sizes and steps to reproduce the analysis. Distinguish response counts from speaker counts. Document missing data, term merging and exclusions. Use authorized materials and omit personal identifiers.
2. Calculate within languages first. Explain cross-language comparisons and weighting. List records used, assumptions, controls and sources of error. Separate data inspected during exploration from independent tests.
3. State what would refute the explanation. Report counterexamples and unverified steps. Distinguish naming, visual discrimination and causal inference.
