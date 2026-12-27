# Do people name colors more precisely when those colors often occur on objects?

## Background

Imagine two pairs of colors that are about equally easy to tell apart. One pair often occurs on objects people need to identify, the other mostly in the background. If everyday communication shapes color categories, will the first pair more often receive different names?

## Open problems

Fix a set of color pairs and a perceptual distance measure. Use image statistics independent of the naming responses to estimate the frequency of each color in foreground objects and backgrounds. A starting point is `foreground_background_pixels.csv` in [Gibson et al.'s 2017 research materials](https://github.com/languageMIT/color). Check coordinates and terms of use first. List pairs that cannot be matched reliably.

Compare two models. Predict the topic's D from color distance, lightness and chroma, then add only a predefined foreground frequency measure. On the same held-out languages, compute mean absolute error per language and give each language equal weight. Shuffle the frequency measure among pairs of similar perceptual distance to see if the improvement persists.

## Requirements

Report matching tolerances, sample sizes and changes in error. Color distance approximates discrimination difficulty. Image frequencies approximate communication need and may favor particular environments. Identify those biases. Do not infer need from the naming responses being predicted. Report gains confined to training data as well.
