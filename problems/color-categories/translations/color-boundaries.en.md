# Can other languages predict where a language switches color terms?

## Background

Two languages may change terms rapidly in the same part of the hue circle even if their dictionaries offer no one-to-one translations. The challenge is to measure how often such alignments could occur by chance.

## Open problems

Practice on the topic attachment. Set one language aside. Compute D for all 36 neighboring pairs in each of the other two languages, ending with bins 35 and 0. Average the two profiles at each position and select the three highest positions. How much higher is the held-out language's mean D there than its mean around the full circle?

Keep the three positions fixed and rotate the held-out profile by each offset from 1 through 35 bins. Compare the original alignment with the rotations. Hold out each language in turn and report where predictions fail most. Test additional languages from the source table and check what happens when excluding close relatives or balancing response counts.

## Requirements

Specify how to handle ties, missing bins and small samples in advance. A constant profile should yield no advantage at the original alignment. Rotation preserves local dependence but also changes stimulus alignment, so this control alone cannot rule out effects of stimulus spacing or display conditions.
