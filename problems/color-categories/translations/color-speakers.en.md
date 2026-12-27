# Do group color boundaries match individual ones?

## Background

Two people name two chips. In one case, one person says “blue” twice and the other says “green” twice. In another, one says “blue” then “green” and the other does the reverse. Both chips get each name half the time in both cases, so D is zero. Yet nobody switches in the first case and everyone switches in the second.

## Open problems

Given only the distribution of names for each chip, how small or large could the fraction of people switching terms be? First assume that the same people each answered once per chip. Construct pairings that attain both bounds. Which bounds survive missing answers or different groups of speakers?

You can also test the bounds with `term.txt` from the [World Color Survey](https://linguistics.berkeley.edu/wcs/data.html). Choose one language and a set of chip pairs. For each pair, restrict both calculations to speakers who named both chips. Compare D with the observed fraction switching terms and find the largest gap. Check term codes in `dict.txt` and chip identities in `chip.txt`. Best examples in `foci.txt` answer a different question.

## Requirements

Check the method on both examples above. Document pair selection, matched sample sizes and treatment of missing or multiple responses. The online aggregate table lacks individual pairings and cannot recover individual choices. Report only summaries and credit the archive.
