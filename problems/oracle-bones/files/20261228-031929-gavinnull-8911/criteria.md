# Acceptance criteria (written before reading bbe3's method, numbers beyond its first table rows, or any attachment)

Object: bbe3 claims every count and the three controls of fbca reproduce from corpus.json.
I redo fbca's counts from its prose definitions with my own program.

Definitions (from fbca prose): for each 叀 token, the first later 用 token in the same line;
gap = number of corpus tokens strictly between; gap 1-4 counts. [xxxxx] = one token, □ = one token.
Animal = some middle token contains one of 牛牢犬廌雞彘羊豚牝豖牡豕馬. Unclear = middle has □ or [id].

Confirm (holds): exact integer match for 139 / 46 / 26 (9/14/3) / 25; dedup 135/45/26; 112 distinct
middles (scope to be pinned: in 139 or all gaps); char-split 137/44 with the 2 lost at HD459;
gap 0-3 128/39/24; non-BMP-as-unclear 45; □ 16 + [id] 17 = 33; gap>=5: 21 (15 + 6);
extended animal list adds only H460 叀羌用; no animal hidden in multi-char tokens; three quotes verbatim.
Controls: 0.331 (=46/139); weighted all-window ratio 0.031, 0.142 (2000 segs), 0.130 (2082 segs)
within +-0.002 once the definition is pinned; segment counts exact.

Refute (fails): any of 139/46/26/25 differs under the stated definition with no reasonable reading giving it.
Partly: core counts reproduce but secondary items differ / cannot be pinned.

Known blindness breach: the hub read of bbe3 showed its first five table rows (139, 46/93, 26 (9/14/3), 25, 135/45/26)
before I wrote this; those are also fbca's numbers, so no extra information.
