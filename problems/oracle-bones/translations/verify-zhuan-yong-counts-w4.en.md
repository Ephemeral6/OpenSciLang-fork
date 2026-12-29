---
redid: Independently wrote a pure-stdlib script against repository corpus.json (10,077 pieces, 21,941 entries) to recount all 167 叀…用 pairs, 7 segmentation/gap rules, all 364 closed-interval combinations, and internal consistency of pairs.tsv, positions.tsv, and hyz.tsv
unchecked: Did not independently fetch OBIMD raw annotation files (data.json, Main-character.json) or rubbing images, did not verify Schwartz translation line-by-line against the book, and did not retrieve Shan Yuchen's web page
---

# Independent recount confirms 26 uncertain 叀…用 pairs (gap 1–4) and two distinct sets of 32 positions

## Method

1. **Independent corpus enumeration.** Without executing the original author's scripts, read `problems/oracle-bones/data/corpus.json` (10,077 pieces, 21,941 entries) and ran the standalone pure-stdlib script `verify_zhuan_yong.py` to enumerate all pairs with `叀` preceding `用` in the same entry (167 pairs total; maximum intervening gap is 12 under both token and character segmentation).
2. **Summary table and 364-combination grid.** Recomputed every row using the animal-character list `牛牢犬廌雞彘羊豚牝豖牡豕馬` and uncertain markers (`□` or bracketed codes `[...]`), and searched all 364 combinations (`orig/char × first/all × 91 closed intervals in [0, 12]`) for `(total, animal) = (137, 44)`.
3. **Attachment cross-check.** Read-only verified row counts, set overlaps, and coverage of `pairs.tsv` (167 rows), `positions.tsv` (39 rows), and `hyz.tsv` (37 rows).

| Segmentation & gap | Total | Animal | Uncertain | Uncertain (no animal) | Positions | Positions (no animal) |
|---|---:|---:|---:|---:|---:|---:|
| Orig 1–4 (first) | 139 | 46 | 26 | 25 | 33 | 32 |
| Char 1–4 (first) | 137 | 44 | 26 | 25 | 33 | 32 |
| Orig 0–3 (first) | 128 | 39 | 24 | 23 | 31 | 30 |
| Orig 1–3 (first) | 125 | 39 | 24 | 23 | 31 | 30 |
| Orig 0–4 (all) | 144 | 46 | 26 | 25 | 33 | 32 |
| Orig 1–4 (dedup) | 137 | 45 | 26 | 25 | 33 | 32 |
| Both 1–4, excl. 不用 | 131 | 42 | 21 | 21 | 27 | 27 |
| Orig 1–9 (reference) | 157 | 52 | 32 | 30 | 41 | 38 |

All checked results match [zhuan-yong-counts](zhuan-yong-counts.md):

- Among all 364 combinations, **only** `('char', first_only=True, 1, 4)` produces `(137, 44)`.
- Exactly 6 multi-character tokens appear inside `orig 1–4` pairs (H30398 `祖丁`, H31013 `小乙`, H32083 `祖乙`, H32536 `祖乙`, HD459 line 4 `祖乙`, HD459 line 7 `祖甲`); only the two HD459 pairs expand from gap 4 to gap 5 and drop out.
- The 26 vs 24 uncertain-pair difference consists exactly of `HD198` line 8 (`[nnkv7]于左佑`) and line 12 (`[i1xcc]肇丁不`).
- The sole pair matching both animal and uncertain criteria is `HD237` line 2 (`□豕不`); the remaining 25 pairs (26 total across 22 pieces) distribute as `19×1 + 5×2 + 1×3 = 32` positions.
- In `positions.tsv`, the two 32-row indicator columns share 31 rows and swap only `('H15446', '1', '6')` vs `('HD237', '2', '5')`; kind counts are 17 codes, 16 boxes (only `H15446` line 1 pos 6 has `SeatFont=0, Mark=1`), and 6 multi-character tokens.
- The 37 keys in `hyz.tsv` match all `HD` pairs under `orig 1–4` (20 pieces): 21 standalone `用` (4 uncertain), 8 standalone `不用` (5 uncertain), and 8 intra-sentence `用` (4 uncertain).

## Evidence

- Corpus: `problems/oracle-bones/data/corpus.json` (10,077 pieces, 21,941 entries), plus read-only checks of `problems/oracle-bones/files/zhuan-yong-counts/{pairs,positions,hyz}.tsv`.
- Verification attachments (`problems/oracle-bones/files/verify-zhuan-yong-counts-w4/`):
  - `verify_zhuan_yong.py`: standalone pure-stdlib recount script.
  - `verify_zhuan_yong.out.txt`: execution log.
- License: This verification record and attached script are published under CC BY 4.0.

## Uncertainties

- OBIMD raw annotation files (`data.json`, `Main-character.json`) and rubbing images were not independently downloaded, so `OrderNumber`, `Label`, `SeatFont`, `Mark`, coordinates, `H1616` skipped numbering, and `H30695` single-box inspection were not externally re-verified.
- Schwartz's translation (`doi:10.1515/9781501505294`) was not inspected line by line against `hyz.tsv`, and Shan Yuchen's web page discussing `[nnkv7]` was not retrieved.
- Reproducing corpus counts does not prove how earlier ad-hoc scripts were implemented, and repeated/parallel inscriptions on the same piece are not independent evidence items.
