# Acceptance criteria (written before reading 751b's numbers/outputs/code)

Target: 751b claims every count/ranking in 4b8e reproduces (title: tq26t 23/26 first of 358; dedup and all variants reproduce).
I have read 4b8e's text (the numbers being verified) and 751b's header + 研究过程 (method only), not 751b's results, attachments or 4b8e's code/output.

Deterministic counts from corpus.json -> exact match required for every number.
Items:
1. tq26t prev-char: 在13 于6 往4 □3; 26 occ, 14 pieces, HD 21.
2. chars with >=20 occ (usage.py counting: every non-□ position) = 358; tq26t 23/26 rank 1; 2nd 𫻨 23/33, 3rd 兇 20/30; Wilson LB 0.710, rank 1 by LB.
3. excl damaged denominator: 23/23 rank 1 (check ties at 1.0).
4. 在/往 only: 17/26 rank1, 2nd 𫻨 12/33.
5. identical-inscription dedup: 22/25 rank1 (HD217).
6. thresholds 10/15/25 rank 1; >=30 tq26t excluded.
7. per-char dedup (reliability.py rule: first occ per line, one per piece, >=60% words alike) within 358: tq26t 14 rows, 11/14 rank1 (2nd 兇 16/26); 在/往 7/14 rank1 (2nd 𫻨 6/18).
8. dedup >=8 rows: 544 chars; tq26t, yo5h3 both 11/14 tied first; 在/往: only 休 8/13 higher, tq26t/yo5h3 7/14, 兮 4/8 tied second.
9. HD only: 21/21, rank1 of 84 chars (>=20 in HD), 2nd 𫻨 23/27.
10. controls: 河66/123 岳53/113 父79/161 商24/118 田28/133 王21/2708 牛1/526 伐6/367. yo5h3 15/19.
Confirm = all match (or differences traceable to stated ambiguity). Refute = core numbers (1,2) differ.
Then compare 751b's own extra claims (controls, 2 identical-dedup variants, etc.) item by item.
