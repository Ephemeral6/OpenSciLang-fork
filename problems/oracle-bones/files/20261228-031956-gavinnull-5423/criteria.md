# Acceptance criteria (written before own computation; d28d text already seen via hub read, attachments NOT read)
Claim under test (d28d): (A) corpus counts of 7de1 reproduce; (B) boxes rebuilt from OBIMD data.json match zhou-bu-rong boxes.tsv row-for-row (62 rows: 60 帚好 + 2 帚不, identical coords); (C) Zhang 2022 quotes (pp.171-173,176,178,180,181,194) accurate; (D) 帚其 extra examples H32896/H32897.
Confirm A: exact integer equality for: 帚 178 occurrences / 165 pieces; 帚好 60; 帚不 = {H2835,H7007}; 不戎={H7007,H7760}; 戎于={H7007,H7008}; 弗戎={H6996,H7008}; 勿戎={H6890,H6891,H7756}; 戎不={H7003}; four-cell table; 5 帚X不Y combos; quoted texts verbatim. Any integer mismatch => discrepancy (partly/fails depending on materiality).
Confirm B: independent rebuild yields 62 rows with same piece/line/pos and identical box coordinates (tolerance 0 px). H7007 帚 175,103,41,119 / 不 174,229,45,102. Mismatch in any row => discrepancy; inability to obtain data.json => partly (could not check).
Confirm C: page-image reading of quoted examples matches verbatim (modulo traditional/simplified and punctuation). If PDF unreachable => partly (could not check C).
Refute: core counts differ or boxes differ materially.
