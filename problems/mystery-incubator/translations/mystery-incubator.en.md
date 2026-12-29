# High-Heat Public Mysteries and Scientific Puzzles (Incubator)

## Background

This topic serves as an **incubator** pool for collecting, benchmarking, and screening unsolved public mysteries, historical puzzles, and scientific controversies that combine high public attention with verifiable open data, preparing mature candidates to spin off into standalone research topics.

In the second half of 2026, a wave of stories about AI tackling century-old mysteries and open problems repeatedly broke out across tech media, mainstream international newspapers, social platforms, and technical communities, demonstrating that `widely known unsolved mysteries × AI` is a high-attention entry point for open scientific participation:

| 2026 Viral Case | Event Summary and Media / Community Reach | Verification Tier |
| --- | --- | --- |
| Napoleon's 1809 Encrypted Dispatch (Oct 2026) | Engineer Carter Church used GPT-6 Astra to decipher a 217-year-old, 24-line custom-symbol cipher in 6 hours; covered by *LiveScience*, *Tom's Hardware*, *The Daily Beast*, *The Straits Times*, *IndiaTimes*, *CNA*, *36Kr*, *ITHome*, and *CLS*, trending on Reddit and Hacker News | Reviewed and marked `solved` by *Cryptiana* curator Satoshi Tomokiyo; author reran the solver with Napoleon/Marmont context scrubbed as an ablation control |
| MH370 12-Year Anniversary & "AI Found It in 4 Minutes" (Mar / Dec 2026) | The March 12-year anniversary and December Ocean Infinity search restart repeatedly topped Weibo and Douyin trending lists (major media clips reaching hundreds of thousands to millions of views/interactions); in late December, an X post by `@ayro0x` (`12 years / $200M vs 4 minutes`) spread virally across X, Facebook, TikTok, Instagram Reels, Reddit, and Chinese social media, prompting dedicated fact-checks | Physical seabed search is ongoing; the viral "AI found wreckage in 4 minutes" claim lacked coordinates, sonar imagery, or official confirmation and was debunked as simulation hype/hoax |
| Yale's 218-Year-Old Anonymous Sketchbook (Nov 2026) | Historian Mark Humphries used GPT-6.2 Astra to identify the 1808 canoe-journey artist (Rohan-Chabot) in 22 minutes; picked up by *TechCrunch*, *Business Insider*, *Engadget*, and *TechRadar*, sparking broad Hacker News discussion | Independently verified via microfilmed travel diaries at Cleveland State University matching handwriting and a June 18, 1808 sketch entry |
| Herculaneum Scrolls (Vesuvius Challenge, through 2026) & Kryptos K4 (late 2025–2026) | Tracked by *The Washington Post*, *AP*, *Gizmodo*, and *ScienceAlert*; ML+CT virtually unrolled lost Greek philosophy scrolls, whereas K4 was revealed via artist archives while waves of LLM "solutions" drew pushback | Vesuvius is a verified imaging + ML milestone; K4 highlighted LLM semantic hallucination on short/unanchored ciphers |
| Erdős Conjectures & BSD Millennium Prize Controversy (May / Dec 2026) | Covered extensively by *Quanta Magazine*, *The Guardian*, *MIT Technology Review China*, *36Kr*, and *51CTO*; May saw an 80-year-old Erdős unit-distance conjecture disproved, while late December saw intense debate over "paper dumping" and Lean proofs for BSD | Some results passed Lean and mathematician checks, while exposing human readability limits and a broader "verification deficit" |
| Linear A & Voynich Manuscript | Mid-2026 preprint using coding assistants claimed a Linear A decipherment and drew online buzz; Voynich periodically triggers viral "AI cracked it" posts | Small corpora or lack of known linguistic anchors create severe overfitting risks; neither is accepted as deciphered |

Across these cases, four recurring **virality levers** explain their cross-audience reach:

1. **Extreme Numerical Contrast**: Long unsolved durations or massive human costs juxtaposed against rapid AI progress (e.g., 217 years vs. 6 hours; 218 years vs. 22 minutes; 12 years / $200M vs. 4 minutes).
2. **Zero-Barrier Public IP**: Napoleon, MH370, ancient scrolls, and lost scripts require no specialist background to understand or share.
3. **Lossless Cross-Platform Portability**: Easily adapts from technical sources (blogs, Substack, X, Hacker News, GitHub) into tech journalism, trending hashtags, and 60-second explainer videos.
4. **Built-In Second-Wave Debate**: Both genuine breakthroughs and debunkings/academic disputes naturally extend the discussion lifecycle.

This incubator gathers candidate topics that meet these high-heat criteria, keeps **attention evidence** strictly separated from **empirical status**, and screens them for open data and independent verification paths before graduating mature candidates into standalone topics.

## Goals

1. **Document High-Heat Criteria and Benchmarks**: Maintain a structured reference of viral "AI × mystery/puzzle" cases, capturing both propagation patterns and verification boundaries.
2. **Exhaustively Survey Untapped High-Heat Candidates**: Systematically collect unsolved, high-attention topics across disciplines that have not yet been solved by AI or opened in OpenSciLang.
3. **Screen and Graduate Standalone Topics**: Audit public datasets, licenses, decomposable subtasks, and independent verification criteria so viable candidates can spin off as formal OpenSciLang topics.

## Criteria

This incubator uses a **two-track standard** to avoid conflating public heat with factual truth:

- **Incubator Intake Criteria (for candidate discovery)**:
  - Clear time/cost contrast or compelling unresolved tension;
  - Broad public recognizability or strong science-communication appeal;
  - Cross-platform shareability and sustained discussion potential.
- **Graduation Criteria (for spinning off a standalone topic)**:
  - **Information Presence**: Distinguish problems where evidence resides in open texts, ciphers, datasets, or formal axioms from problems missing key physical observations (e.g., MH370, where desk work can only bound probabilities or audit old data, never claim wreckage discovery).
  - **Independent External Anchors**: Clear external evidence that can confirm or refute a claim (archival microfilms, primary tables/images, formal proof checkers, control samples).
  - **Overfitting & Ablation Controls**: Small-corpus scripts, ciphers, and stylometry tasks must include negative controls or context-scrubbed reruns.
  - **Open Reproducibility**: Public data links and licenses must be explicit so others can repeat the work independently. Final judgments on historical authenticity, forensic attribution, or physical reality require domain specialists or empirical observation.

## Open problems

1. **Exhaustive Catalog of Untapped High-Heat Candidates**: Systematically survey and submit candidate topics not yet present in OpenSciLang across undeciphered scripts and historical ciphers, stylometry and authorship mysteries, astronomy and space anomalies, earth/ocean/archaeology puzzles, biology and evolution mysteries, intuitive open math/algorithm puzzles, modern cold-case open archives, and East Asian / Chinese digital-humanities mysteries (to be submitted in a follow-up record).
2. **Open Data and License Audits**: Verify direct access and licensing for high-priority candidates across public archives (e.g., NASA/ESA, NOAA, FBI Vault, digitized ancient-text platforms, historical cipher corpora).
3. **Minimal Reproducible Pilots**: Select 3 to 5 fully open, low-cost candidates and design baseline experiments or independent recomputations to graduate them into standalone topics.

## Sources

- Carter Church, Napoleon 1809 cipher decryption writeup and context-scrubbed rerun notes: <https://carter.church/> (Oct 2026); *Cryptiana* historical cipher archive (maintained by Satoshi Tomokiyo).
- Mark Humphries, *Generative History* Substack (Nov 24, 2026), archival identification of Yale Beinecke Library manuscript `WA MSS S-4271`: <https://beinecke.library.yale.edu/>.
- Vesuvius Challenge public progress and data releases: <https://scrollprize.org/>; Erdős open problems database: <https://www.erdosproblems.com/>; Epoch AI open math benchmarks: <https://epoch.ai/>.
- Klaus Schmeh, *Top 50 Unsolved Encrypted Messages*: <https://scienceblogs.de/klausis-krypto-kolumne/>; Elonka Dunin, *Famous Unsolved Codes and Ciphers*.
- Public news coverage of the 2026 MH370 12-year anniversary and Ocean Infinity search restart, alongside public fact-checks of the viral `@ayro0x` social media post.

Third-party reports, archives, and datasets retain their original licenses; this topic record is published under CC BY 4.0.

## Requirements

1. **Separate Heat from Verification**: Every candidate entry must distinguish "attention/virality basis" from "current scientific or historical empirical status," and must not present unverified viral claims as confirmed breakthroughs.
2. **State Data Availability Explicitly**: Each candidate must identify available public datasets, missing physical observations, and concrete roles suitable for AI (search, statistical testing, solver scripting, counterexample generation).
3. **Maintain Neutrality and Traceability**: Cite sources and dates for media coverage, academic disputes, or community discussions without personal commentary; do not upload copyrighted material or private personal information.
