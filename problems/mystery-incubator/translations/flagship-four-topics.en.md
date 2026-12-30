# Four Flagship Incubation Tracks: Ancient Scripts, Voynich Manuscript, Monarch Butterfly Migration, and Humpback Whale Song

## Method

1. **Final Selection by Reach and Open-Data Readiness**: From the 29 human-curated items in `curated-shortlist-29`, selected 4 flagship incubation tracks maximizing the intersection of global/Chinese public curiosity, AI multimodal vision/reasoning/scientific-computing depth, and immediate open-data accessibility: undeciphered ancient scripts (Proto-Elamite / Indus / Linear A), the Voynich Manuscript, Monarch butterfly multi-generational migration, and humpback whale song cultural transmission.
2. **Public Dataset Volume & Access Audit**: Verified concrete dataset sizes, formats, and public download endpoints across CDLI, open Indus corpora on GitHub, SigLA, Yale Beinecke IIIF & EVA repositories, GBIF / Monarch Watch / Journey North / NCBI GenBank, and NOAA SanctSound's anonymous Google Cloud Storage bucket, confirming ample open data with no paywall barriers across all four tracks.
3. **Reproducible Pilot Design**: Defined the core scientific question, open data foundation, AI workflow, and independent verification criteria for each of the four tracks.

## Evidence

### Track 1: Lost Ancient Scripts (Proto-Elamite / Indus Script / Cretan Linear A)

- **Background & Core Mystery**: Spanning 3,500–5,000 years ago, thousands of tablets and seals from humanity's earliest civilizations remain unread. Over 80% of Proto-Elamite tablets (~5,000 BP, Iran) are administrative/agricultural ledgers encoding lost mixed-base arithmetic; the Indus Script (~4,500 BP) is the sole unread script among the four major ancient civilizations, with debate over whether it encodes spoken language or non-linguistic emblems; Cretan Linear A (~3,500 BP) remains undeciphered despite Linear B's 1952 decipherment, and triggered intense 2026 debate following an independent AI decipherment preprint.
- **Open Data Foundation**:
  - Proto-Elamite: CDLI (<https://cdli.earth/>) hosts **1,600–1,900** high-res tablet photos, line drawings, and transliterations;
  - Indus Script: Open GitHub corpora (e.g., `field-cady/indus_valley_script_corpus`) compile **5,000–5,445** inscriptions across 81 sites (400–715 signs);
  - Linear A: SigLA (<https://sigla.phis.me/>) catalogs **~1,427–1,500** inscriptions and 150–200 signs.
- **AI Workflow**: (1) Visual glyph segmentation and allograph clustering; (2) integer constraint solving on Proto-Elamite mixed-base ledgers (finding base mappings where obverse line items sum to reverse totals); (3) Indus conditional-entropy/syntax tests and **shuffled null-model negative controls** auditing 2026 Linear A AI decipherment claims.
- **First-Stage Deliverables & Verification**: Open allograph clustering tables, Proto-Elamite ledger-balancing solver scripts (arithmetic balance provides objective verification), and a reproducible Linear A permutation-control audit.

### Track 2: The Voynich Manuscript — A 600-Year-Old Unread Codex

- **Background & Core Mystery**: Held at Yale's Beinecke Library (MS 408), this 15th-century 240-page vellum codex features unknown flora, bathing figures in green plumbing, and enigmatic astronomical diagrams alongside ~191,500 fluent handwritten glyphs. It obeys several statistical properties of natural language (e.g., Zipf's law) yet maps to no known language family, while attracting recurring unverified "AI decipherment" claims.
- **Open Data Foundation**:
  - High-Res Imagery: Public-domain scans of all **225–240 folios** via Yale Beinecke's standard **IIIF API**;
  - Standard Transcriptions: Canonical IVTFF/EVA files at <https://www.voynich.nu/> (`IT2a-n`, `ZL3b-n`) and Hugging Face mirrors (`seancollins/voynich-eva-stats`), covering **~191,545 characters and ~37,025 words**.
- **AI Workflow**: Explicitly **rejects unanchored freeform translation**, focusing on (1) visual multi-scribe handwriting clustering across all 240 pages; (2) multimodal mutual-information alignment between visual tags (botanical/astronomical/biological/pharmaceutical motifs) and adjacent word frequencies; (3) an open **"AI Voynich Hallucination Benchmark"** quantifying overfitting rates of claimed decipherments on randomized null corpora.
- **First-Stage Deliverables & Verification**: Full-manuscript scribe-clustering map, image-text mutual-information lexicon, and open anti-hallucination benchmark scripts reproducible bit-for-bit on the same EVA and IIIF inputs.

### Track 3: Monarch Butterfly Multi-Generational Migration — A Genetic 4,000-km GPS

- **Background & Core Mystery**: Every autumn, millions of eastern North American monarch butterflies fly ~4,000 km from Canada to tiny oyamel fir forests in central Mexico; each spring, the return north is completed across **3–4 successive generations**, meaning the butterflies reaching Canada have never seen the destination. How inherited sun-compass, geomagnetic, wind-drift, and genetic mechanisms interact under climate change remains an active scientific frontier.
- **Open Data Foundation**:
  - Spatio-Temporal Occurrences: **~363,582** GBIF occurrence records (Darwin Core) plus **20+ years** of spring/fall migration waves from Journey North;
  - Individual Trajectories: **15,000+** Monarch Watch wing-tag release-recovery pairs linking US/Canada origins to Mexican overwintering sites;
  - Genomics & Environmental Fields: Complete NCBI GenBank reference genome (**~273 Mb**, ~16,866 protein-coding genes) and migratory vs. non-migratory resequencing datasets, paired with open NOAA wind fields and IGRF geomagnetic maps.
- **AI Workflow**: (1) Overlay 15,000+ real tag-recovery vectors onto historical wind and geomagnetic fields to quantitatively compare time-compensated sun-compass, magnetic inclination, and wind-drift dynamics; (2) audit 20-year spring arrival shifts against temperature and milkweed phenology; (3) reproduce selection-signal screens between migratory and resident genomes.
- **First-Stage Deliverables & Verification**: Trajectory navigation residual comparisons across 15k+ recoveries, 20-year climate-shift heatmaps, and open bioinformatics replication scripts.

### Track 4: Humpback Whale Song — Cross-Ocean Cultural "Hit Charts"

- **Background & Core Mystery**: Male humpback whales sing complex, multi-minute structured songs that undergo dramatic **cross-ocean cultural transmission**: every 1–2 years, a new song originating off eastern Australia sweeps thousands of kilometers eastward across the South Pacific, replacing the previous song population-wide. Whether these hierarchical vocalizations follow human-like statistical syntax and compression laws remains an active bioacoustics frontier.
- **Open Data Foundation**:
  - Raw Audio: NOAA-Navy **SanctSound** continuous underwater recordings (`.wav/.flac`, 30 U.S. National Marine Sanctuaries, 2018–2021) hosted publicly on Google Cloud Storage at `gs://noaa-passive-bioacoustic/sanctsound/` (**anonymous download, no account required**);
  - Pre-Annotated Products: NOAA NCEI (<https://www.ncei.noaa.gov/maps/passive_acoustic_data/>) provides Google AI-derived hourly and 30-second humpback presence CSVs for targeted extraction of high-SNR song windows.
- **AI Workflow**: (1) Extract high-SNR song segments and apply spectrogram visual segmentation to discretize continuous audio into unit-phrase-theme sequences; (2) compute **Zipf distributions, Menzerath-Altmann law, Lempel-Ziv compressibility, and higher-order Markov entropy** against human language, birdsong, and random baselines; (3) track 2018–2021 syllable-cluster drift across Pacific stations (e.g., Hawaii vs. Monterey Bay).
- **First-Stage Deliverables & Verification**: Open SanctSound extraction and spectrogram-segmentation pipeline, whale-song vs. human-language Zipf/compressibility comparisons, and cross-site annual drift maps citing exact GCS filenames and timestamps for bit-exact replication.

## Uncertainties

1. **Pilot Computation Not Yet Executed**: This record completes dataset-volume verification and research design, but has not yet downloaded raw audio/imagery/tables to produce initial numerical results; all four tracks remain at the incubation-design stage.
2. **Interpretation Guardrails for Scripts & Voynich**: Except for Proto-Elamite arithmetic ledger checks, Track 1 and Track 2 lack bilingual anchors; statistical and visual patterns must never be overstated as full linguistic decipherments and require permutation controls and domain-specialist review.

## Open problems

1. **Run First Reproducible Baseline Pilot**: Start with the most directly scriptable open datasets—**Voynich Manuscript (EVA + IIIF)** or **Humpback Whale Song (SanctSound GCS)**—to produce an initial open-code baseline and graduate it into a standalone topic under `problems/README.md`.
2. **Advance Monarch & Ancient Script Pilots**: Ingest GBIF/Monarch Watch tag-recovery data and CDLI/GitHub script corpora to verify redistribution licenses and build initial baseline scripts.
