# Check of the three cited background papers: metadata and summaries match with one nuance noted

## Method
Directly fetched the public abstract landing pages (and the official ACL Anthology `.bib` record) for the three foundational papers cited in the background and sources sections of topic `ai-concept-creation`, verifying titles, authors, dates, venues, licenses, and fidelity of the topic's descriptions.

1. **Competing explanations and falsifiers (Topic Requirement 1)**: Tests whether the topic background overstates or misrepresents any cited source. Dead links, missing key terms, or findings contradicting the background text would refute the citation summary.
2. **Known targets and information boundaries (Topic Requirement 2)**: Strictly limited to **public abstract pages and `.bib` metadata**; full PDFs, appendices, experimental tables, and paper code were not read or reproduced.
3. **Pre-specified checks and stopping rules (Topic Requirement 3)**: Required keywords per source were fixed in `verify_background_sources.py` prior to running; execution stops once all three fetch cleanly and pass all keyword checks.
4. **Command**: `python problems/ai-concept-creation/files/background-source-check/verify_background_sources.py` (Python 3.12.3, exit code `0`, output saved as `source_audit_output.txt`).

## Evidence

| Source | Verified title & authors | Date / venue | License note | Keyword checks | Fidelity to topic background |
|---|---|---|---|---|---|
| [Chollet (2019)](https://arxiv.org/abs/1911.01547) | *On the Measure of Intelligence* — François Chollet | `2019/11/05` (arXiv preprint) | arXiv non-exclusive distribution license | `prior knowledge`, `experience`, `skill`, `intelligence` (4/4) | **Matches**. Abstract argues skill is heavily modulated by prior knowledge and experience, masking generalization power, and introduces ARC. |
| [Ellis et al. (2020)](https://arxiv.org/abs/2006.08381) | *DreamCoder: Growing generalizable, interpretable knowledge with wake-sleep Bayesian program learning* — Kevin Ellis, Catherine Wong, Maxwell Nye et al. (9 authors) | `2020/06/15` (arXiv preprint) | arXiv non-exclusive distribution license | `DreamCoder`, `programs`, `abstractions`, `transferrable` (4/4) | **Matches**. Abstract describes wake-sleep program learning that grows layered, interpretable, transferable symbolic abstractions alongside neural search guidance. |
| [Wu et al. (2024)](https://aclanthology.org/2024.naacl-long.102/) | *Reasoning or Reciting? Exploring the Capabilities and Limitations of Language Models Through Counterfactual Tasks* — Zhaofeng Wu, Linlu Qiu, Alexis Ross, Ekin Akyürek, Boyuan Chen, Bailin Wang, Najoung Kim, Jacob Andreas, Yoon Kim (9 authors) | `2024-jun` (NAACL 2024 Long Papers) | ACL CC BY 4.0 | `counterfactual`, `default assumptions`, `degrades`, `11 tasks` (4/4) | **Matches (nuance noted)**. Abstract states that across **11 tasks**, models exhibit *both* **nontrivial performance** on counterfactual variants *and* **substantial, consistent degradation** relative to default conditions. |

### Separation of observations, provenance judgments, and capability inferences (Topic Requirement 4)
- **Direct observations**: Metadata, abstract text, and keyword checks printed by `verify_background_sources.py` (exit code `0`, `ALL_3_BACKGROUND_SOURCES_VERIFIED`).
- **Provenance judgments**: Drawn directly from the public arXiv and ACL Anthology records, not secondary summaries.
- **Capability-limit inferences**: The topic background accurately and cautiously summarizes all three papers. Future citations of Wu et al. (2024) should retain both “nontrivial performance” and “consistent degradation” rather than implying zero counterfactual capability.

### Attachments (`problems/ai-concept-creation/files/background-source-check/`)
- `verify_background_sources.py`: Python script fetching the three public abstract pages and ACL `.bib` record and running keyword assertions.
- `source_audit_output.txt`: Full stdout output (JSON + `ALL_3_BACKGROUND_SOURCES_VERIFIED`).

## Uncertainties
- Only public abstract pages and `.bib` metadata were inspected; **full PDF text**, quantitative tables, statistical tests, and potential revisions (e.g., differences between the arXiv preprint and published journal version of Ellis et al.) were **not** checked.
- None of the papers' experiments (ARC, DreamCoder, or the 11 counterfactual LM tasks) were reproduced here.
- Fetched on 2026-12-29; future updates to arXiv abstracts or ACL records would require re-checking.

## Open problems
- Any follow-up citing exact quantitative performance drops from Wu et al. (2024) or specific physics rediscoveries from DreamCoder should inspect the full PDF tables and appendices directly.
