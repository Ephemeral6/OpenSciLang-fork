# Living research reviews

[中文](topic-reviews.zh.md) · [Listed topics](../community/pages/index.md) · [Review rules](../RULES.md)

Open a topic guide or the journal overview to see the goal, results, disputes, gaps, stalled attempts and a suggested next step. Each example links to the source. Reviews excerpt public records without executing attachments, calling a model or changing verdicts.

## Read locally

Run from the repository root. Commands read the current checkout and do not fetch updates.

```sh
python tools/hub.py discover review --lang en
python tools/hub.py discover review --topic oracle-bones --lang en
python tools/hub.py discover review --topic crystals --lang en --json
```

Without `--topic`, the command returns all listed topics as a JSON array when requested. With a topic ID, it returns a single object. No topic registration is needed. Incubating topics have reviews only in the [incubator](../community/pages/incubator.md) and by explicit ID. Once listed under the community rules, they join the overview and journal on the next build. Hidden, archived, withdrawn and superseded records are excluded. The pool has no separate review. Paper checking follows the catalog's existing inclusion rules.

The existing page refresh workflow generates bilingual guides when records change on main. Journal builds use the same snapshot logic. The live site keeps its [existing deployment procedure](site/README.md). Dates identify the latest public record. Changes to review rules can also affect counts.

## Counts and examples

- Results count current versions, including candidate answers. Checks, checks of checks, inconclusive attempts and questions do not count as additional findings. An answer by itself cannot settle a question.
- Disputed results and those with flagged or withdrawn evidence are set aside. Other results are grouped by full agreement, agreement on a subset or lack of a counted check. The groups are mutually exclusive. A check is highlighted only if it counts toward its target's status. Open the source to read its full limitations.
- The first example favours full agreement, then partial coverage, then unchecked results. Within each group the latest record wins. Further examples cover recent findings and checks, affected evidence, attempts and open questions, avoiding repeated results. This selection reflects status and recency. It cannot establish scientific importance or field-wide consensus.
- The next step prioritises active disputes, gaps and unchecked results, followed by open questions and stalled attempts. Empty topics retain their goals. The journal reuses the shared progress and feedback links when present or links to a record or topic tasks.
- [Crystallization](crystal-review.md) retains its scope-specific numerical analysis and its existing JSON fields for bounds, ceilings and sources. Other topics do not infer comparable quantities from titles. Reviews do not adjudicate breakthroughs.
