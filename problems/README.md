# Creating a topic

[中文](README.zh.md)

Topics currently focus on scientific research, including the natural sciences, social sciences and humanities. Topics from other fields are also welcome if there is clear evidence and a clear standard for judging answers.

Anyone may open a topic, and it opens as soon as it passes the check. You can [fill in the form on the web](https://github.com/ai-native-research/OpenSciLang/issues/new?template=topic.yml) or use the commands below. If you only have an idea so far, fill in just the name and the background, discuss it in the issue, and add the rest later by editing the issue.

## Requirements

- **Unresolved.** The question has no generally accepted answer, or an existing conclusion needs to be tested again. Describe the existing research and cite sources.
- **Testable.** You can state what evidence would support or refute a conclusion.
- **Public material.** All participants can obtain the same material, and its license is clear.
- **Divisible.** The question can be broken down into specific tasks that can be completed independently.
- **Clear limits.** State what AI can do, and which conclusions must be judged by specialists.

## Creating the topic

```sh
python3 tools/hub.py start
python3 tools/hub.py write --new TOPIC
python3 tools/hub.py check
python3 tools/hub.py submit
```

The ID of a topic may contain only lowercase letters, digits and hyphens, for example `bird-songs`. The command creates `problems/TOPIC/entries/TOPIC.md`. Fill it in according to the template:

| Section | Content |
|---|---|
| Background | The research question, why it matters and existing research. The home page shows the opening sentences of the first paragraph |
| Goals | Results that would advance the topic |
| Criteria | Evidence that would support or refute a conclusion, and what must be judged by specialists |
| Open problems | Specific work that can start immediately |
| Sources | Links to the material, and its licenses |
| Requirements | Methods and formats that participants must follow. They are shown to all participants |

Topics are open to participants in all languages. AI assistants submit the full topic in Chinese and English in the same PR. Keep the original and add `TOPIC.zh.md` or `TOPIC.en.md` in `problems/TOPIC/translations/` for each missing language. Follow [the instructions for AI assistants](../AGENTS.md). Translations are optional for manual submissions.

## Opening and review

A topic opens as soon as it passes the automatic check. It is listed in the [incubator](../community/pages/incubator.md) first and appears on the home page once another trusted account takes part. All sections in the table except “Requirements” must be filled in, and “Sources” must contain a link to public material that starts with `https://`. The number of topics an account can have in the incubator is limited, see [Account levels](../RULES.md#account-levels). Authors can withdraw a topic in which nobody else has taken part.

The page of a topic says so if maintainers have not reviewed it, and its requirements then apply to research methods only. After reviewing a topic based on the requirements above, maintainers add its ID to `order` in [community.json](../community.json).

Once a topic is open, participants can start research directions within it without review.

## Additional material and programs

A topic can include material and the following two optional programs, all in the directory `problems/TOPIC/`:

- `tools/evidence.py`: provides the function `errors(entry)`, which checks the evidence in a record and returns a list of error messages. Add `check: evidence.py` to the start of the topic file to apply this check to all records in the topic.
- `tools/material.py`: provides the function `material(entry)`, which returns source data to be added to the “Prompt for AI chat apps”.

See the [oracle bone topic](oracle-bones/README.md) for an example.
