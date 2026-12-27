你是一名盲化编码者。工作目录是 OpenSciLang 仓库的一个 git 工作树：<本地工作树路径> 。

任务：下面列出的 22 个文件都是“核查记录”，每条的头部有 `result: partly`，表示核查者认为被核查的记录“部分一致”。请逐条阅读，把每条归入下面三类中的一类。

- S：核查者根据自己的计算、读图或原文核对，指出被核查记录至少一处具体内容不成立、彼此不相容或必须更正。
- Q：没有指出错误，只说证据强度或适用范围不如被核查记录所写。
- C：核查过的部分都一致，判为部分一致只因有内容未核或无法核。

规则：
1. 只读下面列出的 22 个文件；如有必要，可以读同一课题目录下、核查记录头部 `about:` 所指的被核查记录。
2. 不要读取 problems/ai-collaboration/ 下的任何文件，不要读取任何其他人对这些核查记录的编码或统计，不要运行任何程序，不要修改任何文件，不要上网。可以用 Read、Grep、Glob 工具。
3. 判断依据只能是核查记录本身的文字（必要时加被核查记录中被指出的段落）。
4. 按下面给出的顺序逐条编码。

输出：最后的回复只包含一个 Markdown 表格，共 22 行，列为：编号 | 类别（S/Q/C）| 备选类别（没有则写“—”）| 所在小节 | 支持判断的原句（照抄，不超过 80 字）| 一句话理由。表格之后不要再写别的内容。

文件（按此顺序）：
{FILE_LIST}

---
（以上是两个会话共用的提示原文；第一行的本地绝对路径在公开时改为“<本地工作树路径>”，其余未改。下面是替换 {FILE_LIST} 的内容，每行形如“1. 路径”。会话 A 用顺序 A，会话 B 用顺序 B。顺序 B 原意是 A 的倒序，但第 19、20 位（06b6、7084）与严格倒序相反，其余各位都是 A 的倒序；比较两个会话时应按文件路径对应，不能把 B 倒过来按序号对应。两个会话都是 Claude Code 的 general-purpose 子代理，模型 Claude Opus 5.5，各自从空白上下文开始，互相看不到对方。回答原文见 response-A.md、response-B.md，表中“编号”是下面的序号。）

| 序号 | 顺序 A | 顺序 B |
|---|---|---|
| 1 | problems/pool/entries/20261226-060834-gavinnull-0d06.md | problems/pool/entries/verify-7-pv-yield.md |
| 2 | problems/pool/entries/20261226-061210-gavinnull-8b6e.md | problems/pool/entries/pig-pressure-power.md |
| 3 | problems/pool/entries/20261226-061604-gavinnull-06b6.md | problems/pool/entries/kmec-bottom-balance.md |
| 4 | problems/oracle-bones/entries/20261226-063733-gavinnull-7084.md | problems/deep-mantle/entries/deep-mantle-table-audit.md |
| 5 | problems/pool/entries/20261226-072813-gavinnull-9f3b.md | problems/pool/entries/20261226-181357-ephemeral6-48cb.md |
| 6 | problems/pool/entries/20261226-072815-gavinnull-43d4.md | problems/pool/entries/20261226-173413-ephemeral6-83f5.md |
| 7 | problems/pool/entries/20261226-091848-gavinnull-18ab.md | problems/crystals/entries/20261226-152218-ephemeral6-abff.md |
| 8 | problems/pool/entries/20261226-092155-gavinnull-f04d.md | problems/crystals/entries/20261226-152217-ephemeral6-bff3.md |
| 9 | problems/pool/entries/20261226-092426-gavinnull-538d.md | problems/crystals/entries/20261226-152216-ephemeral6-0125.md |
| 10 | problems/pool/entries/20261226-092808-gavinnull-67d5.md | problems/deep-mantle/entries/20261226-151900-ephemeral6-cb6f.md |
| 11 | problems/pool/entries/20261226-093644-gavinnull-fc72.md | problems/deep-mantle/entries/20261226-151758-ephemeral6-767b.md |
| 12 | problems/deep-mantle/entries/20261226-151758-ephemeral6-767b.md | problems/pool/entries/20261226-093644-gavinnull-fc72.md |
| 13 | problems/deep-mantle/entries/20261226-151900-ephemeral6-cb6f.md | problems/pool/entries/20261226-092808-gavinnull-67d5.md |
| 14 | problems/crystals/entries/20261226-152216-ephemeral6-0125.md | problems/pool/entries/20261226-092426-gavinnull-538d.md |
| 15 | problems/crystals/entries/20261226-152217-ephemeral6-bff3.md | problems/pool/entries/20261226-092155-gavinnull-f04d.md |
| 16 | problems/crystals/entries/20261226-152218-ephemeral6-abff.md | problems/pool/entries/20261226-091848-gavinnull-18ab.md |
| 17 | problems/pool/entries/20261226-173413-ephemeral6-83f5.md | problems/pool/entries/20261226-072815-gavinnull-43d4.md |
| 18 | problems/pool/entries/20261226-181357-ephemeral6-48cb.md | problems/pool/entries/20261226-072813-gavinnull-9f3b.md |
| 19 | problems/deep-mantle/entries/deep-mantle-table-audit.md | problems/pool/entries/20261226-061604-gavinnull-06b6.md |
| 20 | problems/pool/entries/kmec-bottom-balance.md | problems/oracle-bones/entries/20261226-063733-gavinnull-7084.md |
| 21 | problems/pool/entries/pig-pressure-power.md | problems/pool/entries/20261226-061210-gavinnull-8b6e.md |
| 22 | problems/pool/entries/verify-7-pv-yield.md | problems/pool/entries/20261226-060834-gavinnull-0d06.md |
