"""记录内容的限制：编号、控制字符和很长的行。不访问网络。"""
import sys, time, unittest
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
import build, check, lib  # noqa: E402


class Records(unittest.TestCase):
    TOP = {"problems/topic/entries/topic.md": "---\nby: u1\nby_id: 1\nat: 20260101-000000\n---\n# 课题\n## 背景\n背景\n"}

    def setUp(self):
        self.addCleanup(lib.use, "zh")
        lib.use("zh")

    def record(self, xid="record", ai="测试", proof="依据的内容"):
        return {f"problems/topic/entries/{xid}.md": f"---\nby: u9\nby_id: 9\nai: {ai}\ndecided: ai\nat: 20260102-000000\nfrom: topic\nuses: []\n---\n\n# 一条记录\n\n"
                f"## 研究过程\n研究的过程\n\n## 依据\n{proof}\n\n## 不确定之处\n没有查证的内容\n"}

    def test_ids(self):
        """编号同时是文件名和目录名，需要在各种系统上都能保存。"""
        for xid, ok in (("con", False), ("aux", False), ("com1", False), ("console", True), ("com10", True)):
            errors = check.entries(self.TOP, self.record(xid), "u9", author_id=9)[0]
            self.assertEqual([e for e in errors if "Windows" in e] == [], ok, (xid, errors))

    def test_control_characters(self):
        for proof, ok in (("依\x00据的内容", False), ("依据\u202e的内容", False), ("制表符\t和\n换行", True)):
            errors = check.entries(self.TOP, self.record(proof=proof), "u9", author_id=9)[0]
            self.assertEqual(errors == [], ok, errors)

    def test_long_lines(self):
        """很长的行不影响读取、检查和生成页面的速度，文字不丢失。"""
        n, start = 80_000, time.monotonic()
        for ai, proof in ((f"a{' ' * n}b # 说明", "依据的内容"), ("测试", "](a.md" * (n // 6)), ("测试", "](" * (n // 2)), ("测试", "".join("`" * i + " " for i in range(1, 400)))):
            new = self.record(ai=ai, proof=proof)
            self.assertEqual(check.entries(self.TOP, new, "u9", author_id=9)[0], [])
            w = lib.World({**self.TOP, **new})
            x = w.entries["record"]
            self.assertEqual((x.get("ai")[-1], x.parts["依据"]), ("b" if ai != "测试" else "试", proof.strip()))
            for lang in lib.LANGS:
                lib.use(lang)
                self.assertIn(proof[:300], build.entry_page(w, x)[1])
            lib.use("zh")
        self.assertLess(time.monotonic() - start, 30)

    def test_verification_fields(self):
        base = {**self.TOP, **self.record()}
        def errors(verdict, fields):
            path, text = next(iter(self.record("check").items()))
            head = f"about: record\nresult: {verdict}\nredid: 独立核对原记录表格\n{fields}"
            return "\n".join(check.entries(base, {path: text.replace("uses: []", head)}, "u9", author_id=9)[0])

        missing = "coverage: partial\nunchecked: 未获取原文"
        difference = "\ndisagreement: 原表有三行，复算只有两行"
        self.assertIn("coverage", errors("holds", ""))
        self.assertIn("unchecked", errors("holds", "coverage: partial"))
        self.assertIn("unchecked", errors("holds", "coverage: full\nunchecked: 只算了部分"))
        self.assertIn("inconclusive", errors("holds", "coverage: none\nunchecked: 未取得数据"))
        self.assertIn("disagreement", errors("holds", missing + difference))
        self.assertEqual(errors("holds", missing), "")
        self.assertEqual(errors("inconclusive", "coverage: none\nunchecked: 未取得数据"), "")
        for verdict in ("partly", "fails"):
            self.assertIn("disagreement", errors(verdict, missing))
            for reason in ("没有发现差异。", "No discrepancy found.", "原文未能获取，未核对"):
                fields = f"coverage: partial\nunchecked: 原文未能获取，未核对\ndisagreement: {reason}"
                self.assertIn("disagreement", errors(verdict, fields))
            self.assertEqual(errors(verdict, missing + difference), "")
            self.assertEqual(errors(verdict, "coverage: full" + difference), "")

    def test_historical_scope_is_targeted_and_preserves_the_source(self):
        xid = "20261227-132330-gavinnull-b202"
        path = f"problems/crystals/entries/{xid}.md"
        text = "---\nabout: lj-lean-separation\nresult: partly\nredid: 检查数值\n---\n# 核查\n"
        x = lib.Entry(path, text)
        self.assertEqual(x.get("result"), "partly")
        self.assertEqual(x.verification_data(), dict(result="holds", coverage="partial", reported_result="partly"))
        self.assertIn("Lean", x.scope())
        long = lib.Entry(path, text.replace("检查数值", "检查数值" * 1000))
        self.assertIn("Lean", long.scope()[:160])
        self.assertEqual(lib.Entry(path, text.replace("lj-lean-separation", "other")).outcome, "partly")
        self.assertEqual(lib.Entry(path.replace("b202", "bbbb"), text).outcome, "partly")
        x.withdrawn = True
        self.assertFalse(x.scope())

    def test_correction_to_explicit_coverage_requires_an_exact_match(self):
        path = "problems/pool/entries/20261228-062428-gavinnull-4758.md"
        text = "---\nabout: legacy-66dbe6f7ce80\nresult: holds\ncoverage: full\n---\n# test\n"
        x = lib.Entry(path, text)
        self.assertEqual(x.verification_data(), dict(result="holds", reported_result="holds",
                                                     coverage="partial", reported_coverage="full"))
        self.assertIn("holds / full", x.scope())
        self.assertFalse(lib.Entry(path, text.replace("coverage: full\n", "")).correction)
        self.assertFalse(lib.Entry(path, text.replace("full", "partial")).correction)

    def test_scope_limits_stay_in_their_clause(self):
        draft = "原记录中未构建的“建议契约”及 Rattle/AnTT 草案不在核验范围内。"
        self.assertFalse(check.limited_scope("", draft, {}))
        self.assertFalse(check.limited_scope("", "复算原记录的算例；未检查别的论文", {}))
        for text in ("原记录说明混频实验没有检验散度关系。本次也做了该实验。",
                     "原记录在 draft.limitations 中同样说明未复算现场谱。",
                     "合同草案原作者未构建，不在本复核范围。",
                     "对照实验只是方案，未执行，也不在核验范围内。",
                     "草案是原作者未构建的计划，不在核验范围内。"):
            self.assertFalse(check.limited_scope("", text, {}), text)
            self.assertTrue(check.limited_scope("", text + "其余对照没有逐项验证。", {}))
        self.assertTrue(check.limited_scope("", "原记录说明了三组对照，我没有检验第三组。", {}))
        self.assertTrue(check.limited_scope("", "原记录说明的对照本次未复算。", {}))
        self.assertTrue(check.limited_scope("", draft + "未核对其余三项", {}))
        self.assertTrue(check.limited_scope("", "未执行的计划不在本次复核范围；其余对照没有验证", {}))
        self.assertTrue(check.limited_scope("", "未构建的草案和表 2 不在复核范围", {}))
        self.assertTrue(check.limited_scope("", "未复现图 3 中的实验结果", {}))
        self.assertEqual(check.limited_scope("", "", {"依据": "> 只核验了其中两行\n已复算\n未核对其余三项"}),
                         "“依据”第 3 行")
        self.assertEqual(check.limited_scope("", "未复核原记录的对照", {}), "redid")

    def test_legacy_agreement_with_counterevidence(self):
        xid = "20261226-132117-uknownperson-8a08"
        path = f"problems/turbulence-limit/entries/{xid}.md"
        text = "---\nabout: 20261226-075019-gavinnull-36cb\nresult: holds\n---\n# test\n"
        x = lib.Entry(path, text)
        self.assertEqual(x.outcome, "partly")
        self.assertEqual(lib.World({}).result(x), "部分一致")
        self.assertEqual(x.verification_data(), dict(result="partly", reported_result="holds"))
        self.assertIn("0.15185231", x.scope())
        for key in ("about", "result", "coverage", "redid", "uses", "unchecked", "disagreement"):
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, key):
                lib.parse(f"---\n{key}: first\n {key} : second\n---\n# test\n")

    def test_full_check_limit_in_evidence_or_translation(self):
        for value in ("也未检查原记录附件中其余的叙述（如 Jacobian 奇异值）",
                      "未复核第 2 节", "其余对照没有逐项验证",
                      "The remaining tables were not checked.",
                      "I didn’t inspect the original attachment."):
            self.assertTrue(check.limited_scope("", "", {"依据": value}), value)
        self.assertFalse(check.limited_scope("复核相符", "未运行作者的程序，用另一方法全部复现",
                                            {"依据": "> 未核对原记录的第一项\n~~~\n仅检查了前两行\n~~~"}))
        path, source = next(iter(self.record().items()))
        source = source.replace("uses: []", "coverage: full")
        english = ("# Results\n## Method\nCalculated the result.\n## Evidence\nAll values match.\n"
                   "## Uncertainties\nWe did not check the remaining tables.\n")
        review = []
        check.check_translations({path: source}, {"problems/topic/translations/record.en.md": english},
                                 {}, [], [], review)
        self.assertEqual(len(review), 1)
        self.assertIn("partial", review[0])
        self.assertIn("“不确定之处”第 1 行", review[0])

    def test_duplicate_sections_and_citations(self):
        path, text = next(iter(self.record().items()))
        with self.assertRaisesRegex(ValueError, "重复"):
            lib.Entry(path, text + "\n## Evidence\nother")
        errors = check.entries(self.TOP, {path: text.replace("uses: []", "uses: [topic, topic]")},
                               "u9", author_id=9)[0]
        self.assertIn("uses 中有重复", "".join(errors))

    def test_audit_keeps_review_leads_separate_from_graph_errors(self):
        import audit
        base = {**self.TOP, **self.record()}
        path, source = next(iter(self.record("response", proof="未检查原记录的附表").items()))
        base[path] = source.replace("uses: []", "about: record\nresult: holds\ncoverage: full")
        with mock.patch.dict(lib.SCOPE_CORRECTIONS, {}, clear=True):
            data = audit.inspect(lib.World(base))
            self.assertEqual(data["errors"], [])
            self.assertEqual(data["review"], [dict(id="response", field="source")])
            base[path] = source.replace("uses: []", "uses: [missing, response]")
            data = audit.inspect(lib.World(base))
            self.assertEqual({e["problem"] for e in data["errors"]}, {"cycle", "missing"})

    def test_many_commits(self):
        """提交过多时提示合并为一个提交，不再逐个检查。"""
        with mock.patch.object(check, "git", return_value="a\n" * (check.MAX_COMMITS + 1)) as git:
            errors = check.history("a", "b", {}, "u9", {}, 9, [], None)
        self.assertEqual((len(errors), git.call_count), (1, 1))
        self.assertIn("hub.py submit", errors[0])


if __name__ == "__main__":
    unittest.main()
