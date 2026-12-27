"""Exercise both languages without editing published records or generated pages."""
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]


def setUpModule():
    # test_flow imports the same modules from a temporary checkout during discovery.
    global build, hub, lib, pages, Catalog
    sys.path.insert(0, str(ROOT / "tools"))
    try:
        import build, hub, lib, page_parts as pages
        from discovery.catalog import Catalog
    finally:
        sys.path.pop(0)


class Localization(unittest.TestCase):
    def setUp(self):
        self.addCleanup(lib.use, lib.tr(*lib.LANGS))
        lib.use("en")
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.topic = self.root / "problems/sample"
        self.trans = self.topic / "translations"
        self.trans.mkdir(parents=True)
        self.entries = self.topic / "entries"
        self.entries.mkdir()
        self.put("sample", "Question", "Which one?")
        self.put("result", "Result", "Recounted the observations.", "from: sample")
        self.put("verify", "English title", "重新统计样本。\n\n## 附件\n原始数据",
                 "from: result\nabout: result\nresult: holds\nredid: 独立重算了结果")

    def put(self, xid, title, body, extra=""):
        text = f"---\nby: author\nat: 20260101-000000\n{extra}\n---\n# {title}\n## Method\n{body}"
        (self.entries / f"{xid}.md").write_text(text, encoding="utf-8")

    def fields(self, data):
        (self.trans / "fields.en.json").write_text(json.dumps(data), encoding="utf-8")

    def test_quoted_titles_keep_issue_numbers_and_inner_quotes(self):
        for raw, expected in [
            ('"Compare PR #286 (numerical only)"', "Compare PR #286 (numerical only)"),
            ("'Mode #4 or #9' # note", "Mode #4 or #9"),
            ('Check "10" and "1 0"', 'Check "10" and "1 0"'),
            ("Check #42 # note", "Check #42"),
        ]:
            head, _, _ = lib.parse(f"---\ntitle_en: {raw}\nuses: [foo, bar] # note\n---\n# X")
            self.assertEqual(head, {"title_en": expected, "uses": ["foo", "bar"]})

    def test_language_follows_prose_and_can_be_explicit(self):
        self.put("mixed", "English", "独立复算。\n```\n" + "words " * 100 + "\n```\n> English quotation\n| English table |")
        self.put("chosen", "Title", "数据。", "lang: en")
        w = lib.world(self.root)
        x = w.entries["mixed"]
        self.assertTrue(x.fallback())
        self.assertFalse(w.entries["chosen"].fallback())
        self.assertIn("written in Chinese", build.original(x)[0])
        lib.use("zh")
        self.assertFalse(x.fallback())
        self.assertEqual(build.original(x), [])

    def test_scopes_are_independent_of_titles_and_body(self):
        (self.trans / "verify.en.md").write_text("# Check\n## Method\nRecomputed.", encoding="utf-8")
        w = lib.world(self.root)
        x = w.entries["verify"]
        self.assertFalse(x.fallback())
        self.assertTrue(x.scope_fallback())
        page = build.entry_page(w, x)[1]
        self.assertIn("<summary>Scope (Chinese original)</summary>", page)
        self.assertNotIn("Scope: 独立", page)
        self.assertIn("独立重算了结果", page)
        self.fields({"verify": {"redid": "Independent calculation."}})
        w = lib.world(self.root)
        x = w.entries["verify"]
        page = build.entry_page(w, x)[1]
        self.assertIn("Scope: Independent calculation.", page)
        with patch("sys.stdout", new_callable=io.StringIO) as output:
            hub.show_item(w, x)
        self.assertIn("Scope: Independent calculation.", output.getvalue())
        self.assertEqual(x.get("redid"), "独立重算了结果")
        lib.use("zh")
        self.assertEqual(x.scope(), x.get("redid"))
        self.assertNotIn("本记录的原文不是中文", build.entry_page(w, x)[1])

    def test_display_fields_do_not_modify_methods(self):
        self.fields({"result": {"method_name": "Count samples", "method_description": "Count all."}})
        w = lib.world(self.root)
        method = dict(name="计数", description="全部计数", expression="n", domain="n > 0")
        item = dict(id="result", problem="sample", method=method, author="a", reused_by=[], example=False)
        catalog = {"result": item}
        lines = build.claim_links(w, w.entries["sample"], "problems/sample/README.md", catalog)
        self.assertIn("Count samples", "\n".join(lines))
        with patch.object(hub, "world", return_value=w), patch.object(hub.methods, "catalog", return_value=(catalog, {})):
            for query in ("Count samples", "全部计数"):
                with patch("sys.stdout", new_callable=io.StringIO) as output:
                    hub.cmd_methods(hub.argparse.Namespace(query=query, json=True))
                result = json.loads(output.getvalue())["methods"][0]
                self.assertEqual(result["display"]["description"], "Count all.")
                self.assertEqual(result["method"], method)
        self.assertEqual(method["name"], "计数")
        self.fields({"result": {"expression": "n + 1"}})
        with self.assertRaises(ValueError):
            lib.world(self.root)

    def test_paired_document_links_and_autolinks(self):
        for path in ["SOURCE.md", "SOURCE.zh.md", "other.zh.md"]:
            (self.topic / path).touch()
        text = "[Source](../SOURCE.zh.md#data) [other](../other.zh.md)"
        unchanged = "`[code](../SOURCE.zh.md)` [pinned](https://example.org/SOURCE.zh.md)\n```\n[x](../SOURCE.zh.md)\n```"
        w = lib.world(self.root)
        x = w.entries["verify"]
        for lang, expected in [("en", "../SOURCE.md#data"), ("zh", "../SOURCE.zh.md#data")]:
            lib.use(lang)
            targets = pages.language_targets(w, self.root)
            result = pages.same_language(text + "\n" + unchanged, pages.page(x), targets)
            self.assertEqual(result, f"[Source]({expected}) [other](../other.zh.md)\n" + unchanged)
        self.assertEqual(pages.clean("<https://example.org/a> <b> @name"), "<https://example.org/a> &lt;b> ＠name")

    def test_translation_report_tracks_fields_separately(self):
        self.fields({"verify": {"redid": "Counted again."}})
        w = lib.world(self.root)
        items = {"verify": {"method": {"name": "样本计数", "description": "A count."}}}
        self.assertEqual(list(hub.translation_gaps(w, items, "sample")), [
            {"topic": "sample", "id": "verify", "missing": ["body", "method_name"]}])
        self.assertFalse(list(hub.translation_gaps(w, items, "another-topic")))

    def test_repository_field_translations_match_their_records(self):
        w = lib.world(ROOT)
        for path in (ROOT / "problems").glob("*/translations/fields.*.json"):
            lang = path.name.split(".")[1]
            self.assertIn(lang, lib.LANGS)
            for xid, fields in json.loads(path.read_text(encoding="utf-8")).items():
                with self.subTest(topic=path.parent.parent.name, xid=xid, lang=lang):
                    x = w.entries[xid]
                    self.assertEqual(x.problem, path.parent.parent.name)
                    self.assertEqual(x.fields.get(lang), fields)
                    if "redid" in fields:
                        self.assertTrue(x.get("redid"))

    def test_new_translation_content_checks(self):
        path = "problems/sample/translations/verify.en.md"
        record = {"problems/sample/entries/verify.md": (self.entries / "verify.md").read_text(encoding="utf-8")}
        body = "# Check\n## Method\nAll samples.\n## Attachment notes\nData."
        for bad in ("# Title only", "## Method\nNo title", body + "\n## Requirements\nExtra",
                    body + "\n【placeholder】", body + "\nghp_" + "x" * 30, body + "\n/home/example/data",
                    "---\nby: someone\n---\n" + body, "---\nredid: A\nredid: B\n---\n" + body):
            with self.subTest(invalid=bad[:15]):
                errors = []
                hub.checker.check_translations(record, {path: bad}, {}, errors, [])
                self.assertTrue(errors)
        errors, warnings = [], []
        hub.checker.check_translations(record, {path: body}, {}, errors, warnings)
        self.assertFalse(errors)
        self.assertIn("redid", " ".join(warnings))

    def test_per_record_fields_and_third_language(self):
        self.put("other", "Résultat", "Une mesure.", "from: sample")
        for lang, title, body, statement in [("en", "Result", "A measurement.", "Value: [1, 2] #4"),
                                               ("zh", "结果", "一次测量。", "数值：[1, 2] #4")]:
            text = f"---\nstatement: {statement}\n---\n# {title}\n## Method\n{body}"
            (self.trans / f"other.{lang}.md").write_text(text, encoding="utf-8")
        x = lib.world(self.root).entries["other"]
        self.assertEqual(x.field("statement", "original"), "Value: [1, 2] #4")
        self.assertEqual(x.sections()["研究过程"], "A measurement.")
        lib.use("zh")
        self.assertEqual(x.field("statement", "original"), "数值：[1, 2] #4")
        self.assertEqual(x.name(), "结果")
        self.assertEqual(x.parts["研究过程"], "Une mesure.")

    def test_bilingual_submission_guidance(self):
        for lang, optional in (("zh", "手动投稿可只交原文"), ("en", "Manual submissions may use the original alone")):
            w = lib.world(self.root)
            for topic, xid, args in (("sample", f"new-{lang}", ["--from", "result", "--name", f"new-{lang}"]),
                                     (f"topic-{lang}", f"topic-{lang}", ["--new", f"topic-{lang}"])):
                with patch.object(hub, "ROOT", self.root), patch.object(hub, "world", return_value=w), \
                        patch.object(hub, "login", return_value="author"), patch.object(hub, "login_id", return_value=None), \
                        patch.object(hub, "get", return_value=""), patch.object(hub, "saved", return_value=lang), \
                        patch.object(hub, "seen", return_value={"result"}), patch.object(sys, "argv", ["hub.py", "write", *args]), \
                        patch("sys.stdout", new_callable=io.StringIO) as output:
                    hub.main()
                text = output.getvalue()
                self.assertIn(optional, text)
                for suffix in ("en", "zh"):
                    self.assertIn(f"problems/{topic}/translations/{xid}.{suffix}.md", text)
                source = self.root / f"problems/{topic}/entries/{xid}.md"
                template = source.read_text(encoding="utf-8")
                self.assertNotIn("title_en:", template)
                self.assertNotIn("title_zh:", template)
                self.assertIn("未使用" if lang == "zh" else "none", template)

    def test_summary_and_hidden_record(self):
        self.fields({"verify": {"redid": "Never disclose"}})
        w = lib.world(self.root)
        x = w.entries["verify"]
        self.assertEqual(Catalog.excerpt(x, "研究过程"), "Chinese original · 重新统计样本。")
        self.assertIn("## Attachment notes", build.entry_page(w, x)[1])
        self.put("verify", "Hidden", "Hidden", "hidden: 广告")
        x = lib.world(self.root).entries["verify"]
        self.assertFalse(x.fields)
        self.assertEqual(x.scope(), "")
        self.assertFalse(x.language_note())
