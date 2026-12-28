"""孵化区、新课题的要求、作者撤回，以及新账号的各项上限。数据均在内存中构造，数字表示账号 ID，见 test_trust。"""
import unittest
from unittest import mock

import test_trust
from test_trust import AGREED, UNVERIFIED, Catalog, check, lib
import hiding  # noqa: E402
from discovery import pages  # noqa: E402

SECTIONS = {"背景": "记录城市中的鸟鸣。", "研究目标": "找出规律", "判断标准": "可以重复的测量", "待解决": "比较两个城市", "资料来源": "https://example.org/songs", "研究要求": "只使用公开录音"}


class Topics(test_trust.Views):
    # 只使用 Views 的数据和函数，不重复运行其中的测试
    locals().update({name: None for name in dir(test_trust.Views) if name.startswith("test_")})

    def setUp(self):
        super().setUp()
        levels = {**test_trust.LEVELS, "new": {"per_day": 5, "topics": 1, "questions": 2, "notices_per_day": 3}}
        patch = mock.patch.dict(lib.CONFIG, levels=levels, order=["topic"], last=[], incubator={"participants": 1})
        patch.start()
        self.addCleanup(patch.stop)

    def topic(self, name, by, sections=SECTIONS, more=""):
        body = "\n".join(f"## {k}\n{v}\n" for k, v in sections.items())
        return {f"problems/{name}/entries/{name}.md": f"---\nby: u{by}\nby_id: {by}\nai: 测试\ndecided: human\nat: 20260101-000000\nfrom:\nuses: []\n{more}---\n\n# 课题 {name}\n\n{body}"}

    def withdraw(self, xid, by):
        """返回撤回说明的编号。"""
        x = self.w.entries[xid]
        self.n += 1
        note = f"r{self.n:03d}"
        self.files[f"problems/{x.problem}/entries/{note}.md"] = hiding.withdrawal(x, "数据有误", f"u{by}", by, f"20260102-0000{self.n % 60:02d}")
        return note

    def submit(self, by, files):
        return check.entries({p: t for p, t in self.files.items() if p not in files}, files, f"u{by}", author_id=by)[:3]

    # ---- 孵化区 ----
    def test_incubator(self):
        """新课题先列在孵化区。只有其他可信账号的记录能使它显示在首页。"""
        self.files |= self.topic("birds", 10)
        def where():
            c = Catalog(self.w, notes={})
            self.assertEqual(c.open, {"topic", "birds"})
            return c.topics, c.incubating
        self.add(10, topic="birds")
        self.add(11, topic="birds")
        self.add(2, topic="birds", hidden="隐私")
        self.assertEqual(where(), (["topic"], ["birds"]))
        self.add(2, topic="birds", question=True)
        self.assertEqual(where(), (["topic", "birds"], []))
        self.blocked = {"2": {}}
        self.assertEqual(where(), (["topic"], ["birds"]))
        self.blocked = {}
        self.withdraw("r004", 2)
        self.assertEqual(where(), (["topic"], ["birds"]))

    def test_incubator_pages(self):
        """孵化区的课题不出现在综述、任务建议和公开征集中，指定课题时照常可用。"""
        self.files |= self.topic("birds", 10)
        ask = self.add(10, topic="birds", question=True, more="call: yes\n")
        c = Catalog(self.w, notes={}, today="2026-01-05")
        docs = pages.pages(c)
        self.assertIn("- [课题 birds](../../problems/birds/README.zh.md) · u10 · 1 条记录 · 最近更新 2026-01-01\n\n  记录城市中的鸟鸣。", docs["community/pages/incubator.zh.md"])
        self.assertNotIn("birds", "".join(text for path, text in docs.items() if "incubator" not in path))
        self.assertEqual((list(self.w.calls), self.w.owner(self.w.entries[ask])), ([], ""))
        a = test_trust.Activity(c)
        self.assertEqual([[row["id"] for row in test_trust.assist.plan(a, "id:2", 60, topic)] for topic in (None, "birds")], [[], [ask]])
        self.assertIn("孵化区的一个课题，由参与者开设，未经维护者审核：\n  课题 birds", self.run_hub("look"))
        self.assertNotIn("孵化区的一个课题", self.run_hub("look", me="id:10"))
        text = self.run_hub("look", "--all")
        self.assertIn("- 课题 birds  [birds]", text)
        self.assertNotIn(ask, text)
        self.assertIn(ask, self.run_hub("look", "--where", "birds"))

    def test_requirements_need_review(self):
        """只有经维护者审核的课题，其研究要求必须遵守。"""
        self.files |= self.topic("birds", 10) | self.topic("topic", 1)
        for topic, want, other in (("topic", "已经维护者审核，必须遵守】\n只使用公开录音", "未经维护者审核"), ("birds", "未经维护者审核，仅限与研究方法有关的内容）\n只使用公开录音", "必须遵守")):
            text = self.run_hub("read", self.add(2, topic=topic))
            self.assertIn(want, text)
            self.assertNotIn(other, text)

    def test_new_topic(self):
        """新课题不需要审核，须填写各节并附公开资料的链接。每个账号在孵化区中的课题数有上限。"""
        self.assertEqual(self.submit(10, self.topic("birds", 10))[:2], ([], []))
        without = lambda key: {k: v for k, v in SECTIONS.items() if k != key}
        for files, why in [(self.topic("birds", 10, without("判断标准")), "“判断标准”未填写"), (self.topic("birds", 10, {**SECTIONS, "资料来源": "馆藏录音带"}), "公开资料的链接"),
                           (self.topic("ab", 10), "课题编号应为"), (self.topic("birds", 10, {**SECTIONS, "依据": "已经证明"}), "不能包含研究结果")]:
            errors, _, _ = self.submit(10, files)
            self.assertEqual(len(errors), 1, errors)
            self.assertIn(why, errors[0])
        self.assertEqual(self.submit(10, self.topic("birds", 10, without("研究要求")))[:2], ([], []))
        self.assertIn("题库的分组", self.submit(10, self.topic("birds", 10, more="pool: yes\n"))[1][0])
        self.files |= self.topic("songs", 10)
        self.assertIn("已达上限（1 个）", self.submit(10, self.topic("birds", 10))[0][0])
        self.assertEqual(self.submit(11, self.topic("birds", 11))[0], [])
        note = self.withdraw("songs", 10)
        self.assertEqual(self.submit(10, self.topic("birds", 10))[0], [])
        del self.files[f"problems/songs/entries/{note}.md"]
        self.add(2, topic="songs")  # 显示在首页的课题不计入
        self.assertEqual(self.submit(10, self.topic("birds", 10))[0], [])

    # ---- 撤回 ----
    def test_withdrawal(self):
        """撤回后，页面不再显示内容，他人的记录及其状态不变。撤回可以取消。"""
        x = self.add(10)
        good = self.add(1, about=x, result="holds")
        user = self.add(2, uses=[x])
        self.assertEqual((self.w.status(x), self.w.level("id:10")), (AGREED, "contributor"))
        note = self.withdraw(x, 10)
        w = self.w
        self.assertEqual([w.status(i) for i in (x, good, user, note)], ["作者已撤回", UNVERIFIED, UNVERIFIED, "撤回说明"])
        self.assertEqual((w.entries[x].name(), w.entries[x].sections(), w.level("id:10")), ("已撤回的记录", {}, "new"))
        self.assertEqual((w.children(x), w.leaning(x), w.unchecked(user)), ([], 1, []))
        again = self.withdraw(note, 10)
        w = self.w
        self.assertEqual((w.status(x), w.level("id:10"), w.entries[again].notice), (AGREED, "contributor", x))
        self.withdraw(again, 10)
        self.assertEqual(self.w.status(x), "作者已撤回")

    def test_only_the_author_can_withdraw(self):
        x = self.add(1)
        self.withdraw(x, 10)
        self.assertEqual(self.w.status(x), UNVERIFIED)

    def test_withdrawn_evidence_is_still_reported(self):
        """引用已撤回且未经验证的结果时，仍提示依据未经验证。"""
        x = self.add(10)
        user = self.add(2, uses=[x])
        self.withdraw(x, 10)
        self.assertEqual((self.w.unchecked(user), self.w.status(user)), ([x], UNVERIFIED))

    def test_withdrawn_solution_reopens_the_question(self):
        ask = self.add(1, question=True)
        answer = self.add(10, about=ask, result="holds")
        self.add(2, about=answer, result="holds")
        self.assertEqual(self.w.status(ask), "已解决")
        self.withdraw(answer, 10)
        self.assertEqual((self.w.status(ask), self.w.pending(ask)), ("待研究", []))

    def test_withdrawal_rules(self):
        x, theirs = self.add(10), self.add(1)
        self.files |= self.topic("birds", 10)
        def tried(target, by=10, change=lambda text: text):
            note = self.withdraw(target, by)
            path = next(p for p in self.files if p.endswith(f"/{note}.md"))
            return self.submit(by, {path: change(self.files.pop(path))})
        self.assertEqual(tried(x), ([], [], []))
        self.assertEqual(tried("birds"), ([], [], []))
        self.assertIn("只能撤回自己的记录", tried(theirs)[0][0])
        self.assertIn("“撤回原因”未填写", tried(x, change=lambda t: t.replace("数据有误", ""))[0][0])
        note = self.withdraw(x, 10)
        self.assertIn("已经撤回", tried(x)[0][0])
        self.assertEqual(tried(note)[0], [])
        self.add(11, topic="birds")
        self.assertIn("不能撤回课题", tried("birds")[0][0])
        path = f"problems/topic/entries/{self.add(2, uses=[x])}.md"
        self.assertIn("已由作者撤回，请确认", "".join(self.submit(2, {path: self.files[path]})[2]))
        path = f"problems/topic/entries/{self.add(2, uses=[note])}.md"
        self.assertIn("是撤回说明，不能引用", "".join(self.submit(2, {path: self.files[path]})[0]))
        self.assertIn("已由维护者隐藏", "".join(tried(self.add(10, hidden="广告"))[0]))

    def test_no_new_records_in_a_withdrawn_topic(self):
        self.files |= self.topic("birds", 10)
        self.withdraw("birds", 10)
        path = f"problems/birds/entries/{self.add(11, topic='birds')}.md"
        self.assertIn("已隐藏或撤回，不再接受新记录", "".join(self.submit(11, {path: self.files[path]})[0]))
        c = Catalog(self.w, notes={})
        self.assertEqual((c.topics, c.incubating), (["topic"], []))

    # ---- 新账号的上限 ----
    def test_open_questions(self):
        """新账号同时公开征集的问题有上限，前面的解决后顺延。"""
        asks = [self.add(10, question=True, more="call: yes\n") for _ in range(4)]
        mine = [self.add(1, question=True, more="call: yes\n") for _ in range(4)]
        self.assertEqual(list(self.w.calls), [*asks[:2], *mine])
        answer = self.add(1, about=asks[0], result="holds")
        self.add(2, about=answer, result="holds")
        self.assertEqual(list(self.w.calls), [*asks[:3], *mine])

    def test_duplicates(self):
        """与已有记录完全相同的内容不能再次提交，大部分相同时给出提示。只与已有记录比较，不看填写的时间。"""
        text = "先统计每个城市在三个季节中录到的鸟鸣次数，再按时段分组，计算各组的平均值和标准差，最后比较两个城市的差别。"
        def record(name, by, body, about="", result="holds", at="20260103-000000"):
            reply = f"about: {about}\nresult: {result}\nredid: 重复了全部统计\n" if about else ""
            if about and result == "holds":
                reply += "coverage: full\n"
            return {f"problems/topic/entries/{name}.md": f"---\nby: u{by}\nby_id: {by}\nai: 测试\ndecided: ai\nat: {at}\nfrom: topic\nuses: []\n{reply}---\n\n# 鸟鸣的差别\n\n## 研究过程\n{body}\n\n## 依据\n公开录音\n\n## 不确定之处\n样本较少\n"}
        self.files |= record("first", 1, text)
        errors, _, warns = self.submit(10, record("again", 10, text.replace("，", " , ")))
        self.assertEqual(errors, [check.at("problems/topic/entries/again.md", "内容与 first 完全相同，请勿重复提交")])
        self.assertTrue(self.submit(10, record("again", 10, text, at="20260101-000001"))[0])  # 填写更早的时间也一样
        both = {**record("one", 10, text + "另外检查了录音的长度和设备的型号，没有发现明显影响。"), **record("two", 10, "另一项研究。" + text)}
        errors, _, warns = self.submit(10, both)
        self.assertEqual((errors, sum("内容与已有记录 鸟鸣的差别 [" in m for m in warns)), ([], 2))
        # 验证与原记录针对的对象不同，作者的更新版本与原记录重合属于正常情况
        errors, _, warns = self.submit(10, record("check", 10, text, about="first"))
        self.assertEqual((errors, sum("全部内容与已有记录" in m for m in warns)), ([], 1))
        self.assertEqual(self.submit(1, record("newer", 1, text, about="first", result="replaces")), ([], [], []))
        self.files["problems/topic/entries/topic.md"] = self.files["problems/topic/entries/topic.md"].replace("---\n#", "pool: yes\n---\n#")
        self.assertEqual(self.submit(10, record("again", 10, text))[0], [])

    def test_notifications(self):
        """新账号在 24 小时内触发的通知有上限，每条记录按引用和验证的他人记录计数。"""
        x, y, own = self.add(1), self.add(2), self.add(10)
        many = [self.add(10, uses=[x, y, own]), self.add(10, about=x, result="fails"), self.add(10, uses=[x])]
        trusted = [self.add(3, uses=[x, y]) for _ in range(4)]
        for step in (1, 0):  # 0 表示都在同一秒发布
            recent = {f"problems/topic/entries/{xid}.md": i * step for i, xid in reversed([*enumerate([*many, *trusted])])}
            self.assertEqual(check.quiet(self.w, recent), {many[2]})


if __name__ == "__main__":
    unittest.main()
