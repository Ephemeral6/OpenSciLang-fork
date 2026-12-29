"""Produce deidentified prompts for the fixed menus. Does not contact models."""
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import secrets
import sys
from menu import read

START = """你是独立答题者，只使用本消息。不调用任何工具、计算器或子智能体，不读文件、项目、网络或历史会话。不需要解释，不输出思考过程。答卷将用于公开匿名研究。

每个世界是由 A、B、C 组成的所有长8的串。给出三对可在任意位置双向替换的连续短串。表写成方向和三个数字串，例如 L 01 10 01。三个数字串分别对应 A、B、C，长度就是状态数。从状态 j 读到某字母就到达相应数字串下标 j 的数字（从0计）。L 从左往右读，R 从右往左读。对每个起始状态，两侧短串按指定方向单独读完的终态必须相同，三对都满足才是合格表。一个整串的标签是从所有起始状态各读一次所得终态向量。

旧方法给不能移动的每个串单独标签，其余共用初始标签，再附上所有合格的2和3状态表（两个方向）及本题列明的现成表的标签。一道题的得分是旧标签相同的全部有序串对（含自身）中，被你所选任一表分开的比例，分开指终态向量不同。一张不合格表使该题得零分。每题可从本题菜单中选0至2个不同编号，不可自行造表，目标是四题等权平均分尽量高。编号在每题内从1开始。"""
END = """仅返回严格 JSON，例如 {"pick":[[1,2],[3],[],[2,4]],"cells":0}。pick 为按题序排列的四个编号列表，cells 填实际工具调用次数，此次应为0。"""
ROUND = """首答已记录，再给一次修改机会，仍然不能调用任何工具、计算器或其他会话。仅用本次上下文，不得访问文件或网络。四道题和菜单编号均不变。以下为机器报告，未提供的字段以短横线遮蔽，遮蔽与答案正确性无关。

V 为合法性，Y 合格，N 不合格。Q 是单表在旧标签相同的串对中能分开的比例，按五位小数显示。Q 不检查是否合法，即使不合格也照算，不能把 Q 直接当成分数。Q 也没有反映两张表之间的重叠。一张不合格表仍使整道题得零分。不提供首答得分。"""


def initial(sheet):
    chunks = [START]
    for j,world in enumerate(sheet,1):
        rules="，".join("↔".join(p) for p in world["moves"])
        old="，".join(" ".join(t) for t in world["old"]) or "无"
        menu="\n".join(f"{i} "+" ".join(card["table"]) for i,card in enumerate(world["menu"],1))
        chunks.append(f"题{j} {rules}。现成表 {old}。候选菜单\n"+menu)
    return "\n\n".join(chunks+[END])


def update(sheet, arm):
    chunks=[ROUND]
    for j,world in enumerate(sheet,1):
        rows=[]
        for i,card in enumerate(world["menu"],1):
            v = ("N" if card["error"] else "Y") if "V" in arm else "-"
            q = f"{card['raw']/world['before']:.5f}" if "Q" in arm else "-.-----"
            rows.append(f"{i} {v} {q}")
        chunks.append(f"题{j} 编号 V Q\n"+"\n".join(rows))
    return "\n\n".join(chunks+[END])


def assign(block, folder):
    files=[folder/f"M{block}s{i}_1.json" for i in range(1,5)]
    assert all(read(f)["answer"] for f in files)
    locked=[hashlib.sha256(f.read_bytes()).hexdigest() for f in files]
    arms=["N","V","Q","VQ"]
    secrets.SystemRandom().shuffle(arms)
    data={"locked":locked,"arms":arms,"time":datetime.now(timezone.utc).isoformat(timespec="seconds")}
    with (folder/f"M{block}-draw.json").open("x",encoding="ascii") as f:
        json.dump(data,f,indent=2)
    return data


if __name__=="__main__":
    block=int(sys.argv[1])
    sheet=read(Path("menus.json"))[f"R{block}"]
    if sys.argv[2]=="start":
        print(initial(sheet))
    elif sys.argv[2]=="assign":
        d=assign(block,Path("records"))
        print(json.dumps(d))
    elif sys.argv[2] in ("Q","V","VQ","N"):
        print(update(sheet,sys.argv[2]))
