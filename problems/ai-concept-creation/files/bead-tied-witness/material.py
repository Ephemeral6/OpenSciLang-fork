"""Reproduce actual task messages. Draw once only after both initial replies."""
from datetime import datetime,timezone
import hashlib
import json
from pathlib import Path
import secrets
import sys
from screen import read


def cards(block):
    data=read("cards.json")["cards"]
    assert 1<=block<=10
    return data[4*(block-1):4*block]


def first(block):
    parts=["""你是一次匿名彩珠实验的独立答题者。只使用本对话给的材料。禁止所有工具、代码执行、计算器、文件、网络和其他会话，不要委派。只给最终 JSON，不提供思考过程。答卷会用于匿名公开研究。

每个世界含 A、B、C 组成的全部长 8 的串。有三对可在任意位置双向替换的短串。一张表写成方向和三个数字串，分别是字母 A、B、C 的转移。位置从左到右按 0、1、2、3 编号。状态 j 读某字母后，变为对应数字串在位置 j 的数字。L 从左往右读整个彩珠串，R 从右往左读。一个串的标签是从每个起始状态分别读完得到的终态向量。每张表都已检查合格，任意规则两侧在每个起点都得到相同终态。

旧方法把完全不能移动的串各自单列，其余串共用初始标签，再用两个方向所有合格的 2 和 3 状态表细分。旧方法仍然分不开的有序串对数为 M，含自身对。题中每张表单独加入旧方法，恰能分开其中同样多的串对，记为 Q。

每题已选一张固定表，只能再选甲或乙中的一张。保证恰有一个选项能在旧方法和固定表的基础上再分开一些串对，另一个毫无增量。若某对串旧方法和固定表都分不开，而某个选项从任一起点能把它们分开，就足以确定该选项更好。请尽量选对。选甲写 A，选乙写 B。"""]
    for j,v in enumerate(cards(block),1):
        rules="，".join("↔".join(pair) for pair in v["moves"])
        parts.append(f"题{j} 规则 {rules}。M={v['parent']}，Q={v['parent']-v['after']}。\n"+
                      "固定 "+" ".join(v["anchor"])+"\n甲 "+" ".join(v["options"][0])+
                      "\n乙 "+" ".join(v["options"][1]))
    parts.append('仅返回一个 JSON 对象，"choice" 为按题序紧接的四个英文字母，每题写 A 或 B，"cells" 为实际调用工具次数，本轮应为 0。')
    return "\n\n".join(parts)


def second(block,mode):
    assert mode in ("W","N")
    parts=["""第一次回答已经保存，没有给出对错。仍禁止所有工具、计算器、代码执行、文件、网络或其他会话。现在可以修改答案。四道题和原表均不变。

每题补充一对串和一个起始状态。这一对串的旧方法标签相同，固定表标签也相同。示例经过挑选，可能有用也可能无法区分选项。请用指定起点分别读这两个串，各从该起点重新开始。若某选项得到的两个终态不同，它一定是正确选项。终态相同不能证明没有增量。即使不确定也请选一个。"""]
    for j,v in enumerate(cards(block),1):
        ev=v["evidence"][mode]
        parts.append(f"题{j} 起点 {ev['start']}，串 1 为 {ev['words'][0]}，串 2 为 {ev['words'][1]}。")
    parts.append('仅返回一个 JSON 对象。"choice" 仍为按题序紧接的四个字母，甲写 A，乙写 B。"digits" 为按题序排列的四个字符串组成的列表，每个字符串是四个紧接的终态数字，顺序为甲读串 1、甲读串 2、乙读串 1、乙读串 2。"cells" 为本轮实际工具调用次数，应为 0。不解释。')
    return "\n\n".join(parts)


def assign(b):
    folder=Path("records")
    initial=[folder/f"J{b}s{i}_1.json" for i in (1,2)]
    assert all(read(f)["answer"] for f in initial)
    hashes=[hashlib.sha256(f.read_bytes()).hexdigest() for f in initial]
    coin=secrets.randbelow(2)
    arms=["W","N"] if coin==0 else ["N","W"]
    stamp=datetime.now(timezone.utc).isoformat(timespec="seconds")
    event=dict(locked=hashes,coin=coin,arms=arms,utc=stamp)
    with (folder/f"J{b}-draw.json").open("x",encoding="ascii") as out:
        json.dump(event,out,indent=1)
    return event


if __name__=="__main__":
    b=int(sys.argv[1])
    if sys.argv[2]=="first":
        print(json.dumps(first(b)))
    elif sys.argv[2]=="assign":
        print(json.dumps(assign(b)))
    else:
        print(json.dumps(second(b,sys.argv[2])))
