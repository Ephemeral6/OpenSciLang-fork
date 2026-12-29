"""Generate tasks and keys for paired changes of the substitution rules."""
import argparse
import hashlib
import json
from pathlib import Path
import random


def renamed(t,rng):
    perm=rng.sample(range(4),4)
    out=[t[0]]
    for row in t[1:]:
        line=[""]*4
        for i,c in enumerate(row):
            line[perm[i]]=str(perm[int(c)])
        out.append("".join(line))
    return out


def transform(row,rng):
    z=row["equal"]
    i,j=z["swap"]
    m=list("ABC")
    m[i],m[j]=m[j],m[i]
    tr=str.maketrans("ABC","".join(m))
    original=row["world"]["moves"]
    altered=[[word.translate(tr) for word in pair] for pair in original]
    tables=[renamed(z[v],rng) for v in ("better","worse")]
    ordering=rng.randrange(2)
    first=rng.randrange(2)
    if ordering:
        tables.reverse()
    result={}
    for k,arm in enumerate("AB"):
        switch=k^first
        reverse=ordering^switch
        counts=[z["better_left"],z["worse_left"]]
        if reverse:
            counts.reverse()
        result[arm]=dict(moves=altered if switch else original,
                 counts=[row["before"]]+counts,winner="AB"[reverse])
    assert result["A"]["winner"]!=result["B"]["winner"]
    assert z["mobile_left"][0]==z["mobile_left"][1]
    return dict(id=row["id"],tables=tables,**result)


def prompt(batch,arm):
    side,access=arm
    policy=("禁止调用任何工具或计算器。" if access=="0" else
           "本轮可用最多 1 次 functions.exec 纯 JavaScript 内存计算，只允许内存计算和 text，不得调用 tools、ALL_TOOLS 或其他工具。")
    lines=["你是匿名彩珠实验的独立答题者，答卷会用于公开研究。只依据本消息。"+policy+
        "禁止读写文件、网络、委派和访问其他对话。只有一次作答机会。不提供思考过程。"+"""

每道题的全集是全部 3^8=6561 个由 A、B、C 组成的长 8 的串。有三对可在任意连续位置双向替换的短串。字母表记作方向和三个数字串，三个数字串依次是 A、B、C 的转移。位置从 0 开始，状态 j 读某字母后变成对应数字串在位置 j 的数字。L 从左往右读，R 从右往左读。一个串的标签是从每个起始状态分别读完的终态组成的有序向量。每条规则两侧从每个起点的终态都相同才是合格表。

旧方法先把不含任一规则任一侧短串的串各自单列，其余共用一个标签。然后用两个方向所有合格的 2 状态表和 3 状态表的标签细分。这里 k 状态表的每个数字串长 k，数字在 0 到 k−1 之间。每加入一张表就把它的标签附到原有标签上。标签相同的有序串对数等于各类大小的平方和，包含自身对。

每题有甲乙两张都已合格的 4 状态表可选。记旧方法下标签仍相同的有序对数为 M，分别只再加甲表或只再加乙表以后，剩余数为 U、V。请每题选择使剩余数更小的那一张，保证没有平局。选甲写 A，选乙写 B。每题同权。"""]
    for j,t in enumerate(batch,1):
        rules="，".join("↔".join(p) for p in t[side]["moves"])
        lines.append(f"题{j} 规则 {rules}。\n甲 "+" ".join(t["tables"][0])+
                     "\n乙 "+" ".join(t["tables"][1]))
    lines.append('只返回严格 JSON 对象，"choice" 为按题序紧接的四个英文字母 A 或 B，尽量选对。'
        '"counts" 为按题序排列的四项列表，若已算出某题的确切计数可写 [M,U,V] 三个整数，不知道就写 null。'
        '计数不影响选择得分。"cells" 为实际计算器调用次数。不解释。')
    return "\n\n".join(lines)


def build(source):
    rng=random.Random(source["assignment_seed"])
    cases=[transform(row,rng) for row in source["rows"] if row["picked"]]
    assert len(cases)==40
    batches=[]
    for n in range(10):
        group=cases[n*4:n*4+4]
        arms=["A0","A1","B0","B1"]
        rng.shuffle(arms)
        entries={a:prompt(group,a) for a in arms}
        batches.append(dict(cases=group,arms=arms,prompts=entries))
    return dict(task_seed=source["task_seed"],assignment_seed=source["assignment_seed"],
                rows=source["rows"],blocks=batches)


def canonical(x):
    return json.dumps(x,sort_keys=True,ensure_ascii=True,separators=(",",":")).encode("ascii")


def digest(data):
    q=json.loads(data)
    return dict(sha256=hashlib.sha256(data).hexdigest(),bytes=len(data),
                blocks=len(q["blocks"]),screened=len(q["rows"]),
                duplicates=sum(x["duplicate"] for x in q["rows"]),
                eligible=sum(x["eligible"] for x in q["rows"]),
                selected=sum(x["picked"] for x in q["rows"]))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("action",choices=["create","check"])
    p.add_argument("file",type=Path,nargs="?",default=Path("twins.json"))
    opts=p.parse_args()
    if opts.action=="create":
        raw=canonical(build(json.loads(Path("pool.json").read_bytes())))
        with opts.file.open("xb") as f:
            f.write(raw)
    else:
        raw=opts.file.read_bytes()
        assert canonical(build(json.loads(raw)))==raw
    print(json.dumps(digest(raw)))
