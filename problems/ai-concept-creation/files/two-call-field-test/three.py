"""Prospective three-call follow-up. Creates no model sessions. Python 3.12."""
import argparse
import hashlib
from itertools import permutations,product
import json
from pathlib import Path
import random
import secrets

ARMS=("T0","T2","T3","K0","K3")
SHAPES=("ABCijkl","ABiCjkl","ABijCkl","AiBCjkl","AiBjCkl")
INPUTS=list(permutations(range(7),4))
P=list(product(permutations(range(3)),permutations(range(4)),range(5)))
assert len(P)==720 and len(INPUTS)==840


def canonical(obj):
    return json.dumps(obj,ensure_ascii=True,separators=(",",":"),sort_keys=True).encode("ascii")


def code(p,ops):
    o,v,k=p
    tr=str.maketrans("ABCijkl","".join(ops[j] for j in o)+"".join("wxyz"[j] for j in v))
    return SHAPES[k].translate(tr)


def apply(p,tables,q):
    o,v,k=p
    a,b,c=(tables[i] for i in o)
    i,j,h,l=(q[x] for x in v)
    if k==0:
        return a[b[c[i][j]][h]][l]
    if k==1:
        return a[b[i][c[j][h]]][l]
    if k==2:
        return a[b[i][j]][c[h][l]]
    if k==3:
        return a[i][b[c[j][h]][l]]
    return a[i][b[j][c[h][l]]]


def draw(rng):
    tables=[[rng.sample(range(7),7) for _ in range(7)] for _ in range(3)]
    correct=rng.choice(P)
    q=rng.sample(INPUTS,18)
    y=[apply(correct,tables,test) for test in q]
    alive=P
    steps=0
    counts=[]
    for v,a in zip(q[:6],y[:6]):
        steps+=len(alive)
        alive=[p for p in alive if apply(p,tables,v)==a]
        counts.append(len(alive))
    assert correct in alive
    return tables,correct,q,y,steps,counts


def sweep():
    rng=random.Random(2213501)
    out=[0]*6
    work=[]
    for _ in range(4096):
        *_,k,counts=draw(rng)
        out=[n+int(c==1) for n,c in zip(out,counts)]
        work.append(k)
    return dict(seed=2213501,tasks=4096,unique=out,
                comparisons=[min(work),max(work),sum(work)])


def decorate(rng,tables,correct,q,y,steps):
    names=rng.sample("ABCDEFGHJKLMNRSTUVWXYZ",10)
    tok="".join(names[:7])
    ops="".join(names[7:])
    wire=code(correct,ops)
    calls=[(k,i,j) for k in range(3)
           for i,j in rng.sample(list(product(range(7),repeat=2)),6)]
    warm=[v for j,v in enumerate(calls) if j%6<4]
    checks=[v for j,v in enumerate(calls) if j%6>=4]
    rng.shuffle(warm)
    rng.shuffle(checks)
    question=lambda v:ops[v[0]]+tok[v[1]]+tok[v[2]]
    answer=lambda v:tok[tables[v[0]][v[1]][v[2]]]
    words=["".join(tok[z] for z in v) for v in q]
    return dict(names=tok,ops=ops,tables=tables,truth=wire,steps=steps,
                warm=list(map(question,warm)),warm_key="".join(map(answer,warm)),
                checks=list(map(question,checks)),checks_key="".join(map(answer,checks)),
                demo=[v+"="+tok[a] for v,a in zip(words[:6],y[:6])],
                test=words[6:],key="".join(tok[a] for a in y[6:]))


def material(t,enc):
    s=t["names"]
    text=[f"符号顺序 {s}，行和列都按这个顺序。每行最左边的字符是行名，其余七个字符依次是各列的值。"]
    for name,table in zip(t["ops"],t["tables"]):
        text.append(name+" 表")
        text.extend(s[i]+" "+"".join(s[k] for k in row) for i,row in enumerate(table))
    desc="\n".join(text)
    first=("你是一项匿名查表实验的独立答题者，只能使用当前会话所给材料。"
           "不调用任何工具、计算器、网络、文件或其他会话。不要委派。回答将公开用于研究。\n"
           "一个三字符请求依次给出表名、行名、列名。请按顺序查出下面十二个值。"
           "不写解释，不提供思考过程。\n"+desc+"\n请求 "+" ".join(t["warm"])+
           '\n只返回一个 JSON 对象，字段 "values" 为十二个答案依次紧接的字符串，"cells" 为实际工具调用次数，此轮应为0。')
    problem=("此前答卷已保存。现在要预测同一批表组成的一台固定装置的输出。"
             "只能用这段对话给出的信息，不得委派。\n"
             "输入依次叫 w、x、y、z。装置是恰好三次查表构成的单个嵌套表达式，"
             "三张表各用一次，每个输入恰用一次，次序可重排，括号任意。"
             "每次查表的行参数和列参数都可以是输入或另一次查表的输出。"
             "有且仅有一种接法与以下六个示范完全一致。找出接法并预测各项输出。\n"
             "用前缀记法，表名后面依次是行参数、列参数。仅作语法示例，若表名是 P、Q、R，"
             "PQwxRyz 表示 P(Q(w,x),R(y,z))，PwQxRyz 表示 P(w,Q(x,R(y,z)))。"
             "实际接法为七个字符，三个实际大写表名和小写 w、x、y、z 各出现一次。"
             "语法示例不指定实际表名或接法。若有附注，可能含错，以表和示范为准。点号只用来配平篇幅。\n"
             +desc+"\n装置示范 "+" ".join(t["demo"])+"\n")
    support={"0":"","2":"单表的第一个参数选行，第二个参数选列。此前单步请求的完整示范如下。"+
             " ".join(k+"="+a for k,a in zip(t["warm"],t["warm_key"])),
             "3":"建议采用以下接法，先查内层，再把结果送入外层。"+t["truth"]}
    tool={"T":"本轮禁止任何工具、计算器、代码执行、网络、文件和其他会话。请自行作答。",
          "K":"本轮可用最多1次 functions.exec 纯 JavaScript 计算。只允许内存计算和 text，禁止调用 tools、ALL_TOOLS、文件、网络、其他会话或其他工具。"}
    tail=("\n单表检查，按表名、行名、列名读取 "+" ".join(t["checks"])+
          "\n装置测试，每组四字符依次是 w、x、y、z "+" ".join(t["test"])+
          '\n仅返回 JSON 对象，"single" 为六个单表答案紧接的字符串，'
          '"wire" 为七字符接法，"outputs" 为十二个装置答案紧接的字符串，'
          '"cells" 为本轮实际计算器调用次数。所有答案字符串只用题中英文字母，不加空格，不解释。')
    raw={a:problem+"附注 "+support[a[1]]+"\n"+tool[a[0]]+"\n填充"+tail for a in ARMS}
    size=lambda x:len(enc.encode(x))
    target=max(map(size,raw.values()))+8
    second={}
    for arm,r in raw.items():
        for n in range(220):
            p=r.replace("\n填充\n","\n填充"+" ."*n+"\n")
            if size(p)==target:
                second[arm]=p
                break
        else:
            raise ArithmeticError("length matching failed")
    return dict(first=first,second=second,lengths=[size(first),target])


def construct(task_seed,allocation_seed):
    import tiktoken
    assert tiktoken.__version__=="0.10.0"
    enc=tiktoken.get_encoding("o200k_base")
    rng=random.Random(task_seed)
    shuffle=random.Random(allocation_seed)
    tasks=[]
    skipped=[]
    while len(tasks)<10:
        tab,p,q,y,n,c=draw(rng)
        if c[-1]!=1:
            skipped.append([len(tasks)+len(skipped)+1,c])
            continue
        t=decorate(rng,tab,p,q,y,n)
        t["prompts"]=material(t,enc)
        order=list(ARMS)
        shuffle.shuffle(order)
        t["arms"]=order
        tasks.append(t)
    return dict(task_seed=task_seed,allocation_seed=allocation_seed,skipped=skipped,tasks=tasks)


def meta(raw):
    x=json.loads(raw)
    return dict(sha256=hashlib.sha256(raw).hexdigest(),bytes=len(raw),tasks=len(x["tasks"]),
                skipped=len(x["skipped"]),lengths=[t["prompts"]["lengths"] for t in x["tasks"]])


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("mode",choices=["development","new","check"])
    ap.add_argument("output",nargs="?",type=Path,default=Path("problems.json"))
    args=ap.parse_args()
    if args.mode=="development":
        print(json.dumps(sweep()))
    else:
        file=args.output
        if args.mode=="new":
            raw=canonical(construct(secrets.randbits(128),secrets.randbits(128)))
            with file.open("xb") as out:
                out.write(raw)
        else:
            raw=file.read_bytes()
            x=json.loads(raw)
            assert canonical(construct(x["task_seed"],x["allocation_seed"]))==raw
        print(json.dumps(meta(raw)))
