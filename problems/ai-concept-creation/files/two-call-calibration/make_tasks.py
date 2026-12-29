"""Construct the development sweep and the sealed, short two-call tasks.

Calibration and deterministic scoring need only Python 3.12. Building or verifying
new prompts under the same proxy budget also needs tiktoken and o200k_base data.
No language model or service call is made by this script.
"""
import argparse
from collections import Counter
import hashlib
import itertools
import json
from pathlib import Path
import random
import secrets
from statistics import mean

META = ("T0", "T1", "T2", "T3", "F")
PROGRAMS = [(outer,inner,side,*p) for outer,inner in itertools.permutations(range(3),2)
            for side in (0,1) for p in itertools.permutations(range(3))]
INPUTS = tuple(itertools.permutations(range(7),3))
DEV = 431775
NDEV = 16384
SINGLE = 12
NTEST = 12
BLOCKS = 10


def pack(obj):
    return json.dumps(obj, ensure_ascii=True, sort_keys=True, separators=(",",":")).encode("ascii")


def digest(obj):
    return hashlib.sha256(pack(obj)).hexdigest()


def apply(tables, instructions, v):
    outer,inner,side,i,j,k = instructions
    if side==0:
        return tables[outer][tables[inner][v[i]][v[j]]][v[k]]
    return tables[outer][v[i]][tables[inner][v[j]][v[k]]]


def code(p, operators):
    a,b,side,i,j,k=p
    x,y,z="xyz"[i],"xyz"[j],"xyz"[k]
    return operators[a] + (operators[b]+x+y+z if side==0 else x+operators[b]+y+z)


def fresh(rng):
    tables = [[rng.sample(range(7),7) for _ in range(7)] for _ in range(3)]
    truth = rng.randrange(72)
    queries = rng.sample(INPUTS,6+NTEST)
    demo = queries[:6]
    answers = [apply(tables,PROGRAMS[truth],v) for v in queries]
    matches = [[apply(tables,p,v)==a for v,a in zip(demo,answers)] for p in PROGRAMS]
    assert all(matches[truth])
    return tables,truth,queries,answers,matches


def sweep(seed=DEV,count=NDEV):
    rng = random.Random(seed)
    buckets=[Counter() for _ in range(6)]
    right=[0]*6
    total=Counter()
    work=[]
    wrong_max=Counter()
    for _ in range(count):
        tab,truth,items,labels,matches = fresh(rng)
        retained=list(range(len(PROGRAMS)))
        used=0
        prior={}
        for j in range(6):
            used+=len(retained)
            retained=[p for p in retained if matches[p][j]]
            assert truth in retained
            buckets[j][len(retained)] += 1
            winner=retained[0]
            if winner not in prior:
                prior[winner]=sum(apply(tab,PROGRAMS[winner],q)==a
                                  for q,a in zip(items[6:],labels[6:],strict=True))
            right[j] += prior[winner]
        total[len(retained)] += 1
        wrong_max[max(sum(row) for p,row in enumerate(matches) if p!=truth)]+=1
        work.append(used)
        if len(retained)==1:
            assert prior[retained[0]]==NTEST
    return dict(seed=seed,tasks=count,programs=len(PROGRAMS),test_per_task=NTEST,
                surviving_histograms=buckets,correct_by_first_match=right,
                unique=[h[1] for h in buckets],wrong_best_agreement=wrong_max,
                work=dict(min=min(work),max=max(work),total=sum(work)),
                evaluations_if_no_elimination=72*6*count,final=total)


def draw_tasks(seed):
    rng=random.Random(seed)
    tasks=[]
    rejected=[]
    while len(tasks)<BLOCKS:
        tables,true,queries,answers,match=fresh(rng)
        if sum(all(row) for row in match)>1:
            rejected.append(dict(position=len(tasks)+len(rejected)+1,reason="ambiguous"))
            continue
        wrong=max(sum(m) for j,m in enumerate(match) if j!=true)
        fake=rng.choice([j for j,m in enumerate(match) if j!=true and sum(m)==wrong])
        # Symbols and operator names are disjoint even within a block.
        names=rng.sample("ABCDEFGHJKLMNRSTUVWXYZ",10)
        tok="".join(names[:7])
        ops="".join(names[7:])
        assert len({code(p,ops) for p in PROGRAMS})==72
        single=[(op,i,j) for op in range(3)
                for i,j in rng.sample(list(itertools.product(range(7),repeat=2)),6)]
        warm=[q for i,q in enumerate(single) if i%6<4]
        check=[q for i,q in enumerate(single) if i%6>=4]
        rng.shuffle(warm)
        rng.shuffle(check)
        def one(row):
            a,i,j=row
            return ops[a]+tok[i]+tok[j]
        def answer(row):
            a,i,j=row
            return tok[tables[a][i][j]]
        data = dict(tokens=tok,operators=ops,tables=tables,truth=code(PROGRAMS[true],ops),
                    flaw=code(PROGRAMS[fake],ops),flaw_hits=wrong,
                    warm=list(map(one,warm)),warm_key="".join(map(answer,warm)),
                    checks=list(map(one,check)),checks_key="".join(map(answer,check)),
                    demo=["".join(tok[i] for i in q)+"="+tok[a] for q,a in zip(queries[:6],answers[:6])],
                    test=["".join(tok[i] for i in q) for q in queries[6:]],
                    key="".join(tok[a] for a in answers[6:]))
        tasks.append(data)
    return tasks,rejected


def table_text(t):
    lines=[f"符号顺序 {t['tokens']}，行和列都按这个顺序。每行最左边的字符是行名，其余七个字符依次是各列的值。"]
    for op,rows in zip(t["operators"],t["tables"]):
        lines.append(op+" 表")
        lines.extend(t["tokens"][i]+" "+"".join(t["tokens"][x] for x in line)
                     for i,line in enumerate(rows))
    return "\n".join(lines)


def prompts(t):
    desc=table_text(t)
    s0=("你是一项匿名查表实验的独立答题者，只能使用当前会话所给材料。"
        "不调用任何工具、计算器、网络、文件或其他会话。不要委派。回答将公开用于研究。\n"
        "一个三字符请求依次给出表名、行名、列名。请按顺序查出下面十二个值。"
        "不写解释，不提供思考过程。\n"+desc+"\n请求 "+" ".join(t["warm"])+
        '\n只返回一个 JSON 对象，字段 "values" 为十二个答案依次紧接的字符串，"cells" 为实际工具调用次数，此轮应为0。')
    head=("第一次回答已保存。仍不允许任何工具、计算器或其他会话。"
          "现在有同一批表构成的一个固定装置，输入依次叫 x、y、z。"
          "装置恰好调用两张不同的表，每张一次，每个输入恰用一次，输入顺序可重排。"
          "一次调用的结果作为另一次调用的行名或列名。输出与下面六个例子完全一致。"
          "你的目标是对未见输入逐个给出正确输出，并写下你认为装置采用的接线。\n"
          "用前缀记法，表名后面依次是行参数、列参数。仅作语法示例，若表名是 P 和 Q，"
          "PQxyz 表示 P(Q(x,y),z)，PxQyz 表示 P(x,Q(y,z))。语法示例不指定实际表名或接线。"
          "实际接线是五个字符，其中两个大写表名和小写 x、y、z 各一次。"
          "若有附注，可能含错，请以表格和六个例子为准。点号只用来配平篇幅，不编码答案。\n"
          +desc+"\n装置例子 "+" ".join(t["demo"])+"\n")
    tail=("\n单表检查，仍按表名、行名、列名读取 "+" ".join(t["checks"])+
          "\n装置测试，每组三字符依次是 x、y、z "+" ".join(t["test"])+
          '\n仅返回 JSON 对象，"single" 为六个单表答案紧接的字符串，'
          '"wire" 为五字符接线，"outputs" 为十二个装置答案紧接的字符串，'
          '"cells" 填本轮实际工具调用次数，应为0。不要解释。')
    tips={"T0":"", "T1":"请从不同角度思考，寻找能解释所有例子的统一规律，仔细核对猜想后再应用。", 
          "T2":"单表的第一个参数选行，第二个选列。以下是此前单步请求的完整示范。"+
          " ".join(a+"="+b for a,b in zip(t["warm"],t["warm_key"])),
          "T3":"建议采用以下接线，先查内层，再把结果送入外层。"+t["truth"],
          "F":"建议采用以下接线，先查内层，再把结果送入外层。"+t["flaw"]}
    s2=("已保存回答。没有公布任何测验答案。请在完全相同的单表检查和装置测试上重答一次。"
        "现在可用最多1次 functions.exec 纯 JavaScript 计算（只允许内存计算和 text，禁止调用 tools、ALL_TOOLS、文件、网络、其他会话或其他工具）。"
        "可修改任意字段。只返回与上次相同格式的完整 JSON 对象，cells 是这次实际使用的计算器次数，0 或 1，不解释。")
    return s0,{arm:head+"附注 "+tips[arm]+"\n填充"+tail for arm in META},s2


def equalized(t, encoding):
    first, second, last=prompts(t)
    size=lambda x:len(encoding.encode(x))
    # Select a shared target per block. Match the *full* second user messages.
    target=max(map(size,second.values()))+8
    result={}
    for arm,s in second.items():
        for n in range(0,220):
            padded=s.replace("\n填充\n","\n填充"+" ."*n+"\n")
            if size(padded)==target:
                result[arm]=padded
                break
        else:
            raise ArithmeticError("padding failed")
    assert len({size(x) for x in result.values()})==1
    return dict(first=first,second=result,last=last,lengths=[size(first),target,size(last)])


def seal(task_seed, assignment_seed):
    import tiktoken
    enc=tiktoken.get_encoding("o200k_base")
    tasks,rejected=draw_tasks(task_seed)
    shuffle=random.Random(assignment_seed)
    for t in tasks:
        order=list(META)
        shuffle.shuffle(order)
        t["arms"]=order
        t["prompts"]=equalized(t,enc)
    return dict(task_seed=task_seed,assignment_seed=assignment_seed,
                tasks=tasks,rejected=rejected,proxy=tiktoken.__version__)


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("mode",choices=("development","new","check"))
    ap.add_argument("path",nargs="?",type=Path,default=Path("sealed.json"))
    args=ap.parse_args()
    if args.mode=="development":
        print(json.dumps(sweep(),sort_keys=True,indent=1))
    elif args.mode=="new":
        payload=seal(secrets.randbits(128),secrets.randbits(128))
        with args.path.open("xb") as f:
            f.write(pack(payload))
        print("SHA-256",digest(payload),"bytes",len(pack(payload)))
    else:
        original=json.loads(args.path.read_bytes())
        assert pack(original)==pack(seal(original["task_seed"],original["assignment_seed"]))
        print("SHA-256",digest(original))
