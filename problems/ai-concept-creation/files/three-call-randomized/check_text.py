"""Separate parser for the actual three-call prompts and outputs.
No dependency on the original generator, participant code or network.
"""
import argparse
from collections import Counter
from itertools import combinations
import json
from pathlib import Path
import re
import sys


def read(f):
    return json.loads(Path(f).read_bytes())


def parse(s):
    return json.loads(s)


def questions(prompt,k):
    return next(line[len(k):].split() for line in prompt.splitlines() if line.startswith(k))


def decode(s):
    tok=re.search(r"符号顺序 ([A-Z]{7})，",s)[1]
    lines=s.splitlines()
    banks={}
    ops=""
    for i,h in enumerate(lines):
        if re.fullmatch("[A-Z] 表",h):
            name=h[0]
            ops+=name
            values=[]
            for j in range(7):
                row,p=lines[i+j+1].split()
                assert row==tok[j] and sorted(tok)==sorted(p)
                values.append([tok.index(c) for c in p])
            banks[name]=values
    assert len(set(ops+tok))==10
    return tok,ops,banks


def verify(parent):
    sys.path.insert(0,str(parent))
    from validate_three import codes,run
    sessions=read("sessions.json")
    tasks=read("problems.json")["tasks"]
    ref=read("ratings.json")
    malformed=[]
    totals={k:Counter() for k in ref["groups"]}
    contrasts={k:[] for k in ref["contrasts"]}
    for block,t in enumerate(tasks,1):
        scores={}
        for i,arm in enumerate(t["arms"],1):
            who=f"D{block}s{i}"
            out=ref["records"][who]
            assert out["arm"]==arm
            a,b=(sessions[f"{who}_{j}"] for j in (1,2))
            p=b["prompt"]
            tok,ops,bank=decode(p)
            assert decode(a["prompt"])==(tok,ops,bank)
            assert t["tables"]==[bank[k] for k in ops]
            warm=questions(a["prompt"],"请求 ")
            check=questions(p,"单表检查，按表名、行名、列名读取 ")
            demo=questions(p,"装置示范 ")
            test=questions(p,"装置测试，每组四字符依次是 w、x、y、z ")
            assert (warm,check,demo,test)==tuple(t[k] for k in ("warm","checks","demo","test"))
            assert ("functions.exec" in p)==arm.startswith("K")
            assert ("此前单步请求的完整示范" in p)==(arm=="T2")
            assert ("建议采用以下接法" in p)==arm.endswith("3")
            if arm.endswith("3"):
                assert t["truth"] in p
            def single(q):
                return "".join(tok[bank[c][tok.index(x)][tok.index(y)]] for c,x,y in q)
            def use(prog,v):
                return tok[run(prog,bank,[tok.index(c) for c in v])]
            pool=list(codes(ops))
            wins=[w for w in pool if all(use(w,k[:4])==k[-1] for k in demo)]
            assert len(pool)==720 and wins==[t["truth"]]
            truth="".join(use(wins[0],v) for v in test)
            assert (single(warm),single(check),truth)==(t["warm_key"],t["checks_key"],t["key"])
            one,two=map(parse,(a["answer"],b["answer"]))
            assert out["calls"]==[one["cells"],two["cells"]]
            values={}
            for field,s,key in (("warm",one["values"],single(warm)),
                      ("check",two["single"],single(check)),("test",two["outputs"],truth)):
                valid=len(s)==len(key) and all(c in tok for c in s)
                val=sum(x==y for x,y in zip(s,key)) if valid else 0
                z="".join(s.replace("\u200b","").split())
                partial=sum(x==y for x,y in zip(z,key)) if len(z)==len(key) else 0
                assert out[field]=={"hits":val,"ok":valid,"positions":partial}
                if not valid:
                    malformed.append((who,arm,field,len(s),partial,[f"U+{ord(c):04X}" for c in s if c not in tok]))
                totals[arm][field]+=val
                values[field]=val
            wire=two["wire"]
            assert out["correct_program"]==(wire==wins[0])
            assert out["valid_program"]==(wire in pool)
            pred="".join(use(wire,v) for v in test) if wire in pool else ""
            assert out["program_hits"]==sum(x==y for x,y in zip(pred,truth))
            assert out["consistent"]==sum(x==y for x,y in zip(pred,two["outputs"]))*out["test"]["ok"]
            scores[arm]=values["test"]
        for key in contrasts:
            c,d=key.split("-")
            contrasts[key].append(scores[c]-scores[d])
    for k,stats in totals.items():
        assert all(n==ref["groups"][k][f]["hits"] for f,n in stats.items())
    for k,v in contrasts.items():
        r=ref["contrasts"][k]
        assert r["differences"]==v
        if "passes" in r:
            count=both=0
            for n in range(len(v)+1):
                for flip in combinations(v,n):
                    count+=5*sum(flip)<=9*n
                    both+=abs(sum(v)-2*sum(flip))>=abs(sum(v))
            assert count==r["boundary_tail"] and both==r["zero_two_sided"]
    print("Text, unique programs, scores and contrasts agree.")
    print("Malformed prediction fields",malformed)


def proxy():
    import tiktoken
    assert tiktoken.__version__=="0.10.0"
    enc=tiktoken.get_encoding("o200k_base")
    h=lambda s:len(enc.encode(s))
    logs=read("sessions.json")
    sizes=Counter()
    for j,t in enumerate(read("problems.json")["tasks"],1):
        for i,arm in enumerate(t["arms"],1):
            for k,c in enumerate(t["prompts"]["lengths"],1):
                log=logs[f"D{j}s{i}_{k}"]
                assert h(log["prompt"])==c
                sizes[arm,"prompt"]+=c
                sizes[arm,"reply"]+=h(log["answer"])
    print("Proxy prompt and visible reply lengths",dict(sizes))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("parent",type=Path,nargs="?",default=Path("../two-call-field-test"))
    p.add_argument("--tokens",action="store_true")
    options=p.parse_args()
    verify(options.parent)
    if options.tokens:
        proxy()
