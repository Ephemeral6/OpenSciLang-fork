"""Independent message-level check with exhaustive integer completion bounds.
No primary p value is calculated. Only missing outcome counts are varied.
"""
from collections import Counter
from itertools import product
import argparse
from pathlib import Path
import sys
import json


def read(p):
    return json.loads(Path(p).read_bytes())


def audit(prev,base,tokens):
    sys.path[:0]=[str(prev),str(base)]
    from validate_three import codes,run
    from check_text import decode,questions
    logs=read("sessions.json")
    ref=read("ratings.json")
    tasks=read("effort.json")["tasks"]
    observed={}
    missing=[]
    totals=Counter()
    prompt=Counter()
    answers=Counter()
    if tokens:
        import tiktoken
        assert tiktoken.__version__=="0.10.0"
        enc=tiktoken.get_encoding("o200k_base")
    for j,t in enumerate(tasks,1):
        for i,arm in enumerate(t["arms"],1):
            who=f"E{j}s{i}"
            a,b=[logs[f"{who}_{k}"] for k in (1,2)]
            if tokens:
                for r,n in zip((a,b),t["prompts"]["lengths"],strict=True):
                    assert len(enc.encode(r["prompt"]))==n
                    prompt[arm]+=n
                    if r["answer"] is not None:
                        answers[arm]+=len(enc.encode(r["answer"]))
            row=ref["records"][who]
            bank=decode(a["prompt"])
            assert decode(b["prompt"])==bank
            symbols,ops,tab=bank
            first=questions(a["prompt"],"请求 ")
            singles=questions(b["prompt"],"单表检查，按表名、行名、列名读取 ")
            comp=questions(b["prompt"],"装置测试，每组四字符依次是 w、x、y、z ")
            demo=questions(b["prompt"],"装置示范 ")
            def single(xs):
                return "".join(symbols[tab[h][symbols.index(x)][symbols.index(y)]] for h,x,y in xs)
            def forward(w,q):
                return symbols[run(w,tab,[symbols.index(k) for k in q])]
            programs=list(codes(ops))
            ok=[w for w in programs if all(forward(w,z[:4])==z[-1] for z in demo)]
            assert ok==[t["truth"]]
            assert ("建议采用以下接法" in b["prompt"])==arm.endswith("3")
            assert "functions.exec" not in b["prompt"]
            if arm.endswith("3"):
                assert t["truth"] in b["prompt"]
            def validate(f,s,key):
                good=len(s)==len(key) and all(u in symbols for u in s)
                clean="".join(s.replace("\u200b","").split())
                exact=sum(u==v for u,v in zip(s,key)) if good else 0
                alt=sum(u==v for u,v in zip(clean,key)) if len(clean)==len(key) else 0
                assert row[f]==dict(hits=exact,positions=alt,ok=good)
                totals[arm,f,"hits"]+=exact
                totals[arm,f,"positions"]+=alt
                return exact,alt
            validate("warm",json.loads(a["answer"])["values"],single(first))
            if b["answer"] is None:
                assert row["test"] is None and row["check"] is None and "429" in b["failure"]
                missing.append((j,arm))
                continue
            out=json.loads(b["answer"])
            validate("check",out["single"],single(singles))
            truth="".join(forward(ok[0],z) for z in comp)
            observed[j,arm]=validate("test",out["outputs"],truth)
            wire=out["wire"]
            assert (wire in programs)==row["valid_program"]
            assert (wire==ok[0])==row["correct_program"]
            y="".join(forward(wire,z) for z in comp) if wire in programs else ""
            assert row["program_hits"]==sum(x==z for x,z in zip(y,truth))
            assert row["consistent"]==sum(x==z for x,z in zip(y,out["outputs"]))*row["test"]["ok"]
    assert len(missing)==3 and len(observed)==37
    for (arm,kind,key),n in totals.items():
        assert ref["summary"][arm][kind][key]==n
    print("Recomputed all keys, programs and strict and alternate scores. Missing",missing)
    if tokens:
        print("Visible prompts and returned answers in proxy units",dict(prompt),dict(answers))
    for field_index,label in enumerate(["hits","positions"]):
        for contrast,data in ref["contrasts"].items():
            a,b=contrast.split("-")
            maxima=0
            intervals=[]
            for x in product(range(13),repeat=3):
                filled={k:v[field_index] for k,v in observed.items()}
                filled.update(zip(missing,x))
                diff=[filled[j,a]-filled[j,b] for j in range(1,11)]
                intervals.append(sum(diff))
                maxima=max(maxima,sum(v>=2 for v in diff))
            saved=data[label]
            limits=[min(intervals),max(intervals)]
            assert [x/120 for x in limits]==saved["advantage"]
            assert maxima==saved["strictly_above_shift_at_most"]
            assert saved["unavoidable_tail_numerator"]==2**(10-maxima)
            print(label,contrast,len(intervals),limits,"out of 120. At most",maxima,"positive adjusted differences")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--prev",type=Path,default=Path("../three-call-randomized"))
    p.add_argument("--base",type=Path,default=Path("../two-call-field-test"))
    p.add_argument("--tokens",action="store_true")
    audit(**vars(p.parse_args()))
