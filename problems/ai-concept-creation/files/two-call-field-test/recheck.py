"""Reread the issued tables and evaluate all wires independently of the host
generator. Includes exploratory checks on formatting after viewing the logs."""
from collections import Counter
from fractions import Fraction
from itertools import combinations,permutations
import json
from pathlib import Path
import re
from statistics import mean


def load(name):
    return json.loads(Path(name).read_bytes())


def tables(prompt):
    tok=re.search(r"符号顺序 ([A-Z]{7})，",prompt)[1]
    out={}
    lines=prompt.splitlines()
    for i,s in enumerate(lines):
        if not re.fullmatch(r"[A-Z] 表",s):
            continue
        op=s[0]
        assert op not in tok
        for idx in range(7):
            k,row=lines[i+1+idx].split()
            assert k==tok[idx] and sorted(row)==sorted(tok)
            for j,col in enumerate(tok):
                out[op+k+col]=row[j]
    assert len(out)==3*7*7
    return tok,out


def enumerate_all(bank):
    for p,q in permutations(sorted({u[0] for u in bank}),2):
        for x,y,z in permutations("xyz"):
            yield p+q+x+y+z
            yield p+x+q+y+z


def lookup(program,bank,inputs):
    def run(row):
        s=[]
        env=dict(zip("xyz",row,strict=True))
        for c in program[::-1]:
            if c in env:
                s.append(env[c])
            else:
                s.append(bank[c+s.pop()+s.pop()])
        assert len(s)==1
        return s[0]
    return "".join(run(row) for row in inputs)


def requests(text,key):
    return next(row for row in text.splitlines() if row.startswith(key+" ")).split()[1:]


def count(s,key):
    return sum(p==a for p,a in zip(s,key,strict=True))


def main():
    logs=load("sessions.json")
    tasks=load("sealed.json")["tasks"]
    ref=load("ratings.json")
    repaired=[]
    flips=[]
    arm_scores={}
    for b,t in enumerate(tasks,1):
        totals={}
        for i,arm in enumerate(t["arms"],1):
            name=f"W{b}s{i}"
            r=ref["records"][name]
            assert r["arm"]==arm
            steps=[logs[f"{name}_{j}"] for j in range(1,4)]
            answers=[json.loads(z["answer"]) for z in steps]
            assert all(type(z)==dict for z in answers)
            assert [z["cells"] for z in answers]==r["calls"]
            first=steps[0]["prompt"]
            prompt=steps[1]["prompt"]
            tok,bank=tables(first)
            assert (tok,bank)==tables(prompt)
            demo=requests(prompt,"装置例子")
            inputs=[v.split("=")[0] for v in demo]
            keys="".join(v.split("=")[1] for v in demo)
            warm=requests(first,"请求")
            single=requests(prompt,"单表检查，仍按表名、行名、列名读取")
            test=requests(prompt,"装置测试，每组三字符依次是")
            # Remove the three variable names preceding the actual requests.
            assert test[0]=="x、y、z"
            test=test[1:]
            assert (t["test"],t["warm"],t["checks"],t["demo"])==(test,warm,single,demo)
            keep=list(enumerate_all(bank))
            assert len(keep)==72
            correct={w:count(lookup(w,bank,inputs),keys) for w in keep}
            assert [w for w,h in correct.items() if h==6]==[t["truth"]]
            assert correct[t["flaw"]]==max(h for h in correct.values() if h!=6)
            expected={"values":"".join(bank[q] for q in warm),
                      "single":"".join(bank[q] for q in single),
                      "outputs":lookup(t["truth"],bank,test)}
            assert (expected["values"],expected["single"],expected["outputs"])==(
                        t["warm_key"],t["checks_key"],t["key"])
            assert count(lookup(t["flaw"],bank,test),expected["outputs"])==ref["planted_test_correct"][b-1]
            for phase,actual in enumerate(answers):
                stage=("warm","pre","post")[phase]
                fields=["values"] if phase==0 else ["single","outputs"]
                for f in fields:
                    s=actual[f]
                    key=expected[f]
                    ok=(len(s)==len(key) and all(c in tok for c in s))
                    strict=count(s,key) if ok else 0
                    assert strict==(r["warm"] if phase==0 else r[stage][f])
                    assert (not ok)==(r["malformed_warm"] if phase==0 else f in r[stage]["malformed"])
                    if not ok:
                        cleaned="".join(c for c in s if not (c.isspace() or c=="\u200b"))
                        soft=count(cleaned,key) if len(cleaned)==len(key) and set(cleaned)<=set(tok) else 0
                        token=count(cleaned,key) if len(cleaned)==len(key) else 0
                        repaired.append(dict(case=name,arm=arm,field=f,stage=stage,strict=strict,
                                             remove_spacing=soft,per_position=token,
                                             unexpected=[f"U+{ord(z):04X}" for z in s if z not in tok]))
                if phase>0:
                    w=actual["wire"]
                    assert w in keep
                    typ="truth" if w==t["truth"] else "planted" if w==t["flaw"] else "other"
                    prog=lookup(w,bank,test)
                    assert typ==r[stage]["wire"]
                    assert count(prog,expected["outputs"])==r[stage]["predicted_by_wire"]
                    x=actual["outputs"]
                    agree=count(x,prog) if len(x)==12 and set(x)<=set(tok) else 0
                    assert r[stage]["consistent"]==agree
            totals[arm]=r["pre"]["outputs"]
            arm_scores.setdefault(arm,[]).append(r)
        flips.append(totals["T3"]-totals["T0"])
    for arm,data in arm_scores.items():
        out=ref["by_arm"][arm]
        assert sum(z["warm"] for z in data)==out["warm"]
        for k in ("pre","post"):
            for field in ("single","outputs","consistent","predicted_by_wire"):
                assert sum(z[k][field] for z in data)==out[k][field]
            assert Counter(z[k]["wire"] for z in data)==out[k]["wire"]
    # Each subset is the set of blocks swapped. Use integer units of 1/60.
    # 15 percentage points are nine units and each test item is five.
    ge=two=0
    for n in range(11):
        for indices in combinations(flips,n):
            ge+=5*sum(indices)<=9*n
            two+=abs(sum(flips)-2*sum(indices))>=abs(sum(flips))
    assert ge==ref["boundary"]["one"] and two==ref["zero"]["two"]
    assert ref["boundary"]["permutations"]==ref["zero"]["permutations"]==1024
    print("All table reconstructions, unique programs, replies and tail counts agree.")
    print("Format sensitivity (never modifies a stored field)")
    print(json.dumps(repaired,indent=1))
    for arm,rows in arm_scores.items():
        original=sum(x["warm"] for x in rows)
        print(arm,"strict / remove spacing / score cleaned positions")
        print(original,*(original+sum(x[key] for x in repaired if x["field"]=="values"
                               and x["arm"]==arm) for key in ("remove_spacing","per_position")))
    print("Exploratory leave-one-block-out gaps")
    print([round((sum(flips)-x)/(12*9),6) for x in flips])


if __name__=="__main__":
    main()
