"""Second evaluation of the development sample. Uses no functions from the generator.

Evaluate prefix strings using a stack and use a bitset of candidates. The same
stream and enumeration order are needed for the first-match tie-break.
"""
from collections import Counter
from itertools import permutations
import json
import random
from pathlib import Path


def codes():
    for outer,inner in permutations("ABC",2):
        for side in range(2):
            for x,y,z in permutations("xyz"):
                yield outer+(inner+x+y+z if side==0 else x+inner+y+z)


def value(program, bank, xyz):
    stack=[]
    for c in reversed(program):
        if c in "xyz":
            stack.append(xyz["xyz".index(c)])
        else:
            row=stack.pop()
            col=stack.pop()
            stack.append(bank[c][row][col])
    assert len(stack)==1
    return stack[0]


def main():
    target=json.loads(Path(__file__).with_name("dev.json").read_text(encoding="ascii"))
    pool=list(codes())
    assert len(set(pool))==len(pool)==72
    n=16384
    draws=random.Random(431775)
    domain=[(x,y,z) for x in range(7) for y in range(7) for z in range(7)
            if len(set([x,y,z]))==3]
    counts=[Counter() for _ in range(6)]
    test=[0]*6
    work=[]
    flaw=Counter()
    for _ in range(n):
        bank={c:[draws.sample(range(7),k=7) for j in range(7)] for c in "ABC"}
        correct=draws.randrange(len(pool))
        triples=draws.sample(domain,k=18)
        key=[value(pool[correct],bank,t) for t in triples]
        alive=(1<<72)-1
        wins=[0]*72
        scored={}
        cost=0
        for j in range(6):
            cost+=alive.bit_count()
            for i,program in enumerate(pool):
                if value(program,bank,triples[j])==key[j]:
                    wins[i]+=1
                else:
                    alive &= ~(1<<i)
            assert (alive>>correct)&1
            counts[j][str(alive.bit_count())]+=1
            leader=(alive&-alive).bit_length()-1
            if leader not in scored:
                scored[leader]=sum(value(pool[leader],bank,q)==a
                                   for q,a in zip(triples[6:],key[6:],strict=True))
            test[j]+=scored[leader]
        work.append(cost)
        wins[correct]=-1
        flaw[str(max(wins))]+=1
    assert counts==target["surviving_histograms"]
    assert [c["1"] for c in counts]==target["unique"]
    assert test==target["correct_by_first_match"] and counts[-1]==target["final"]
    assert (min(work),max(work),sum(work))==tuple(target["work"][s] for s in ("min","max","total"))
    assert flaw==target["wrong_best_agreement"] and target["evaluations_if_no_elimination"]==72*6*n
    print("Stack and bitset check agrees for all aggregate values.")
    # Negative / positive controls on known projection tables.
    row=[[i]*7 for i in range(7)]
    col=[list(range(7)) for i in range(7)]
    bank={"A":row,"B":col,"C":row}
    assert value("ABxyz",bank,(2,4,5))==4
    assert value("AxByz",bank,(2,4,5))==2
    all_same={c:[[0]*7 for _ in range(7)] for c in "ABC"}
    assert sum(all(value(code,all_same,item)==0 for item in domain) for code in pool)==72
    print("Nested order and non-identifiability controls passed.")


if __name__=="__main__":
    main()
