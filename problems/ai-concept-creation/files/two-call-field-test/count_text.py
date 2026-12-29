"""Optional text-length proxy check. tiktoken 0.10.0, o200k_base data."""
from pathlib import Path
import json
import tiktoken

assert tiktoken.__version__=="0.10.0"
encoder=tiktoken.get_encoding("o200k_base")
size=lambda x:len(encoder.encode(x))
tasks=json.loads(Path("sealed.json").read_bytes())["tasks"]
s=json.loads(Path("sessions.json").read_bytes())
arms=("T0","T1","T2","T3","F")
count={k:[[0,0,0],[0,0,0]] for k in arms}
for j,t in enumerate(tasks,1):
    for i,arm in enumerate(t["arms"],1):
        for pos,n in enumerate(t["prompts"]["lengths"]):
            r=s[f"W{j}s{i}_{pos+1}"]
            assert n==size(r["prompt"])
            count[arm][0][pos]+=n
            count[arm][1][pos]+=size(r["answer"])
print("Proxy tokens per arm (three turns). No provider or system overhead.")
for arm,(questions,answers) in count.items():
    print(arm,"prompts",questions,sum(questions),"replies",answers,sum(answers))
