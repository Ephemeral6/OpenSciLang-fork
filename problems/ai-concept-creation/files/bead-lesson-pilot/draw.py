"""Generate four fresh sheets after lessons are sealed. Never overwrite previous draws."""
from pathlib import Path
import hashlib
import json
import random
import secrets
from loom import generate


def arrangement(seeds):
    r = random.Random(84081)
    order, sheets = {}, {}
    for group, seed in seeds.items():
        options = ["blank", "exhort", "generic", "ablated", "lesson", "wrong"]
        r.shuffle(options)
        order[group] = options
        sheets[group] = generate(seed, width=4)
    return order, sheets


if __name__ == "__main__":
    blob = Path("arms.json").read_bytes()
    arms = json.loads(blob)
    for key, texts in arms.items():
        assert len(set(len(texts[k]) for k in ("generic","lesson","wrong","ablated"))) == 1
        assert "null" not in "".join(texts.values())
    digest = hashlib.sha256(blob).hexdigest()
    seeds = {f"H{i}": secrets.randbits(32) for i in range(1, 5)}
    order, sheets = arrangement(seeds)
    for path, data in (("draw.json", dict(arm_sha256=digest, seeds=seeds, order=order)),
                       ("held.json", sheets)):
        with open(path, "x", encoding="utf-8", newline="\n") as fh:
            json.dump(data, fh, indent=2)
            fh.write("\n")
        print(json.dumps(data))
