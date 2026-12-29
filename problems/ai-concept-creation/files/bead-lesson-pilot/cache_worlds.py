"""Cache exact component and existing labels for the pilot. Remove no input files."""
import json
from pathlib import Path
from loom import generate, setup, mass, words


def get(folder, block, cases):
    directory = Path(folder)
    directory.mkdir(parents=True, exist_ok=True)
    for index, w in enumerate(cases, 1):
        f = directory / f"{block}-{index}.json"
        if f.is_file():
            data = json.loads(f.read_text(encoding="utf-8"))
            if data["world"] != w:
                raise ValueError(f"{block} cache has a different world")
            yield w, data["base"], data["group"], data["stats"]
            continue
        base, group, stats = setup(w)
        ids = {}
        group = [ids.setdefault(p, len(ids)) for p in group]
        f.write_text(json.dumps(dict(world=w, base=base, group=group, stats=stats),
                                separators=(",", ":")), encoding="utf-8")
        yield w, base, group, stats


if __name__ == "__main__":
    import sys
    batches = {f"T{i}": generate(81300+i) for i in range(1, 5)}
    if len(sys.argv) > 1:
        batches = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
    for key, batch in batches.items():
        for i, (w, old, cc, stats) in enumerate(get("cache", key, batch), 1):
            print(key, i, w["moves"], stats, mass(cc), 1-mass(cc)/mass(old), flush=True)
