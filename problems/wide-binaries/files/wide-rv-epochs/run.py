"""Local analysis only. Run on verified private inputs; write to a new directory.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import argparse
from pathlib import Path

import motion
import photometry
import scaling
import spectra
from data import HERE, load


def run(folder, out, files):
    selection, tables = load(folder, files)
    out.mkdir(parents=True, exist_ok=False)
    motion.run(selection, tables, out)
    scaling.run(selection, tables, out)
    photometry.run(selection, tables, out)
    spectra.run(selection, tables, out)
    print("Computed", len(list(out.glob("*.csv"))), "tables in a new directory")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("inputs", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--files", default=HERE.parent, type=Path)
    a = p.parse_args()
    run(a.inputs, a.output, a.files)
