"""Lossless compact form of octa7.json. Requires only the standard library."""
from collections import defaultdict
from itertools import permutations, product
from pathlib import Path
import json

from verify7 import verify

DIR = Path(__file__).resolve().parent
FLAGS = sorted(tuple(a*b for a, b in zip(ranks, signs))
               for ranks in permutations((1, 2, 3))
               for signs in product((-1, 1), repeat=3))


def encode(rows):
    masks = defaultdict(int)
    for u, f in rows:
        masks[tuple(u)] |= 1 << FLAGS.index(tuple(f))
    dictionary = sorted(set(masks.values()))
    return {"masks": [format(t, "012x") for t in dictionary],
            "cells": [[*u, dictionary.index(t)] for u, t in sorted(masks.items())]}


def expand(compact):
    masks = [int(s, 16) for s in compact["masks"]]
    return [[[x, y, z], list(flag)] for x, y, z, h in compact["cells"]
            for i, flag in enumerate(FLAGS) if masks[h] & (1 << i)]


if __name__ == "__main__":
    compact = json.loads((DIR / "octa7short.json").read_text())
    rows = json.loads((DIR / "octa7.json").read_text())
    if encode(rows) != compact or expand(compact) != rows:
        raise ValueError("compact certificate mismatch")
    print("PASS", len(compact["cells"]), "centers", len(compact["masks"]), "masks")
    verify()
