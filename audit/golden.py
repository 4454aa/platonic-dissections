"""Supplemental sampling of D32 and a full mod-5 character enumeration for D50."""
from collections import Counter
from itertools import product
from pathlib import Path
from random import Random
import sys

if not __debug__:
    raise SystemExit("Do not disable assertions.")
ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "smallgold"), str(ROOT / "golden" / "d32")]
from check50 import rows, DEN, ring, WORDS, S
from joins import Q, mixed, middle, point, triple


def ambient(z):
    return tuple(sum(x*y for x,y in zip(z, col)) for col in zip(*rows))


def full_characters():
    assert DEN == 8  # basis change invertible modulo 5
    directions = list(map(ambient, S.values()))
    rings = [[ambient(v) for v in ring(word)] for word in WORDS]
    counts = [0, 0, 0, 0]
    for c in product(range(5), repeat=6):
        def value(z):
            return sum(x*y for x,y in zip(c,z)) % 5
        counts[0] += 1
        if 0 in map(value, directions):
            continue
        counts[1] += 1
        for j, sites in enumerate(rings, 2):
            if Counter(map(value, sites)) != {i:14 for i in range(5)}:
                break
            counts[j] += 1
    assert counts == [15625, 1816, 24, 0]
    print("PASS D50 full character counts", counts, flush=True)


def windows():
    r = Random(375679)
    for i in range(18):
        phase = tuple(Q(v, 0, 1000003) for v in r.sample(range(1,1000003), 3))
        height = Q(1800000+r.randrange(1,1000), 0, 100000)
        mixed(phase, i%2+3, (i//2)%2+3)
        middle(phase)
        point(phase, height)
        triple(phase, height)
    print("PASS D32 18 sampled phases, 72 windows")


if __name__ == "__main__":
    full_characters()
    windows()
