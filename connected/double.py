"""Derive a (possibly disconnected) dissection with twice as many copies."""
import json
import sys
from pathlib import Path

from check import BASE, parity, read, verify


def doubled(src):
    verify(src, verbose=False)
    doc = json.loads(src.read_text())
    n, total, maps, seeds = read(doc)
    swap = (1, 0, 2, 3)
    # Left composition with the same coordinate reflection exchanges the
    # two orientation classes of flags.
    images = maps + [(s, tuple(swap[x] for x in p), tuple(t[i] for i in swap))
                     for s, p, t in maps]
    if doc['poly'] == 'T':
        # For r=2 and s=+1, the two sides of a chamber transform in
        # exactly the same way. Use its lower-side tiling on both sides.
        prototype = [(b, p) for b, p, d in seeds[0]
                     if parity(p) == 1 and (total - sum(b) != 2 or d == -1)]
    else:
        prototype = [(b, p, d if total - sum(b) == 2 else 0)
                     for b, p, d in seeds[0] if parity(p) * d == 1]
    return dict(poly=doc['poly'], N=n, k=len(images), maps=images, prototype=prototype)


if __name__ == '__main__':
    dest = BASE / 'doubled'
    dest.mkdir(exist_ok=True)
    paths = [Path(arg) for arg in sys.argv[1:]] or sorted((BASE / 'proofs').glob('*.json'))
    for path in paths:
        data = doubled(path)
        out = dest / (data['poly'] + str(data['k']) + '.json')
        out.write_text(json.dumps(data, separators=(',', ':')) + '\n')
        print('Wrote', out.name)
