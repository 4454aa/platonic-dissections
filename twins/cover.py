"""Use the strengthened local theorem (2^-19) on residual quaternion boxes.

Each row emitted by matched.cpp starts with chart, depth, four center
coordinates, and the anchor (0). Remaining float diagnostics are ignored.
"""
from itertools import permutations
from math import isqrt
from pathlib import Path
import re

H = ((1,1,1), (1,-1,-1), (-1,1,-1), (-1,-1,1))
M = 2**40


def ceil_sqrt(a, b=1):
    assert a >= 0 and b > 0
    return isqrt((a-1)//b) + 1 if a else 0


def radius(row):
    chart, d, w, x, y, z, anchor = row
    assert 0 <= chart < 8 and d == 27 and anchor == 0
    q = w, x, y, z
    assert q[chart % 4] == 2**d and max(map(abs, q)) == 2**d
    assert all(q[i] % 2 == 1 for i in range(4) if i != chart % 4)
    n = sum(v*v for v in q)
    sign = 1 if chart < 4 else -1
    B = ((n-2*(y*y+z*z), 2*(x*y-w*z), 2*(x*z+w*y)),
         (2*(x*y+w*z), n-2*(x*x+z*z), 2*(y*z-w*x)),
         (2*(x*z-w*y), 2*(y*z+w*x), n-2*(x*x+y*y)))
    # N/(4n) is the exact central orthogonal matrix in barycentric coordinates.
    N = [[n + sign*sum(u[i]*v[j]*B[i][j] for i in range(3) for j in range(3))
          for v in H] for u in H]
    dist2 = min(sum((N[i][j] - 4*n*(i == p[j]))**2
                    for i in range(4) for j in range(4)) for p in permutations(range(4)))
    return ceil_sqrt(M*M*dist2, (4*n)**2) + ceil_sqrt(12*M*M, n)


def account(line, residual):
    fields = {k:int(v) for k,v in re.findall(r"(\w+)=(\d+)", line)}
    assert 7*fields["box"] + 1 == 8*fields["leaf"]
    assert fields["open"] == len(residual) == len(set(residual))
    assert all(r[0] == fields["chart"] for r in residual)
    assert 0 <= fields["s"] < 6 and 0 <= fields["chart"] < 8
    radii = [radius(r) for r in residual]
    if max(radii, default=0) > M//(2**19):
        raise ValueError("A residual box lies outside the local theorem")
    return fields, max(radii, default=0)


def verify(log):
    records = {}
    for chunk in log.strip().split("\n\n"):
        line, *boxes = chunk.splitlines()
        assert line.startswith("s=")
        a, r = account(line, [tuple(map(int, row.split())) for row in boxes])
        key = (a["s"], a["chart"])
        assert key not in records
        records[key] = a,r
    if len(records) != 48:
        raise ValueError(f"Only {len(records)}/48 charts")
    print("PASS 48 charts, residual boxes within local theorem")
    for k in ("box","leaf","local","dual","open"):
        print(k, sum(a[k] for a, _ in records.values()))
    print("max residual radius <=", max(r for _,r in records.values()), "/", M)


def compact(raw):
    """Remove float diagnostics and sort the original, parallel first-pass log."""
    blocks = {}
    raw, end = raw.rstrip().rsplit("\n", 1)
    assert end == "Only 41/48 runs finished without an open leaf"
    for group in re.split(r'(?=^(?:s=|FAILED \d))',raw,flags=re.M):
        if not group.strip():
            continue
        match = re.match(r'(?:FAILED (\d+) (\d+) )?(s=(\d+) chart=(\d+).*? dual=\d+)',group)
        assert match and match[3].startswith("s=")
        key = int(match[4]), int(match[5])
        assert key not in blocks
        if match[1]:
            assert (int(match[1]), int(match[2])) == key
        boxes = []
        for row in group[match.end():].strip().splitlines():
            assert len(row.split()) == 15
            boxes.append(tuple(map(int, row.split()[:7])))
        assert bool(boxes) == bool(match[1])
        account(match[3], boxes)
        blocks[key] = match[3] + "".join("\n" + " ".join(map(str, b)) for b in boxes)
    return "\n\n".join(blocks[k] for k in sorted(blocks)) + "\n"


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    saved = Path(__file__).with_name("matched.log").read_text()
    assert compact(Path(__file__).with_name("first_pass.log").read_text()) == saved
    verify(saved)
