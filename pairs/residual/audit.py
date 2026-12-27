"""Check permutations, incidence identities, and stored chart counts separately."""
from collections import Counter
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
IDS = (17, 29, 41)
FOUR = range(4)
EDGES = tuple(combinations(FOUR, 2))


def read(name):
    return (HERE / name).read_text(encoding="utf-8").splitlines()


def audit_logs():
    rows = [r[7:-16] for r in read("global.log") if r.startswith("layout ")]
    assert len(set(rows)) == len(rows) == 3
    assert read("global.log") == [f"layout {p} 8 charts 0 open" for p in rows] + ["PASS"]
    assert sorted(rows) == [r[10:] for r in read("forced.log") if r.startswith("remaining ")]
    assert read("near.log") == [f"{p} 24" for p in sorted(rows)] + ["PASS"]
    return dict(zip(IDS, rows))


def perm(row):
    p = tuple(tuple(map(int, r)) for r in row.split())
    assert len(p) == 4 and all(sorted(q) == list(FOUR) for q in p)
    label = tuple(p[i][i] for i in FOUR)
    assert label == (0, 0, 1, 1)
    other = tuple(p[i].index(1 - label[i]) for i in FOUR)
    shift = [tuple(p[i ^ 1].index(j) for j in p[i]) for i in FOUR]
    sign = {tuple(FOUR): 1}
    front = list(sign)
    for q in front:
        for a in shift:
            r = tuple(a[j] for j in q)
            if r not in sign:
                sign[r] = -sign[q]
                front.append(r)
            else:
                assert sign[r] == -sign[q]
    neg = [q for q in sign if sign[q] == -1]
    assert all(q[i] != i for q in neg for i in FOUR)
    if len(neg) == 4:
        assert other == (1, 0, 0, 1)
        assert shift[0] == (1, 0, 3, 2) and shift[2] == (1, 2, 3, 0)
        assert all((-1)**(i + q[i]) == v for q, v in sign.items() for i in FOUR)
        counts = []
        for j in FOUR:
            counts.append(tuple(sum(p[i][j] == a for i in FOUR) for a in (0, 1)))
        assert counts == [(2, 1), (2, 1), (0, 1), (0, 1)]
        return 29
    assert len(neg) == 2
    assert other == (1, 3, 0, 2)
    assert shift[0] == shift[3] == (1, 3, 0, 2)
    assert shift[1] == shift[2] == (2, 0, 3, 1)
    assert [(label[j], label[other.index(j)]) for j in FOUR] == [
        (0, 1), (0, 0), (1, 1), (1, 0)]
    # x or y at the matching corner, plus one other corner of radius r-1.
    assert [(label[j], p[other.index(j)][j]) for j in FOUR] == [
        (0, 0), (0, 1), (1, 0), (1, 1)]
    edge = {}
    for i, j in EDGES:
        edge[i, j] = Counter(tuple(sorted((label[a], p[a][b]))) for a, b in ((i, j), (j, i)))
    assert edge[0, 1] == edge[0, 2] and edge[0, 3] == edge[1, 2] and edge[1, 3] == edge[2, 3]
    short = []
    for a in (0, 1):
        lo, hi = 2 * a, 2 * a + 1
        for b in FOUR:
            if a == b:
                continue
            first, second = p[lo].index(b), p[hi].index(b)
            paths = {tuple(sorted((lo, first))), tuple(sorted((hi, second)))}
            assert len(paths) == 2
            if paths in ({(0, 1), (0, 2)}, {(1, 3), (2, 3)}):
                assert first == a + 2
                assert (p[lo][hi], p[hi][lo]).count(b) <= 1
                short.append((a, b))
    faces = [Counter(p[i][j] for i in FOUR if i != j) for j in FOUR]
    if faces[0] == faces[2] and faces[1] == faces[3]:
        assert short == [(0, 2), (1, 2)]
        return 41
    assert short == [(0, 2), (1, 3)]
    return 17


def stats():
    lines = iter(read("global-stats.log"))
    total = Counter()
    for k in IDS:
        last = 0
        for j in range(8):
            r = next(lines).split()
            assert r[:-1] == f"layout {k} chart {j} cumulative certificates".split()
            assert last <= int(r[-1])
            last = int(r[-1])
        assert next(lines) == "depth cells split rejected-by-neighborhood open-set-clauses"
        depth = 0
        need = 8
        c = Counter(certificates=last)
        while need:
            d, n, split, near, cuts = map(int, next(lines).split())
            assert d == depth <= 24 and n == need
            assert 0 <= near <= n - split and split >= 0 and cuts >= 0
            if d < 4:
                assert split == n and near == cuts == 0
            c.update(cells=n, leaves=n - split, near=near, cuts=cuts)
            depth += 1
            need = 8 * split
        keys = "cells leaves near cuts certificates open".split()
        assert next(lines) == f"layout {k} " + " ".join(f"{j} {c[j]}" for j in keys)
        assert 7 * c["cells"] + 8 == 8 * c["leaves"]
        total.update(c)
        assert f"| {k} | " + " | ".join(str(c[j]) for j in keys) + " |" in read("global.md")
    assert next(lines, None) is None
    assert "| 合计 | " + " | ".join(str(total[j]) for j in keys) + " |" in read("global.md")
    print("charts", 8 * len(IDS), "cells", total["cells"], "leaves", total["leaves"])


if __name__ == "__main__":
    assert __debug__
    for key, data in audit_logs().items():
        assert perm(data) == key
    stats()
    print("PASS")
