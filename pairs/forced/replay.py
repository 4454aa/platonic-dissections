"""Regenerate and replay the finite cases with one or two forced edges."""
from pathlib import Path
from subprocess import run
import sys
from listing import classes, code, normalize_chain


def inputs():
    g = classes()
    assert sum(len(v) for v in g.values()) == 99
    assert set(g) == {"reciprocal", "common", "distance", "same", "integral",
                      "chain", "reverse", "empty"}
    for k in sorted(g):
        print(k, len(g[k]))
    for p in g["empty"]:
        print("remaining", code(p))
    rows = []
    for k in ("chain", "reverse"):
        for p in g[k]:
            if k == "chain":
                p = normalize_chain(p)
            rows.append(f"{k} {code(p)}\n")
    return rows


if __name__ == "__main__":
    assert __debug__
    rows = inputs()
    assert len(rows) == len(set(rows)) == 19
    result = run([str(Path(sys.argv[1]).resolve())], input="".join(rows),
                 check=True, text=True, stdout=-1)
    assert result.stdout == "".join(rows)
    print(result.stdout, end="")
    print("PASS")
