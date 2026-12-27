"""Reproduce the full matched-tip search only. Also run twins/check.py for the local lemma."""
from concurrent.futures import ThreadPoolExecutor, as_completed
import argparse
import itertools
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from cover import account, verify

HERE = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ubsan", action="store_true")
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--s", type=int, choices=range(6))
    parser.add_argument("--chart", type=int, choices=range(8))
    args = parser.parse_args()
    flags = ["-std=c++17", "-O3"]
    if args.ubsan:
        flags += ["-fsanitize=undefined", "-fno-sanitize-recover=all"]
    runs = [(i, j) for i, j in itertools.product(range(6), range(8))
            if args.s in (None, i) and args.chart in (None, j)]
    with tempfile.TemporaryDirectory() as tmp:
        target = Path(tmp) / "matched"
        subprocess.run([os.environ.get("CXX", "c++"), *flags, str(HERE / "matched.cpp"),
                        "-o", str(target)], check=True)

        def run(s, chart):
            p = subprocess.run([str(target), str(s), str(chart)], text=True, capture_output=True)
            t = p.stderr.strip()
            boxes = [tuple(map(int, b.split()[:7])) for b in p.stdout.splitlines()]
            if p.returncode != int(bool(boxes)):
                print("FAILED", s, chart, t, flush=True)
                p.check_returncode()
                raise ValueError("Unexpected output")
            kv, high = account(t, boxes)
            assert (kv["s"], kv["chart"]) == (s, chart)
            return t + "".join("\n" + " ".join(map(str, b)) for b in boxes)

        lines = []
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            for task in as_completed([pool.submit(run, i, j) for i, j in runs]):
                result = task.result()
                print(result, end="\n\n", flush=True)
                lines.append(result)
    assert len(lines) == len(runs)
    if len(lines) == 48:
        verify("\n\n".join(lines))
    else:
        print("SUBSET", len(lines), "charts only")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    main()
