"""Replay the centered and near-permutation parts of the matched C4 argument."""
import argparse
import itertools
import os
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ubsan", action="store_true")
    args = parser.parse_args()
    centered = subprocess.check_output([sys.executable, "-B", str(HERE / "center.py")], text=True)
    if centered != (HERE / "center.log").read_text():
        raise RuntimeError("Unexpected centered propagation counts")
    print(centered, end="")
    flags = ["-std=c++17", "-O3"]
    if args.ubsan:
        flags += ["-fsanitize=undefined", "-fno-sanitize-recover=all"]
    with tempfile.TemporaryDirectory() as tmp:
        target = Path(tmp) / "local"
        subprocess.run([os.environ.get("CXX", "c++"), *flags, str(HERE / "local.cpp"),
                        "-o", str(target)], check=True)
        replay = subprocess.run([str(target)], text=True, capture_output=True)
    print(replay.stderr, end="")
    if replay.stdout:
        print(replay.stdout, end="")
        raise RuntimeError("Unresolved leaves")
    replay.check_returncode()
    lines = replay.stderr.splitlines()
    assert lines[-1] == "All 36 local pairs excluded."
    pp = ["0" + "".join(p) for p in itertools.permutations("123")]
    ss = ["2" + "".join(s) for s in itertools.permutations("013")]
    assert len(lines) == 43
    for i, s in enumerate(ss):
        part = lines[i*7:i*7+7]
        assert [x.split()[:2] for x in part[:6]] == [["p", p] for p in pp]
        assert part[6].startswith("s " + s + " ") and part[6].endswith(" open 0")
    print("PASS C4 matched local checks only")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    main()
