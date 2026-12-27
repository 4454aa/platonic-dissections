"""Replay the finite checks from this directory, with no external Python packages."""
from argparse import ArgumentParser
from pathlib import Path
import os
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent


def replay(name, command):
    env = dict(os.environ)
    env.pop("PYTHONOPTIMIZE", None)
    result = subprocess.run(command, cwd=HERE, text=True, check=True,
                            stdout=subprocess.PIPE, env=env)
    expected = (HERE / (name + ".log")).read_text(encoding="utf-8")
    if not result.stdout.endswith("PASS\n") or result.stdout != expected:
        print(result.stdout, end="")
        raise RuntimeError(f"{name} did not reproduce {name}.log")
    print(f"{name} PASS", flush=True)


def main():
    parser = ArgumentParser()
    parser.add_argument("--ubsan", action="store_true",
                        help="compile C++ with undefined behavior sanitizer")
    parser.add_argument("--cxx", default=os.getenv("CXX", "c++"))
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument("--quick", action="store_true",
                           help="skip the longer gap, forced-edge and global checks")
    selection.add_argument("--only", choices=("inside", "check", "three", "profile", "gap", "same", "forced", "near", "global", "audit", "v4"),
                           help="replay just one check")
    args = parser.parse_args()
    if args.only in (None, "audit"):
        replay("audit", [sys.executable, "-B", "residual/audit.py"])
    if args.only in (None, "v4"):
        replay("v4/fixed", [sys.executable, "-B", "v4/fixed.py"])
    for name in ("inside", "check"):
        if args.only in (None, name):
            replay(name, [sys.executable, "-B", name + ".py"])
    flags = ["-O3", "-std=c++17", "-Wall", "-Wextra"]
    if args.ubsan:
        flags += ["-fsanitize=undefined", "-fno-sanitize-recover=all"]
    with tempfile.TemporaryDirectory(prefix="tetra-pairs-") as temp:
        sources = {"three": "three.cpp", "profile": "profile.cpp",
                   "near": "residual/local.cpp", "same": "forced/same.cpp",
                   "forced": "forced/check.cpp", "global": "residual/global.cpp",
                   "gap": "gap/check.cpp"}
        for name, source in sources.items():
            if args.only not in (None, name) or (args.quick and name in ("gap", "forced", "global")):
                continue
            target = str(Path(temp) / name)
            subprocess.run([args.cxx, *flags, source, "-o", target],
                           cwd=HERE, check=True)
            if name == "profile":
                replay(name, [sys.executable, "-B", "profile_check.py", target])
            elif name in ("gap", "forced"):
                replay(name, [sys.executable, "-B", name + "/replay.py", target])
            else:
                replay(name, [target])
    print("PASS")


if __name__ == "__main__":
    main()
