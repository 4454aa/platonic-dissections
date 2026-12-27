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
                        help="compile the C++ check with undefined behavior sanitizer")
    parser.add_argument("--cxx", default=os.getenv("CXX", "c++"))
    args = parser.parse_args()
    for name in ("inside", "check"):
        replay(name, [sys.executable, "-B", name + ".py"])
    flags = ["-O2", "-std=c++17", "-Wall", "-Wextra"]
    if args.ubsan:
        flags += ["-fsanitize=undefined", "-fno-sanitize-recover=all"]
    with tempfile.TemporaryDirectory(prefix="tetra-pairs-") as temp:
        for name in ("three", "profile"):
            target = str(Path(temp) / name)
            subprocess.run([args.cxx, *flags, name + ".cpp", "-o", target],
                           cwd=HERE, check=True)
            if name == "profile":
                replay(name, [sys.executable, "-B", "profile_check.py", target])
            else:
                replay(name, [target])
    print("PASS")


if __name__ == "__main__":
    main()
