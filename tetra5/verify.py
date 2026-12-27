"""Build and run the independent finite checks for tetrahedron five-way results.

Python 3 standard library and a C++17 compiler with signed 128-bit integers.
Runs one check at a time, without using cached binaries or the work directory.
"""
import argparse
import difflib
import os
from pathlib import Path
import shlex
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
CHECKS = [
    ("check", "check", ()),
    ("orientation", "orientation", ()),
    ("vertices", "vertices", ()),
    ("shared", "shared", ()),
    ("movers", "movers", ()),
    ("support", "support", ()),
    ("double", "double", ()),
    ("high", "high", ()),
    ("half", "half", ()),
    ("edge-large", "half", ("--edge",)),
    ("edge-small", None, ()),
    ("mixed", "mixed", ()),
    ("near-edge", None, ()),
    ("near", "near", ()),
    ("mirror", None, ()),
    ("pyramid", None, ()),
    ("centres", None, ()),
    ("limiting", None, ()),
    ("inversion", "inversion", ()),
    ("face-hit", None, ()),
    ("wide", "wide", ()),
    ("annulus", "annulus", ()),
    ("corner", "corner", ("corner.dat",)),
    ("gap", "gap", ("gap.dat",)),
    ("twist", "twist", ()),
    ("twistext", "twist", ("--extended",)),
]


def verify(args):
    todo = set(args.only or [name for name, _, _ in CHECKS])
    if todo - {name for name, _, _ in CHECKS}:
        raise SystemExit(f"Unknown check {sorted(todo - {name for name, _, _ in CHECKS})}")
    cxx = shlex.split(os.environ.get("CXX", "c++"))
    flags = ["-O3", "-std=c++17", "-UNDEBUG"]
    if args.ubsan:
        flags += ["-fsanitize=undefined", "-fno-sanitize-recover=all"]
    with tempfile.TemporaryDirectory(prefix="tetra5-") as tmp:
        for name, source, options in CHECKS:
            if name not in todo:
                continue
            print(f"Checking {name}", flush=True)
            if source:
                exe = Path(tmp) / source
                if not exe.exists():
                    subprocess.run([*cxx, *flags, str(HERE / f"{source}.cpp"),
                                    "-o", str(exe)], cwd=HERE, check=True)
                cmd = [str(exe), *options]
            else:
                cmd = [sys.executable, "-B", str(HERE / f"{name}.py"), *options]
            result = subprocess.run(cmd, cwd=HERE, check=True, text=True,
                                    stdout=subprocess.PIPE)
            actual = [s.rstrip() for s in result.stdout.splitlines()]
            reference = (HERE / f"{name}.log").read_text(encoding="utf-8")
            expected = [s.rstrip() for s in reference.splitlines()]
            if actual != expected or not actual or actual[-1] != "PASS":
                print("\n".join(difflib.unified_diff(expected, actual, lineterm="")))
                raise SystemExit(f"Check failed or transcript changed for {name}")
    print(f"PASS {len(todo)} finite checks. See INDEX.md for hypotheses and scope.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--ubsan", action="store_true", help="Enable the compiler's undefined-behavior sanitizer")
    ap.add_argument("--only", nargs="+", metavar="NAME", help="Check selected transcript names")
    verify(ap.parse_args())
