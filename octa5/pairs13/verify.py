"""Recompile the 13-piece two-center exclusion and retest the SAT cases."""
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
PROGRAMS = ("dominant", "edge12", "edge94", "edge76")


def main():
    lines, stats = [], []
    with TemporaryDirectory() as build:
        for stem in PROGRAMS:
            print("Compiling and running", stem, flush=True)
            exe = str(Path(build) / stem)
            subprocess.run(["c++", "-std=c++17", "-O3", "-Wall", "-Wextra",
                            "-pedantic", stem + ".cpp", "-o", exe], cwd=HERE, check=True)
            p = subprocess.run([exe], cwd=HERE, text=True, capture_output=True, check=True)
            lines.extend(tuple(map(int, line.split())) for line in p.stdout.splitlines())
            stats.append(p.stderr)
            print(p.stderr, end="", flush=True)
    cases = "".join(f"{f} {a} {b}\n" for f, a, b in sorted(lines))
    if cases != (HERE / "cases.txt").read_text():
        raise ValueError("cases.txt mismatch")
    for engine in ("g4", "cadical195"):
        print("Checking", len(lines), "residual cases with", engine, flush=True)
        p = subprocess.run([sys.executable, "-B", "finish.py", engine],
                           cwd=HERE, stdout=subprocess.PIPE, text=True, check=True)
        stats.append(engine + "\n" + p.stdout)
        print(p.stdout, end="", flush=True)
    if "".join(stats) != (HERE / "summary.txt").read_text():
        raise ValueError("summary.txt mismatch")
    print("PASS O13 under the stated two-center hypothesis", flush=True)


if __name__ == "__main__":
    main()
