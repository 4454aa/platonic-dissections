"""Replay the continuous-angle exclusions. Python 3.10+, C++17 and GMP."""
import argparse
import contextlib
import io
import os
import subprocess
import sys
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from tempfile import TemporaryDirectory

if not __debug__:
    raise RuntimeError("Python assertions are required")
import generate
import exceptions
import symmetry

HERE = Path(__file__).resolve().parent
FIXED = HERE.parent / "tilted"

def execute(*args, data=None):
    return subprocess.run(list(map(str,args)), input=data, text=True,
                          stdout=subprocess.PIPE, check=True).stdout

def matrix_input(mode):
    with contextlib.redirect_stdout(io.StringIO()) as f:
        generate.build(mode)
    raw = f.getvalue()
    rows = raw.splitlines()
    m, a, p, q, n, size = map(int, rows[0].split())
    assert len(rows) == size + 1 and m == mode
    keep = []
    least = []
    for row in rows[1:]:
        k, j, *v = map(int, row.split())
        assert len(v) == 160 and k in (0,1) and j in (0,1)
        keep.append(k)
        least.append(j)
    allowed = {(r,s) for r in range(size) for s in range(size)
               if least[r] and not (keep[r] and keep[s])}
    assert len(allowed) == [2048,2048,720,4752][mode]
    return raw, allowed

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--ubsan", action="store_true")
    opts = ap.parse_args()
    cxx = [os.getenv("CXX","c++"), "-O3", "-std=c++17"]
    if opts.ubsan:
        cxx += ["-fsanitize=undefined", "-fno-sanitize-recover=all"]
    inc = []
    for path in (os.getenv("GMP_PREFIX"),"/opt/homebrew/opt/gmp","/usr/local/opt/gmp"):
        if path and (Path(path)/"include"/"gmpxx.h").exists():
            inc = ["-isystem",path+"/include", "-L"+path+"/lib"]
            break
    print("UBSan" if opts.ubsan else "Optimized", "with assertions", flush=True)
    symmetry.main()
    with TemporaryDirectory(prefix="tetra-angle-") as tmp:
        run, pick, fixed = [Path(tmp)/name for name in ("run","filter","fixed")]
        execute(*cxx, HERE/"filter.cpp","-o",pick)
        execute(*cxx, FIXED/"fixed.cpp","-o",fixed)
        execute(*cxx, *inc, HERE/"run.cpp","-lgmpxx","-lgmp","-o",run)
        print(execute(fixed,"--quarter",data=execute(sys.executable,"-B",FIXED/"generate.py","--quarter")),end="",flush=True)
        raw = execute(pick)
        out = io.StringIO()
        exceptions.process(io.StringIO(raw),out)
        selected = [set(),set()]
        for row in out.getvalue().splitlines():
            mode,r,s = map(int,row.split())
            selected[mode].add((r,s))
        payloads = []
        for mode in range(4):
            header, allowed = matrix_input(mode)
            pairs = selected[mode] if mode < 2 else allowed
            assert pairs <= allowed
            payloads.append(header+str(len(pairs))+"\n"+
                            "".join(f"{r} {s}\n" for r,s in sorted(pairs)))
        def worker(job):
            res = execute(run,job,data=payloads[min(job,3)])
            print(res,end="",flush=True)
        with ThreadPoolExecutor(max_workers=opts.jobs) as pool:
            list(pool.map(worker,range(5)))
    print("All five angular intervals and two 45-degree boundary lists passed.")

if __name__ == "__main__":
    main()
