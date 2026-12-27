"""Replay selected finite checks. See REPRODUCE.md for scope and requirements."""
import argparse
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
PY = [sys.executable, "-B"]
CXX = [os.environ.get("CXX", "c++"), "-O3", "-std=c++17", "-UNDEBUG"]
GROUPS = ("examples", "connected", "families", "logic", "five", "angles",
          "groups", "seven", "grid", "counts", "sat", "smt")


def run(args, **kw):
    print("+", " ".join(map(str, args)), flush=True)
    return subprocess.run(args, cwd=ROOT, check=True, **kw)


def py(*args, **kw):
    return run([*PY, *args], **kw)


def replay(group, tmp):
    def build(name):
        exe = tmp / Path(name).stem
        run([*CXX, name + ".cpp", "-o", exe])
        return exe

    if group == "examples":
        py("verify.py")
        py("certificates/connected.py")
        py("five/check.py")
        py("tetra7/check.py", "--original")
        py("tetra7/backward.py")
        py("octa5/check.py")
        py("eleven/check.py")
        py("eleven/double.py")
    elif group == "connected":
        py("connected/recheck.py")
    elif group == "families":
        for name in ("check", "check_even", "check_connected"):
            py("unbounded/" + name + ".py")
        py("golden/check_all.py", "--joins")
        for name in ("check18", "check_i18", "check6"):
            py("smallgold/" + name + ".py")
        py("fortyfive/check.py")
    elif group == "logic":
        for name in ("flags", "reduction", "switches"):
            py("decidability/check_" + name + ".py")
    elif group == "five":
        py("tetra5/verify.py", "--ubsan")
        py("pairs/verify.py", "--ubsan")
    elif group == "angles":
        py("arcs/check.py", "--jobs", "1", "--ubsan")
    elif group == "groups":
        py("finite/four.py")
        py("tilted/classes.py")
        for prog, generator in (("finite/two", "finite/export.py"),
                                ("tilted/fixed", "tilted/generate.py")):
            data = py(generator, stdout=subprocess.PIPE).stdout
            run([build(prog)], input=data)
    elif group in ("seven", "grid"):
        if group == "seven":
            for name in ("twogroups", "icosa", "icosa_vertices", "icosa_pair"):
                py("tetra7/" + name + ".py")
            names = ("anchors", "midpoints", "oriented", "icosa_one", "twist_one", "twist_pair")
        else:
            names = ("coarsest", "nextgrid")
        for name in names:
            run([build("tetra7/" + name)])
    elif group == "counts":
        for name in ("t11_corner", "t11_ratio", "vertex_counts", "vertex_replacements"):
            py("unbounded/check_" + name + ".py")
        exe = build("unbounded/check_vertices")
        for k in ("11", "13"):
            run([exe, k])
        run([build("unbounded/check_vertex_c3")])
        run([build("unbounded/check_t21")])
        out = run([build("unbounded/check_t21_caps")], stdout=subprocess.PIPE).stdout
        if out != (ROOT / "unbounded/t21_caps.txt").read_bytes():
            raise ValueError("Unexpected list of candidates for T21")
    elif group == "sat":
        py("octa5/check.py", "--models")
        py("unbounded/check_vertex_joint.py")
        py("unbounded/check_t21_residual.py")
    elif group == "smt":
        for poly, expected in (("T", "sat"), ("I", "unsat")):
            p = py("decidability/bounded.py", poly, "1", "1", "--solve",
                   "--timeout-ms", "60000", stdout=subprocess.PIPE, text=True)
            print(p.stdout)
            if p.stdout.split()[:1] != [expected]:
                raise RuntimeError(f"Expected {expected} for {poly} with a single tetrahedron")
    else:
        raise ValueError(group)


def main():
    if not __debug__ or sys.version_info < (3, 10):
        sys.exit("Use Python 3.10+ without -O")
    os.environ.pop("PYTHONOPTIMIZE", None)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("groups", nargs="+", choices=(*GROUPS, "all"))
    groups = parser.parse_args().groups
    for group in GROUPS if "all" in groups else groups:
        with TemporaryDirectory(prefix="dissections-") as tmp:
            replay(group, Path(tmp))
        print("PASS group", group, flush=True)


if __name__ == "__main__":
    main()
