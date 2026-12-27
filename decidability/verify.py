"""Run the finite checks in clean processes. Python 3.10+, no extra packages.
Use --z3 for nine optional SMT runs. Use --local to skip ../golden dependencies.
"""
from argparse import ArgumentParser
from pathlib import Path
import subprocess
import sys

HERE=Path(__file__).resolve().parent

def run(path, *opts):
    print("\n==", path,*opts,"==", flush=True)
    script=HERE / path
    subprocess.run([sys.executable, "-B", str(script), *opts],check=True,cwd=script.parent)

if __name__=="__main__":
    if not __debug__: raise SystemExit("Run without -O.")
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--z3",action="store_true")
    parser.add_argument("--local",action="store_true")
    args=parser.parse_args()
    run("check_bounded.py",*(["--z3"] if args.z3 else []))
    run("check_discrete.py")
    for name in ("icosa-five", "cube-two-thirds"):
        run("certify.py",f"examples/{name}.json",f"checks/certificates/{name}.json")
    run("check_flags.py")
    run("check_parity.py")
    run("check_stabilizers.py")
    run("check_axes.py","--check")
    run("check_octa_axis.py")
    run("check_octa_seven.py")
    run("check_octa_plane.py")
    run("check_cube.py")
    run("check_board.py")
    run("check_matrix.py")
    run("check_fractional.py")
    if not args.local:
        run("../golden/check_paths.py")
        run("check_reduction.py")
        run("check_switches.py")
    print("\nFinite checks passed. These tests do not formalize the general proofs.")
