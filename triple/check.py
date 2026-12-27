"""Recompute both stages of the C3 exclusion with Python and a C++17 compiler."""
import argparse
import os
from pathlib import Path
import subprocess
import sys
import tempfile

HERE=Path(__file__).resolve().parent

def main():
    opt=argparse.ArgumentParser(description=__doc__)
    opt.add_argument("--ubsan",action="store_true")
    args=opt.parse_args()
    with tempfile.TemporaryDirectory(prefix="tetra-cyclic-") as work:
        command=[sys.executable,"-B",str(HERE/"local.py")]
        local=subprocess.check_output(command,cwd=work,text=True)
        if local!=(HERE/"local.log").read_text():
            raise RuntimeError("linearized certificate log mismatch")
        print(local.splitlines()[-1],flush=True)
        binary=Path(work)/"intervals"
        build=[os.environ.get("CXX","c++"),"-std=c++17","-O3","-ffp-contract=off"]
        if args.ubsan:
            build+=["-fsanitize=undefined","-fno-sanitize-recover=all"]
        subprocess.run(build+[str(HERE/"global.cpp"),"-o",str(binary)],cwd=work,check=True)
        output=subprocess.check_output([str(binary)],cwd=work,text=True)
        print(output,end="")
        lines=output.splitlines()
        if len(lines)!=10 or not lines[-1].startswith("PASS all orientations"):
            raise ValueError("global coverage incomplete")
        leaves=0
        for i,row in enumerate(lines[1:9]):
            k,boxes,dual,near,depth=map(int,row.split())
            if k!=i or 16*(dual+near)!=15*boxes+1 or not 0<=depth<=28:
                raise ValueError("incorrect subdivision count")
            leaves+=dual+near
        if leaves!=int(lines[-1].split()[-1]):
            raise ValueError("leaf count mismatch")
        ref="sanitized.log" if args.ubsan else "global.log"
        if output!=(HERE/ref).read_text():
            print("The integer checks passed with a different subdivision from",ref)
        print("PASS triple")

if __name__=="__main__":
    main()
