"""Replay completed T7 restrictions added since v0.1.0, omitting the open search."""
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

folder = Path(__file__).resolve().parents[1] / "tetra7"
mismatch = []
with TemporaryDirectory() as tmp:
    for name in ("axis_prime", "finite_three", "extra_minor", "first_order", "four_a4", "finite_pair"):
        print("Checking", name, flush=True)
        exe = str(Path(tmp)/name)
        subprocess.run([os.getenv("CXX", "c++"), "-O3", "-std=c++17", "-UNDEBUG",
                        name+".cpp", "-o", exe], cwd=folder, check=True)
        r = subprocess.run([exe], cwd=folder, check=True, stdout=subprocess.PIPE, text=True)
        ref = (folder/(name+".log")).read_text()
        print(r.stdout[-360:].rstrip(), flush=True)
        if r.stdout.split() != ref.split():
            mismatch.append(name)
            print("Output differs from stored transcript. Compare both results for", name, flush=True)
            print(r.stdout, flush=True)
        else:
            print("PASS transcript", name, flush=True)
if mismatch:
    raise SystemExit(f"Review changed transcripts: {mismatch}")
