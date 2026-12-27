"""Re-run the finite checks cited by the smallgold manuscripts."""
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
FILES = ("check6.py", "check18.py", "check_i18.py", "check42.py", "check_i6.py", "check50.py")


if __name__ == "__main__":
    if sys.version_info < (3, 10) or not __debug__:
        raise SystemExit("Use Python 3.10+ without -O.")
    for file in FILES:
        print(f"--- {file} ---", flush=True)
        subprocess.run([sys.executable, "-B", str(HERE / file)], check=True)
    print("All listed finite checks passed.")
