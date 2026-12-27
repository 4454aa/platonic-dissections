"""Run the finite checks used in golden/. Requires the Python standard library."""
from argparse import ArgumentParser
from pathlib import Path
from subprocess import run
import sys

HERE = Path(__file__).resolve().parent
CHECKS = (
    "verify.py",
    "check_paths.py",
    "check_bars.py",
    "check_star80.py",
    "check_star160.py",
    "check_d80.py",
    "check_proper.py",
    "check15.py",
    "check_d12.py",
    "check_i12.py",
    "check_i32.py",
    "d32/check.py",
    "fourteen/check.py",
)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--joins", action="store_true",
                        help="also test four D80 boards and twelve D32 windows")
    args = parser.parse_args()
    if not __debug__ or sys.version_info < (3, 10):
        raise SystemExit("Use Python 3.10+ without -O.")
    names = CHECKS + (("check_d80_join.py", "d32/joins.py") if args.joins else ())
    for name in names:
        print(f"\n[{name}]", flush=True)
        run([sys.executable, "-E", "-B", str(HERE / name)],
            cwd=HERE, check=True)
    print(f"All {len(names)} finite checking scripts passed.")


if __name__ == "__main__":
    main()
