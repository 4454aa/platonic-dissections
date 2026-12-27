"""Verify both four-cycle exclusions. Run from any working directory."""
from pathlib import Path
import argparse
import os
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--ubsan', action='store_true', help='Check undefined behavior')
    args = parser.parse_args()
    flags = ['-std=c++17', '-O3']
    if args.ubsan:
        flags += ['-fsanitize=undefined', '-fno-sanitize-recover=all']
    subprocess.run([sys.executable, '-B', str(HERE / 'special.py')], check=True)
    with tempfile.TemporaryDirectory() as temp:
        for case in ('local', 'global'):
            target = Path(temp) / case
            subprocess.run([os.environ.get('CXX', 'c++'), *flags,
                            str(HERE / (case+'.cpp')), '-o', str(target)], check=True)
            subprocess.run([str(target)], check=True)
    print('PASS both four-cycle layouts')


if __name__ == '__main__':
    main()
