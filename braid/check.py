"""Check the aligned 3+1 classification, the eighteen and the four layouts.

The other two computed cases use hinge/check.py, the three-tip lemma uses
regular/check.py.  Run those separately for a full check.
"""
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
    for script in ['listing.py', 'shell.py']:
        subprocess.run([sys.executable, '-B', str(HERE / script)], check=True)
    with tempfile.TemporaryDirectory() as temp:
        for case in ('two', 'near', 'global'):
            target = Path(temp) / case
            subprocess.run([os.environ.get('CXX', 'c++'), *flags,
                            str(HERE / (case+'.cpp')), '-o', str(target)], check=True)
            subprocess.run([str(target)], check=True)
    print('PASS classification and both computed families in braid')


if __name__ == '__main__':
    main()
