"""Check the three-tip lemma for aligned 3+1. The C3 lemma is in triple/."""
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
    subprocess.run([sys.executable, '-B', str(HERE / 'local.py')], check=True)
    with tempfile.TemporaryDirectory() as temp:
        for case in ('scan', 'global'):
            target = Path(temp) / case
            subprocess.run([os.environ.get('CXX', 'c++'), *flags,
                            str(HERE / (case+'.cpp')), '-o', str(target)], check=True)
            s = subprocess.check_output([str(target)], text=True)
            print(s, end='')
            if case == 'scan':
                if s != (HERE / 'scan.log').read_text():
                    raise RuntimeError('classification mismatch')
            else:
                a = [list(map(int, row.split())) for row in s.splitlines()[1:-1]]
                assert [row[:2] for row in a] == [[k, j] for k in range(4) for j in range(8)]
                assert all(7*b + 1 == 8*(d + n) for _, _, b, d, n, _ in a)
                assert s.splitlines()[-1] == 'PASS leaves ' + str(sum(r[3]+r[4] for r in a))
    print('PASS aligned 3+1 three-tip checks')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    main()
