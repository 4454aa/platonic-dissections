"""Recheck all published finite claims here without editing the source files."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile


BASE = Path(__file__).resolve().parent
PY = (sys.executable, '-B')
CONNECTED = ('T9 T15 T18 T36 T48 T60 '
             'O9 O10 O14 O15 O18 O20 O28 O30 O32 O36 O72 O96 O120').split()


def run(*args, output=None):
    print('+', *map(str, args), flush=True)
    subprocess.run(args, cwd=BASE, check=True, stdout=output)


def positive(tmp):
    run(*PY, "check_o27.py", "--full")
    for script in ("check_grid", "check_grid_box", "check_grid_family"):
        run(*PY, script + ".py")
    names = [BASE / 'proofs' / (entry + '.json') for entry in CONNECTED]
    names.extend(sorted((BASE / "mixed").glob("*.json")))
    run(*PY, 'check.py', '--full', *names)
    run(*PY, 'export.py', '--audit', *names)
    for name in ('T15', 'O96'):
        # The short recipes and the stored solutions need not agree.
        short = tmp / (name + '.json')
        with short.open('w') as stream:
            run(*PY, 'compact.py', name, output=stream)
        run(*PY, 'check.py', '--full', short)
        regenerated = tmp / (name + '-3d.json')
        with regenerated.open('w') as stream:
            run(*PY, 'export.py', name, output=stream)
        if json.loads(regenerated.read_text()) != json.loads(
                (BASE / 'examples' / (name + '.json')).read_text()):
            raise ValueError(f'Inconsistent 3D file for {name}')
    for file in sorted((BASE / "mixed").glob("*.json")):
        original = BASE / "examples" / file.name
        if original.is_file():
            regenerated = tmp / (file.stem + "-3d.json")
            with regenerated.open("w") as stream:
                run(*PY, "export.py", file, output=stream)
            if json.loads(regenerated.read_text()) != json.loads(original.read_text()):
                raise ValueError(f'Inconsistent 3D file for {file.stem}')
    extra = [BASE / 'doubled' / (name[0] + str(2*int(name[1:])) + '.json')
             for name in CONNECTED]
    run(*PY, '../verify.py', *extra, *sorted((BASE / 'candidates').glob('*.json')))


def negative(tmp):
    for name in ('tetrahedron14_corner', 'octahedron11_three', 'octahedron21'):
        run(*PY, name + '.py')
    for name in ('anchor_obstruction', 'tetrahedron_vertex_mixed',
                 'tetrahedron_two_groups', 'tetrahedron_two_mixed', 'octahedron7', 'octahedron11_mixed',
                 'octahedron7_unique', 'octahedron7_edge',
                 'octahedron21_axes', 'octahedron21_all'):
        executable = tmp / name
        run(os.environ.get('CXX', 'c++'), '-O3', '-std=c++17', '-Wall', '-Wextra',
            name + '.cpp', '-o', executable)
        run(executable)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('part', choices=('all', 'positive', 'negative'),
                    nargs='?', default='all')
    args = ap.parse_args()
    with tempfile.TemporaryDirectory() as directory:
        if args.part != 'negative':
            positive(Path(directory))
        if args.part != 'positive':
            negative(Path(directory))
    print('PASS', args.part)


if __name__ == '__main__':
    main()
