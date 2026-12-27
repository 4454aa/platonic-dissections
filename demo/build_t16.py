"""Embed the checked T16 export and produce a standalone viewer."""
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
table = json.loads((HERE.parent/'connected/examples/T16.json').read_text())
assert (table['k'], table['poly'], table['N'], table['denominator']) == (16, 'T', 8, 144)
assert len(table['cells']) == 3096
# These bounds keep homogeneous orientation tests exact in JavaScript.
for cell in table["cells"]:
    for axis in zip(*cell):
        assert max(axis)-min(axis) <= 84
for m, t in table["maps"]:
    for row in m:
        assert sorted(map(abs, row)) == [0, 0, 1]
    for cell in table["cells"]:
        for v in cell:
            w = [sum(x*y for x,y in zip(v, row))+144*z for row,z in zip(m,t)]
            assert max(map(abs, w)) <= 576
payload = json.dumps(table, separators=(',', ':'))
assert '<' not in payload
source = (HERE/'t16.template.html').read_text()
assert source.count('__T16_JSON__') == 1
out = HERE.parent/'docs/t16.html'
html = source.replace('__T16_JSON__', payload)
if '--check' in sys.argv:
    if out.read_text() != html:
        raise SystemExit("Rebuild docs/t16.html")
    print("PASS T16 viewer matches coordinate table and template")
else:
    out.write_text(html)
