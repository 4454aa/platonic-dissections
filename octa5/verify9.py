"""Exact finite verification of the octahedron 9-dissection certificate."""
from collections import Counter
from itertools import product
from pathlib import Path
import json

def all_cells():
    for i,j,k in product(range(-17,18), repeat=3):
        if abs(i)+abs(j)+abs(k)>=18: continue
        if not (i%2==j%2==k%2): continue
        if i%2==0 and (i+j+k)%4: continue
        for f in range(3):
            yield i,j,k,f

def images(i,j,k,f):
    for x,y,z in ((i,j,k),(-i,-j,-k),(i+4,-j,k)):
        yield x,y,z,f
        yield y,z,x,(f-1)%3
        yield z,x,y,(f-2)%3

def verify(src=Path(__file__).with_name('octa9.json')):
    rows=json.loads(Path(src).read_text())
    if not all(len(row)==4 and all(type(t) is int for t in row)
               and 0<=row[3]<=2 for row in rows):
        raise ValueError('invalid record')
    actual=Counter(t for row in rows for t in images(*row))
    expected=Counter(all_cells())
    if actual != expected:
        raise ValueError((actual-expected,expected-actual))
    print('PASS',len(rows),'x 9 =',len(expected), 'axis cells')
    counts = Counter(p[0]%2 for p in rows)
    print('prototype:',counts[0],'octahedron axis cells,',counts[1],'tetrahedron axis cells')

if __name__=='__main__':
    verify()
