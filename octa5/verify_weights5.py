"""Check the exact Fourier certificates in Z[w], w^2 - w + 1 = 0."""
from itertools import permutations, product
from pathlib import Path
import json

DIR = Path(__file__).resolve().parent
W = sorted(tuple(s * x for s, x in zip(signs, perm))
           for signs in product((-1, 1), repeat=3)
           for perm in permutations((1, 3, 5)))
POWERS = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1))


def verify():
    data = json.loads((DIR / 'weights5.json').read_text())
    templates = (DIR / 'families5.txt').read_text().splitlines()
    checked = []
    for rows, weights in data:
        if not all(type(t) is int for item in weights for t in item):
            raise ValueError('integer weights required')
        if any(j < 0 or j >= 48 for j, _, _ in weights):
            raise ValueError('frequency index out of bounds')
        score = (sum(a for _, a, _ in weights), sum(b for _, _, b in weights))
        if score == (0, 0):
            raise ValueError('zero total')
        for index in rows:
            values = list(map(int, templates[index - 1].split()))
            groups = [values[i:i+3] for i in range(0, len(values), 3)]
            if len(groups) != 5 or any(sorted(map(abs, g)) != [1, 2, 3] for g in groups):
                raise ValueError('invalid template')
            coeff = {p: (0, 0) for p in W}
            for j, a, b in weights:
                u = W[j]
                for k, g in enumerate(groups):
                    q = tuple(u[i-1] if i > 0 else -u[-i-1] for i in g)
                    exponent = 0 if k < 3 else (q[0] + q[1]) // 2
                    c, d = POWERS[exponent % 6]
                    r, s = coeff[q]
                    coeff[q] = (r + a*c - b*d, s + a*d + b*c + b*d)
            if any(v != (0, 0) for v in coeff.values()):
                raise ValueError(('nonzero coefficient', index))
            checked.append(index)
        print('PASS rows', rows, 'total weight', score)
    if sorted(checked) != [2, 3, 4, 5, 6, 7, 8, 10, 12, 14, 16]:
        raise ValueError('certificate list mismatch')


if __name__ == '__main__':
    verify()
