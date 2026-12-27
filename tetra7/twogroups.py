"""Exact finite tests for the A4-invariant remainder theorem in twogroups.md."""
from itertools import combinations, permutations, product

I = range(4)
G = [p for p in permutations(I) if sum(i > j for i, j in combinations(p, 2)) % 2 == 0]
H = [p for p in G if p[0] == 0]
K = [(0, 1, 2, 3), (1, 0, 3, 2), (2, 3, 0, 1), (3, 2, 1, 0)]
ZERO = (0, 0)


def add(*args):
    return tuple(map(sum, zip(*args)))


def sub(x, y):
    return x[0] - y[0], x[1] - y[1]


def positive(x):
    # Sufficient for strict positivity at all lambda, mu > 0.
    return min(x) >= 0 and x != ZERO


def mul(p, q):
    return tuple(p[j] for j in q)


def inv(p):
    return tuple(p.index(i) for i in I)


def reps(k):
    # Enumerate the placements for B up to a common left rotation around its centre.
    choices = [[p for p in G if not k or 0 < p.index(j) < k] for j in I]
    seen = set()
    for ps in product(*choices):
        if ps not in seen:
            for g in G:
                seen.add(tuple(mul(g, ps[g.index(i)]) for i in I))
            yield ps


def consistent(rows, n):
    # Unresolved or consistent -> True. A forced contradiction -> False.
    state = [-1] * n
    changed = True
    while changed:
        changed = False
        for row in rows:
            ones = free = 0
            for x in row:
                ones += state[x] == 1
                free += state[x] < 0
            if ones > 1 or not (ones or free):
                return False
            if free and (ones or free == 1):
                for x in row:
                    if state[x] < 0:
                        state[x] = 1 - ones
                        changed = True
    return True


def run(k, D, a, alphabet, words):
    if k == 0:  # t=a>0, d=D+t
        t = a
        d = add(D, t)
        v = (ZERO, d, ZERO, ZERO)
        limit = add(d, d, d, t)
    else:       # t=0, a=min(v), D=max(v)-a
        t = ZERO
        v = (a,) * k + (add(a, D),) * (4 - k)
        d = add(*v)
        limit = add(d, d) if k == 2 else add(*([a] * 16))
        if k == 3 and positive(sub(D, add(a, a, a))):
            limit = add(*([add(a, D)] * 4))
    # Each coordinate triple indexes 12 P-variables plus B and its complement.
    ids = {}

    def base(y):
        return 14 * ids.setdefault(y, len(ids))

    # Given x_1,x_2,x_3, the missing x_0 is fixed by the sum.
    def offset(x, g, w):
        y = tuple(sub(x[j-1], w[g[j]]) for j in range(1, 4))
        if any(positive(sub(ZERO, u)) for u in y):
            return None
        return base(y)

    def pure(j, z):
        return tuple(z if i == j else ZERO for i in I)

    h_moves = [(h, tuple(v[h.index(i)] for i in I)) for h in H]
    w = [tuple(map(add, pure(0, t), pure(j, sub(d, t)))) for j in I]
    code = {(p, g): G.index(mul(inv(p), g)) for p in G for g in G}
    fixed = []
    varying = []
    for word in words.split():
        x = tuple(alphabet[ord(c)-97] for c in word)
        assert len(x) == 3 and all(min(y) >= 0 for y in x)
        assert positive(sub(limit, add(*x)))
        for g in G:
            z = tuple(sub(x[j-1], t if g[j] == 0 else ZERO) for j in range(1, 4))
            b = base(z) + 12
            if g == min(mul(h, g) for h in H):
                row = [b]
                for h, shift in h_moves:
                    r = offset(x, g, shift)
                    if r is not None:
                        row.append(r + code[h, g])
                fixed.extend((row, [b, b+1]))
            options = []
            for j in I:
                r = offset(x, g, w[j])
                if r is not None:
                    options.append((j, {p: r + code[p, g] for p in G}))
            varying.append((b+1, options))

    alive = []
    examined = 0
    for ps in reps(k):
        examined += 1
        rows = fixed + [[c] + [dct[ps[j]] for j, dct in opts] for c, opts in varying]
        if consistent(rows, 14 * len(ids)):
            alive.append(ps)
    print(f"k={k} D={D} a={a} points={len(words.split())} reps={examined} left={len(alive)}")
    if k == 4:
        assert len(alive) == 3
        assert {ps[0].index(0) for ps in alive} == {1, 2, 3}
        for ps in alive:
            assert set(ps) == {mul(r, ps[0]) for r in K}
            assert len({p.index(i) for i, p in enumerate(ps)}) == 1
    else:
        assert not alive


# A pair (u,v) denotes u*lambda + v*mu with lambda,mu > 0.
# The first alphabet entry is 'a', the second 'b', etc.

CASES = [
    (0, (1, 1), (0, 1),
     [(0, 0), (0, 1), (1, 1), (1, 2), (1, 3), (2, 4)],
     "aaa aab aac aad aaf aba abb abf aca acc ada adb adc add afa afb baa bad baf bdd daa dab dad dbd dda ddb ddd ead faa fab"),
    (0, (1, 0), (1, 1),
     [(0, 0), (0, 1), (1, 0), (1, 1), (2, 1), (2, 2), (3, 2), (4, 2)],
     "bad bac bae bda bde bea bed aaa aad aaf aac aae aah ada adc ade adh aca acd acc aea aed aee aha ahd daa dac dae dah dda dca dcc dea dee cab caa cad cac cae cdc cca ccc cce eaa eae eee gae haa had"),
    (2, (1, 0), (0, 1),
     [(0, 0), (0, 1), (1, 1), (1, 2), (1, 3), (2, 4)],
     "aea bab cfb dbd"),
    (3, (1, 3), (0, 1),
     [(0, 0), (0, 1), (0, 2), (1, 0), (1, 1), (1, 2), (1, 3), (1, 4), (2, 7)],
     "aad aag aai afg agf bad bbd bbe bbi bda bgi big ceh che"),
    (3, (3, 0), (1, 0),
     [(0, 0), (1, 0), (2, 0), (3, 0), (4, 0), (6, 0), (7, 0), (8, 0)],
     "aad ada adc afa afd baa bae bee bgd bge bgg cbe cbh"),
    (3, (3, 1), (1, 1),
     [(0, 0), (1, 1), (2, 0), (2, 2), (3, 1), (4, 2), (5, 3), (9, 5)],
     "aae acg aea agc bac bca beh bff bhe def dfe"),
    (3, (1, 0), (1, 0),
     [(0, 0), (1, 0), (2, 0), (3, 0), (4, 0), (5, 0), (6, 0), (7, 0)],
     "aaa aad aaf aba acc ade aga baa bae bba bbb bbc bbf bbh bcb bff bhc cbg ccb cdd faa"),
    (3, (1, 0), (1, 1),
     [(0, 0), (0, 1), (0, 2), (1, 0), (1, 1), (1, 2), (2, 1), (2, 2), (2, 3), (3, 2), (3, 3), (4, 3), (4, 4), (5, 4), (6, 4), (6, 5), (7, 5)],
     "bbe beb bgg fhh aca aaa aan aao ada ana aoa eie eee eeg eeq ege egq eqe eqg hjj mha daa geg gge lbl nfa nhn pke"),
    (4, (0, 0), (1, 0),
     [(0, 0), (1, 0), (4, 0)],
     "aaa aac aca bbb caa"),
]

if __name__ == "__main__":
    for case in CASES:
        run(*case)
    print("PASS")
