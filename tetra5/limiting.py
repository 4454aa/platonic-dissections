"""Two exact orbit matrices for limiting.md. Standard-library Python."""
from itertools import permutations, combinations, product

if not __debug__:
    raise RuntimeError("Assertions are required.")


def determinant(M):
    if len(M) == 1:
        return M[0][0]
    return sum((-1)**j * a *
               determinant([row[:j]+row[j+1:] for row in M[1:]])
               for j, a in enumerate(M[0]) if a)


def matrix(positions, k):
    subsets = list(combinations(range(4), k))
    M = [[0]*len(subsets) for _ in subsets]
    for i, B in enumerate(subsets):
        for a, p in zip((0, 1, 2, 3, 3), positions):
            J = tuple(j for j in range(4) if p[j] in B)
            M[i][subsets.index(J)] += 1+(a in B)
    return M


def main():
    P = ((0, 1, 2, 3), (1, 0, 2, 3), (2, 1, 0, 3))
    G = list(permutations(range(4)))
    counts = [0, 0, 0]
    remaining = []
    for f, g in product(G, repeat=2):
        if f[0] != 0 or g[0] == 3:
            continue
        for k in (1, 2):
            if determinant(matrix(P+(f, g), k)):
                counts[k] += 1
                break
        else:
            remaining.append(tuple(''.join(map(str, a)) for a in (f, g)))
    print("nonsingular", counts[1], counts[2])
    for a, b in remaining:
        print("corner test", a, b)
    assert counts == [0, 99, 7]
    assert remaining == [('0231', '2301'), ('0312', '1032')]
    print("PASS")


if __name__ == "__main__":
    main()
