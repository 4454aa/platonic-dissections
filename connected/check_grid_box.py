"""Exact finite checks for the local construction of grid-link.md."""
from collections import Counter, defaultdict
from itertools import combinations

from check_grid import CASES, need, tile


def rect(x0, x1, y0, y1):
    """The proof uses closed and half-open intervals. Here all are half-open."""
    return x0, x1, y0, y1


def overlap(a, b):
    return (max(a[0], b[0]) < min(a[1], b[1]) and
            max(a[2], b[2]) < min(a[3], b[3]))


def fits(a, b):
    return a[0] <= b[0] <= b[1] <= a[1] and a[2] <= b[2] <= b[3] <= a[3]


def turn(x, y, j):
    for _ in range(j):
        x, y = -y, x
    return x, y


def rotated(r, j):
    a, b, c, d = r
    x, y = turn(a, c, j)
    u, v = turn(b-1, d-1, j)
    return min(x, u), max(x, u)+1, min(y, v), max(y, v)+1


class Board:
    """Corner differences certify equality of rectangular integer multiplicities."""
    def __init__(self, L, target):
        self.L = L
        self.delta = Counter()
        self.add(target, scale=-1)

    def add(self, r, axis=None, scale=1):
        a, b, c, d = r
        need(a <= b and c <= d, ('bad interval', r))
        if axis is not None:
            need((b-a if axis == 'x' else d-c) % self.L == 0, ('bad rod', axis, r))
        self.delta[a, c] += scale
        self.delta[b, d] += scale
        self.delta[a, d] -= scale
        self.delta[b, c] -= scale

    def cells(self, cells, scale=1):
        for x, y in cells:
            self.add((x, x+1, y, y+1), scale=scale)

    def terminal(self, lane):
        z, J, E, host = lane
        self.add(J)
        self.cells(E, -1)

    def check(self):
        errors = [(k, v) for k, v in self.delta.items() if v]
        need(not errors, ('rectangle imbalance', errors[:5]))


def verify(L, A, B, i):
    need(i not in A | B and i in range(L), ('bridge index', i))
    R = 100*L*L
    W = 6*R
    omega = rect(-W, W, -W, W)
    shape = defaultdict(set)

    def mark(x, y, z):
        need((x, y) not in shape[z], ('collision', x, y, z))
        shape[z].add((x, y))

    for t, z in tile(L, A, B, same=True):
        mark(t-i, 0, z)
    for t, z in tile(L, A, B, same=False):
        mark(0, t-i, -z)
    for j in range(L):
        mark(-j, j, j)
    lanes = {}

    def add(key, z, J, E):
        E = set(E)
        host = tuple(t//L*L if not j % 2 else -(-t//L)*L for j, t in enumerate(J))
        need(fits(omega, host) and fits(host, J), ('host', key))
        need(all(fits(J, rect(x, x+1, y, y+1)) for x, y in E), ('lane points', key))
        need((J[3]-J[2]) % L == 0 and (J[1]-J[0] == 1 or (J[1]-J[0]) % L == 0),
             ('widths', key))
        if J[1]-J[0] == 1:
            need(J[2:] == host[2:], 'singleton')
        h = -2*L + z % L
        need((z-h) % L == 0 and z-h >= L, 'vertical transition')
        lanes[key] = z, J, E, host

    for j in range(4):
        J = rotated((1, R+1, R, 2*R), j)
        # The target set lies inside (-L,L)^2. Beyond it no input is used.
        E = [turn(x, R, j) for x in range(1, L) if turn(x, 0, j) in shape[0]]
        add(('mid', j), 0, J, E)
    add(('mid', 4), 0, (0, 1, 2*R, 3*R), {(0, 2*R)})
    for j in range(1, L):
        p = 4*L*(L-j)
        Y = [y for x, y in shape[-j] if not x]
        add(('low', j), -j, (p, p+L, -L, L), ((p, y) for y in Y))
        p, q = -4*R-4*L*j, 4*R+4*L*j-j
        X = [x for x, y in shape[j] if not y]
        add(('high', j), j, (-L, L, p-L+1, p+1), ((x, p) for x in X))
        add(('diag', j), j, (q, q+L, 1, L+1), {(q, j)})
    for a, b in combinations(lanes, 2):
        need(not overlap(lanes[a][3], lanes[b][3]), ('overlapping hosts', a, b))

    frame = (-2*R, 3*R, -2*R, 3*R)
    for z, J, E, host in lanes.values():
        if z > 0:
            need(not overlap(frame, host), 'upper lane intrudes')
    g = Board(L, frame)
    g.cells(shape[0])
    for j in range(4):
        lane = lanes['mid', j]
        g.terminal(lane)
        axis = 'y' if j % 2 == 0 else 'x'
        g.add(rotated((1, R+1, 0, R), j), axis)
        # In rows with an input the whole length-R interval advances by one.
        for x, y in lane[2]:
            a, b = turn(0, R, j)
            g.cells([(x-a, y-b)], -1)
            g.cells([(x, y)])
    g.terminal(lanes['mid', 4])
    g.add((0, 1, R+1, 2*R+1), 'y')
    for a, b, c, d, axis in [
        (-2*R, 0, 2*R, 3*R, 'x'), (1, 2*R+1, 2*R, 3*R, 'x'),
        (-2*R, 0, R+1, 2*R, 'x'), (R+1, 2*R+1, R+1, 2*R, 'x'),
        (-2*R, -2*R+1, 1, R+1, 'y'), (R+1, 2*R+1, 1, R+1, 'x'),
        (-2*R, -R, 0, 1, 'x'), (R+1, 2*R+1, 0, 1, 'x'),
        (-2*R, -R, -R, 0, 'x'), (2*R, 2*R+1, -R, 0, 'y'),
        (-2*R, -R, -2*R+1, -R, 'x'), (0, 2*R+1, -2*R, -R, 'y'),
        (-2*R, 0, -2*R, -2*R+1, 'x'), (2*R+1, 3*R, -2*R, 3*R, 'y')]:
        g.add((a, b, c, d), axis)
    g.check()

    low = (0, 5*L*L, -L, L)
    for z, J, E, host in lanes.values():
        if z >= 0:
            need(not overlap(low, host), 'active lane intrudes')
    for j in range(1, L):
        g = Board(L, low)
        g.cells(shape[-j])
        lane = lanes['low', j]
        g.terminal(lane)
        p = lane[1][0]
        for y in range(-L, L):
            a = int((p, y) in lane[2])
            g.add((a, a+p, y, y+1), 'x')
        pos = p+L
        for other in range(j-1, 0, -1):
            J = lanes['low', other][1]
            g.add((pos, J[0], -L, L), 'y')
            g.add(J)
            pos = J[1]
        g.add((pos, low[1], -L, L), 'y')
        g.check()

        g = Board(L, omega)
        g.cells(shape[j])
        lane = lanes['high', j]
        g.terminal(lane)
        p = lane[1][3]-1
        for x in range(-L, L):
            a = int((x, p) not in lane[2])
            g.add((x, x+1, p+a, a), 'y')
        pos = p-L+1
        for other in range(j+1, L):
            J = lanes['high', other][1]
            g.add((-L, L, J[3], pos), 'x')
            g.add(J)
            pos = J[2]
        g.add((-L, L, -W, pos), 'x')
        g.add((-W, -L, -W, 1), 'x')
        g.add((L, W, -W, 1), 'x')
        lane = lanes['diag', j]
        g.terminal(lane)
        q = lane[1][0]
        g.add((-W, -j, 1, L+1), 'y')
        for y in range(1, L+1):
            a = int(y == j)
            g.add((-j+a, q+a, y, y+1), 'x')
        pos = q+L
        for other in range(j+1, L):
            J = lanes['diag', other][1]
            g.add((pos, J[0], 1, L+1), 'y')
            g.add(J)
            pos = J[1]
        g.add((pos, W, 1, L+1), 'y')
        g.add((-W, W, L+1, W), 'x')
        g.check()
    return len(shape), len(lanes)


if __name__ == '__main__':
    for L, U, A, B in CASES:
        A, B = set(A), set(B)
        indices = set(range(L))-(A | B)
        for i in sorted(indices):
            layers, lanes = verify(L, A, B, i)
            need((layers, lanes) == (2*L-1, 3*L+2), 'box dimensions')
        print(f'PASS T{8*len(A)} local boxes  L={L}  cases={len(indices)}  '
              f'layers={2*L-1}  lanes={3*L+2}')
