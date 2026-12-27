"""Integer verification for T14-corner.md, using only Python's standard library."""
from itertools import combinations, permutations
from collections import defaultdict


def even(p):
    return sum(i > j for i, j in combinations(p, 2)) % 2 == 0


# g is written as a list of sources: (g x)_i = x[g[i]].
G = [p for p in permutations(range(4)) if even(p)]
v = (-2, 0, 1, 1)
step = {g: tuple(v[g.index(j)] for j in (1, 2, 3)) for g in G}
role = {g: min(g, g[2:] + g[:2]) for g in G}
roles = sorted(set(role.values()))


def move(p, d, sign=1):
    return tuple(a + sign * b for a, b in zip(p, d))


class Board:
    def __init__(self, small):
        self.labels = {}
        self.rows = []
        self.where = defaultdict(list)
        depth = 4 if small else 6
        self.points = [(i, j, s - i - j) for s in range(depth + 1)
                       for i in range(s + 1) for j in range(s - i + 1)]

        def valid(p):
            return min(p) >= 0 and (not small or sum(p) <= depth)

        def variable(p, g):
            return self.labels.setdefault((p, g), len(self.labels) + 1)

        for p in self.points:
            center = variable(p, None)
            first = [center]
            second = {k: [-center] for k in roles}
            for g in G:
                d = step[g]
                if valid(move(p, d)):
                    first.append(variable(p, g))
                q = move(p, d, -1)
                if valid(q):
                    second[role[g]].append(variable(q, g))
            self.rows.extend([first, *second.values()])
        for i, row in enumerate(self.rows):
            for t in row:
                self.where[abs(t)].append(i)

    def impossible(self, assumptions=()):
        # A literal is true iff its signed number occurs in 'chosen'.
        self.nodes = 0

        def visit(chosen, todo):
            self.nodes += 1
            while todo:
                row = self.rows[todo.pop()]
                yes = [x for x in row if x in chosen]
                unknown = [x for x in row if x not in chosen and -x not in chosen]
                if len(yes) > 1 or not (yes or unknown):
                    return True
                if yes:
                    forced = [-x for x in unknown]
                elif len(unknown) == 1:
                    forced = unknown
                else:
                    continue
                for x in forced:
                    chosen.add(x)
                    todo.extend(self.where[abs(x)])

            open_rows = [row for row in self.rows if chosen.isdisjoint(row)]
            if not open_rows:
                return False
            options = min(([x for x in row if -x not in chosen]
                           for row in open_rows), key=len)
            return all(visit(chosen | {x}, self.where[abs(x)].copy())
                       for x in options)

        result = visit(set(assumptions), list(range(len(self.rows))))
        if not result:
            raise ValueError("A candidate survives")
        return self.nodes

    def show(self):
        print(len(self.points), "sites,", len(self.rows), "rows,",
              len(self.labels), "Boolean variables")


def main():
    small = Board(True)
    small.show()
    print("N = 7, inconsistent after", small.impossible(), "nodes")

    large = Board(False)
    large.show()
    g = (1, 2, 0, 3)
    for p in [(2, 0, 0), (4, 0, 0), (3, 1, 0), (3, 0, 1)]:
        lit = large.labels[p, g]
        n = large.impossible([lit])
        print("Forbidden box", p, "after", n, "nodes")
    print("PASS")


if __name__ == "__main__":
    main()
