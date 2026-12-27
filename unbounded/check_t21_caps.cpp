// Fast necessary tests at the cap of a tetrahedron. See t21.md.
// All time / node cutoffs allow a pattern through to the next test.
#define T21_LIBRARY
#include "check_t21.cpp"
#include <cstdint>
#include <memory>

// Orientation g is fixed once per row. The first coordinate stores the
// remaining distance to the cap boundary, not the actual height in T_n.
struct Cap {
    struct Column {
        // For each of 7 markers, fixing an output arrow and a permutation
        // parity leaves 3 permutations. The source point is then unique.
        array<int, 21> row;
        int count = 0;
    };
    int nr, nc, budget;
    vector<vector<int>> image;
    vector<Column> columns;
    vector<Shape> rows;
    vector<int> blocked, remaining, used;
    long long tested = 0, deferred = 0;

    Cap(const vector<Point>& a, int h, int radius) {
        auto points = compositions(radius);
        map<Point, int> id;
        for (int i = 0; i < int(points.size()); ++i) id[points[i]] = i;
        nr = int(points.size())*24;
        nc = int(points.size())*8;
        columns.resize(nc);
        rows.resize(nr);
        blocked.resize(nr);
        remaining.resize(nc);
        used.resize(nc);
        image.resize(4*a.size(), vector<int>(nr));
        for (int code = 0; code < int(image.size()); ++code) {
            int i = 0;
            for (auto b : points) for (auto g : group) {
                Point q = add(b, act(g, a[code/4]));
                q[0] -= h;
                image[code][i++] = q[0] < 0 ? -2
                    : 8*id.at(q) + 2*g[code%4] + parity(g);
            }
        }
    }

    // Short rows are intentional. Only targets inside the cap are kept.
    bool try_cover(int open) {
        if (!open) return true;
        if (--budget < 0) { ++deferred; return true; }
        int chosen = -1, size = nr+1;
        for (int j = 0; j < nc; ++j) if (!used[j] && remaining[j] < size) {
            size = remaining[j];
            chosen = j;
            if (!size) return false;
            if (size == 1) break;
        }
        auto& c = columns[chosen];
        for (int k = 0; k < c.count; ++k) {
            int r = c.row[k];
            if (blocked[r]) continue;
            int len = 0;
            for (int x : rows[r]) if (x >= 0) used[x] = 1, ++len;
            bool ok = true;
            for (int x : rows[r]) if (x >= 0) {
                auto& w = columns[x];
                for (int i = 0; i < w.count; ++i) {
                    int z = w.row[i];
                    if (++blocked[z] == 1)
                        for (int q : rows[z])
                            if (q >= 0 && --remaining[q] == 0 && !used[q]) ok = false;
                }
            }
            if (ok && try_cover(open-len)) return true;
            for (int x : rows[r]) if (x >= 0) {
                auto& w = columns[x];
                for (int i = 0; i < w.count; ++i) {
                    int z = w.row[i];
                    if (--blocked[z] == 0)
                        for (int q : rows[z]) if (q >= 0) ++remaining[q];
                }
                used[x] = 0;
            }
        }
        return false;
    }

    bool keep(const Shape& s, int mask, int max_nodes) {
        ++tested;
        for (auto& c : columns) c.count = 0;
        fill(blocked.begin(), blocked.end(), 0);
        fill(used.begin(), used.end(), 0);
        for (int j = 0; j < 7; ++j) {
            int bit = (mask>>j)&1;
            const auto& table = image[s[j]];
            for (int i = 0; i < nr; ++i) {
                int x = table[i] ^ bit;
                rows[i][j] = x;
                if (x >= 0) {
                    auto& c = columns[x];
                    c.row[c.count++] = i;
                }
            }
        }
        for (int j = 0; j < nc; ++j) {
            remaining[j] = columns[j].count;
            if (!remaining[j]) return false;
        }
        budget = max_nodes;
        return try_cover(nc);
    }
};

// The 32 labels in the radius-one cap fit in a single unsigned word.
struct First {
    using Mask = uint32_t;
    vector<array<Mask, 96>> table;
    array<Mask, 96> rows{};
    int size[32]{}, by_col[32][21]{}, budget;
    long long tested = 0, deferred = 0;

    First(const vector<Point>& a, int h) {
        Cap z(a, h, 1);
        table.resize(z.image.size());
        for (int j = 0; j < int(table.size()); ++j)
            for (int i = 0; i < 96; ++i) {
                int k = z.image[j][i];
                table[j][i] = k < 0 ? 0 : Mask(1)<<k;
            }
    }

    bool possible(Mask open) {
        if (!open) return true;
        if (--budget < 0) { ++deferred; return true; }
        int smallest = 100, chosen = -1;
        for (Mask b = open; b; b &= b-1) {
            int j = __builtin_ctz(b), count = 0;
            for (int k = 0; k < size[j] && count < smallest; ++k)
                if (!(rows[by_col[j][k]] & ~open)) ++count;
            if (!count) return false;
            if (count < smallest) smallest = count, chosen = j;
        }
        for (int k = 0; k < size[chosen]; ++k) {
            auto v = rows[by_col[chosen][k]];
            if (!(v & ~open) && possible(open ^ v)) return true;
        }
        return false;
    }

    bool keep(const Shape& s, int mask) {
        ++tested;
        rows.fill(0);
        for (int j = 0; j < 7; ++j) {
            const auto& z = table[s[j]];
            if ((mask >> j) & 1) {
                for (int i = 0; i < 96; ++i)
                    rows[i] |= ((z[i] & 0x55555555u) << 1) | ((z[i] & 0xaaaaaaaau) >> 1);
            } else {
                for (int i = 0; i < 96; ++i) rows[i] |= z[i];
            }
        }
        fill(size, size+32, 0);
        for (int i = 0; i < 96; ++i) for (auto x = rows[i]; x; x &= x-1) {
            int j = __builtin_ctz(x);
            by_col[j][size[j]++] = i;
        }
        budget = 100;
        return possible(~Mask(0));
    }
};

int main() {
    for (int h : {1,2}) {
        Enumeration e(h);
        First small(e.a, h);
        vector<unique_ptr<Cap>> tests;
        for (int r : {2,3,4,5,7}) tests.push_back(make_unique<Cap>(e.a, h, r));
        int count = 0;
        auto check = [&](const Shape& s) {
            Enumeration::each_sign(s, [&](int mask) {
                if (!small.keep(s, mask)) return;
                for (int i = 0; i < int(tests.size()); ++i)
                    if (!tests[i]->keep(s, mask, i == 0 ? 200 : i == 1 ? 500 : 1500)) return;
                ++count;
                printf("%d", h);
                for (int v : s) printf(" %d", v);
                printf(" %d\n", mask);
                fflush(stdout);
            });
        };
        e.visit(check);
        fprintf(stderr, "h=%d canonical=%lld signed=%lld", h, e.canonical, small.tested);
        for (auto& z : tests) fprintf(stderr, " -> %lld", z->tested);
        fprintf(stderr, " -> %d\n", count);
    }
}
