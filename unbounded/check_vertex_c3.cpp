// Vertex translations and a common C3 action. See vertex_large.md.
// Build with clang++ -std=c++17 -O3 check_vertex_c3.cpp -o check_vertex_c3.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <map>
#include <memory>
#include <stdexcept>
#include <vector>

using namespace std;
using P = array<int, 4>;

// Slot 2*i+s is marker i with parity s. A mask gives the occupied slots.
// Pattern entries index the four translation vectors e_0,...,e_3.
P perm[24];
int transformed[24][256], flip_sign[256];
vector<int> by_size[9];

void init() {
    P p{0, 1, 2, 3};
    int g = 0;
    do {
        perm[g] = p;
        int sign = 0;
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < i; j++)
                sign ^= p[i] < p[j];
        for (int u = 0; u < 256; u++) {
            int v = 0;
            for (int i = 0; i < 8; i++)
                if (u & (1 << i)) v |= 1 << (2 * p[i / 2] + ((i & 1) ^ sign));
            transformed[g][u] = v;
        }
        ++g;
    } while (next_permutation(p.begin(), p.end()));
    for (int i = 0; i < 256; i++) {
        flip_sign[i] = ((i & 85) << 1) | ((i & 170) >> 1);
        by_size[__builtin_popcount(i)].push_back(i);
    }
}

// Radius one. The four target sites fit into a 32-bit mask. A source at
// the tip contributes at all four sites. Each of the other three sources
// has only its zero-direction child inside this cap.
struct Small {
    using Mask = uint32_t;
    struct Column {
        int used;
        Mask entries[39];
    };
    Column cols[32];
    int remaining;
    void add(Mask w) {
        for (Mask b = w; b; b &= b - 1) {
            auto &c = cols[__builtin_ctz(b)];
            c.entries[c.used++] = w;
        }
    }
    bool cover(Mask open) {
        if (!open || --remaining < 0) return true;
        int best = 40, k = -1;
        for (Mask b = open; b; b &= b - 1) {
            int j = __builtin_ctz(b), n = 0;
            auto &c = cols[j];
            for (int i = 0; i < c.used && n < best; i++)
                if (!(c.entries[i] & ~open)) ++n;
            if (!n) return false;
            if (n < best) {
                best = n;
                k = j;
                if (n == 1) break;
            }
        }
        const auto &c = cols[k];
        for (int i = 0; i < c.used; i++) {
            Mask v = c.entries[i];
            if (!(v & ~open) && cover(open ^ v)) return true;
        }
        return false;
    }
    bool keep(P pattern) {
        for (auto &c : cols)
            c.used = 0;
        for (int g = 0; g < 24; g++) {
            Mask w = 0;
            for (int j = 0; j < 4; j++)
                w |= Mask(transformed[g][pattern[j]]) << (8 * perm[g][j]);
            add(w);
            for (int k = 1; k < 4; k++)
                add((w & 255u) << (8 * k));
        }
        remaining = 200;
        return cover(~Mask(0));
    }
};

// For each slot and each marker in the pattern, fixing its image and sign
// leaves exactly three permutations and at most one source per permutation.
// There are at most 13 markers, so at most 39 incident rows per slot.
struct Cap {
    struct Row {
        int n, slots[13];
    };
    struct Column {
        int n, rows[39];
    };
    vector<Row> rows;
    vector<Column> cols;
    vector<int> used, blocked, available;
    vector<P> children;
    long long remaining;
    explicit Cap(int radius) {
        map<P, int> sites;
        for (int t = 0; t <= radius; t++)
            for (int i = 0; i <= t; i++)
                for (int j = 0; j <= t - i; j++) {
                    int k = int(sites.size());
                    sites[{0, i, j, t - i - j}] = k;
                }
        children.resize(sites.size());
        for (auto &[x, k] : sites)
            for (int j = 0; j < 4; j++) {
                P y = x;
                if (j) ++y[j];
                auto p = sites.find(y);
                children[k][j] = (p == sites.end() ? -1 : p->second);
            }
        cols.resize(sites.size() * 8);
        rows.resize(sites.size() * 24);
        used.resize(cols.size());
        available.resize(cols.size());
        blocked.resize(rows.size());
    }
    bool cover(int open) {
        if (!open || --remaining < 0) return true;
        int best = 40, k = -1;
        for (int i = 0; i < int(cols.size()); i++)
            if (!used[i] && available[i] < best) {
                k = i;
                best = available[i];
                if (!best) return false;
                if (best == 1) break;
            }
        auto &c = cols[k];
        for (int t = 0; t < c.n; t++) {
            int j = c.rows[t];
            if (blocked[j]) continue;
            auto &v = rows[j];
            for (int a = 0; a < v.n; a++)
                used[v.slots[a]] = 1;
            bool viable = true;
            for (int a = 0; a < v.n; a++) {
                auto &z = cols[v.slots[a]];
                for (int b = 0; b < z.n; b++) {
                    int u = z.rows[b];
                    if (++blocked[u] > 1) continue;
                    auto &w = rows[u];
                    for (int d = 0; d < w.n; d++) {
                        int col = w.slots[d];
                        if (--available[col] == 0 && !used[col]) viable = false;
                    }
                }
            }
            if (viable && cover(open - v.n)) return true;
            for (int a = 0; a < v.n; a++) {
                auto &z = cols[v.slots[a]];
                for (int b = 0; b < z.n; b++) {
                    int u = z.rows[b];
                    if (--blocked[u]) continue;
                    auto &w = rows[u];
                    for (int d = 0; d < w.n; d++)
                        ++available[w.slots[d]];
                }
                used[v.slots[a]] = 0;
            }
        }
        return false;
    }
    bool keep(P pattern, long long budget) {
        fill(used.begin(), used.end(), 0);
        fill(blocked.begin(), blocked.end(), 0);
        for (auto &c : cols)
            c.n = 0;
        int t = 0;
        for (auto &x : children)
            for (int g = 0; g < 24; g++) {
                auto &v = rows[t];
                v.n = 0;
                for (int j = 0; j < 4; j++) {
                    int k = x[perm[g][j]];
                    if (k < 0) continue;
                    for (int u = transformed[g][pattern[j]]; u; u &= u - 1) {
                        int slot = 8 * k + __builtin_ctz(u);
                        v.slots[v.n++] = slot;
                        auto &c = cols[slot];
                        c.rows[c.n++] = t;
                    }
                }
                t++;
            }
        for (int i = 0; i < int(cols.size()); i++)
            available[i] = cols[i].n;
        remaining = budget;
        return cover(int(cols.size()));
    }
};

int main() {
    init();
    Small one;
    vector<unique_ptr<Cap>> tests;
    for (int r = 2; r <= 6; r++)
        tests.push_back(make_unique<Cap>(r));
    for (int m : {27, 33, 39}) {
        long long count[7]{};
        for (int a = 0; a <= 8; a++)
            for (int b = a; b <= 8; b++)
                for (int c = b; c <= 8; c++) {
                    int d = m / 3 - a - b - c;
                    if (d < c || d > 8) continue;
                    P sizes{a, b, c, d};
                    if (m == 39 && sizes != P{0, 2, 3, 8} && sizes != P{1, 2, 4, 6}) continue;
                    for (int x : by_size[a])
                        for (int y : by_size[b])
                            for (int z : by_size[c])
                                for (int w : by_size[d]) {
                                    P pattern{x, y, z, w};
                                    if (pattern >
                                        P{flip_sign[x], flip_sign[y], flip_sign[z], flip_sign[w]})
                                        continue;
                                    ++count[0];
                                    if (!one.keep(pattern)) continue;
                                    ++count[1];
                                    for (int r = 2; r <= 6; r++) {
                                        if (!tests[r - 2]->keep(pattern, r == 2   ? 500
                                                                         : r == 6 ? 100000000LL
                                                                                  : 2000))
                                            break;
                                        ++count[r];
                                    }
                                }
                }
        printf("%d", m);
        for (auto n : count)
            printf(" %lld", n);
        puts("");
        fflush(stdout);
        if (count[6]) throw logic_error("unresolved pattern or search cutoff");
    }
}
