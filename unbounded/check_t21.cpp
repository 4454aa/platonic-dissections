// Restricted T21 exclusion, n=7. See t21.md. C++17, no external libraries.
#include <algorithm>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <numeric>
#include <stdexcept>
#include <vector>

using namespace std;
using Point = array<int, 4>;
using Shape = array<int, 7>;

vector<Point> compositions(int n) {
    vector<Point> points;
    for (int i = n; i >= 0; --i)
        for (int j = n-i; j >= 0; --j)
            for (int k = n-i-j; k >= 0; --k)
                points.push_back({i, j, k, n-i-j-k});
    return points;
}

Point act(Point permutation, Point x) {
    Point y{};
    for (int i = 0; i < 4; ++i) y[permutation[i]] = x[i];
    return y;
}

Point add(Point x, Point y) {
    for (int i = 0; i < 4; ++i) x[i] += y[i];
    return x;
}

int parity(Point p) {
    int s = 0;
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < i; ++j) s ^= p[j] > p[i];
    return s;
}

vector<Point> permutations() {
    vector<Point> result;
    Point e{0, 1, 2, 3};
    do { result.push_back(e); } while (next_permutation(e.begin(), e.end()));
    return result;
}

const auto group = permutations();

vector<Point> offsets(int h) {
    vector<Point> result;
    for (int i = 0; i < 4; ++i) {
        Point p{};
        p[i] = h;
        result.push_back(p);
    }
    for (auto p : compositions(h))
        if (*max_element(p.begin(), p.end()) < h) result.push_back(p);
    return result;
}

// Pointed orbit key, forgetting both signs and the order of the other coordinates.
Point orbit_key(Point p, int arrow) {
    swap(p[0], p[arrow]);
    sort(p.begin()+1, p.end());
    return p;
}

struct Projection {
    static constexpr int mod = 257;
    static constexpr int m = 11;
    using Matrix = array<array<int, 21>, m>;
    using Counts = array<int, m>;
    vector<array<int, 20>> orbit;
    Counts rhs{};
    Matrix raw{};
    int cols, inv[mod]{}, nodes;
    long long mod_ok = 0, passed = 0, deferred = 0;

    Projection(int h, const vector<Point>& a) {
        auto src = compositions(4-h);
        cols = int(src.size());
        map<Point, int> ids;
        for (auto x : compositions(4)) for (int p = 0; p < 4; ++p) {
            int id = int(ids.size());
            id = ids.emplace(orbit_key(x, p), id).first->second;
            rhs[id] += 2;
        }
        if (ids.size() != m || cols > 20) throw logic_error("bad dimensions");
        orbit.resize(4*a.size());
        for (int code = 0; code < int(orbit.size()); ++code)
            for (int j = 0; j < cols; ++j)
                orbit[code][j] = ids.at(orbit_key(add(src[j], a[code/4]), code%4));
        for (int i = 1; i < mod; ++i)
            for (int j = 1; j < mod; ++j)
                if (i*j%mod == 1) inv[i] = j;
    }

    // A search cap here only sends extra cases to exact cover. It never
    // discards a pattern for taking too long.
    bool nonnegative(Counts need, unsigned unknown) {
        if (++nodes > 5000) return true;
        int best = 100000, variable = -1;
        for (int i = 0; i < m; ++i) if (need[i]) {
            int count = 0, chosen = -1, largest = 0;
            for (int j = 0; j < cols; ++j) if ((unknown >> j & 1u) && raw[i][j]) {
                ++count;
                if (raw[i][j] > largest) chosen = j, largest = raw[i][j];
            }
            if (!count) return false;
            int score = 64*count + need[i];
            if (score < best) best = score, variable = chosen;
        }
        if (variable < 0) return true;
        int bound = 40;
        for (int i = 0; i < m; ++i) if (raw[i][variable])
            bound = min(bound, need[i]/raw[i][variable]);
        for (int value = 0; value <= bound; ++value) {
            if (nonnegative(need, unknown ^ (1u << variable))) return true;
            for (int i = 0; i < m; ++i) need[i] -= raw[i][variable];
        }
        return false;
    }

    bool keep(const Shape& shape) {
        Matrix b{};
        for (int code : shape)
            for (int j = 0; j < cols; ++j)
                ++b[orbit[code][j]][j];
        for (int i = 0; i < m; ++i) {
            if (none_of(b[i].begin(), b[i].begin()+cols, [](int z){ return z; }))
                return false;
            b[i][cols] = rhs[i];
        }
        raw = b;
        int rank = 0;
        for (int j = 0; j < cols && rank < m; ++j) {
            int row = rank;
            while (row < m && b[row][j] == 0) ++row;
            if (row == m) continue;
            swap(b[rank], b[row]);
            int factor = inv[b[rank][j]];
            for (int k = j; k <= cols; ++k) b[rank][k] = b[rank][k]*factor%mod;
            for (int i = rank+1; i < m; ++i) if (b[i][j]) {
                int u = mod-b[i][j];
                for (int k = j; k <= cols; ++k)
                    b[i][k] = (b[i][k] + u*b[rank][k])%mod;
            }
            ++rank;
        }
        for (int i = rank; i < m; ++i) if (b[i][cols]) return false;
        ++mod_ok;
        if (rank == cols) {
            int remaining = 40;
            for (int j = cols-1; j >= 0; --j) {
                int z = b[j][cols];
                remaining -= z;
                if (remaining < 0) return false;
                for (int i = 0; i < j; ++i)
                    b[i][cols] = (b[i][cols] + (mod-z)*b[i][j])%mod;
            }
            if (remaining) return false;
        } else {
            nodes = 0;
            if (!nonnegative(rhs, (1u << cols)-1)) return false;
            if (nodes > 5000) ++deferred;
        }
        ++passed;
        return true;
    }
};

// Unbounded exact cover search. Each row is one choice of a prototype base
// point and a permutation g. Columns are triples (output point, arrow, sign).
struct Cover {
    vector<vector<int>> target, by_col;
    vector<Shape> by_row;
    vector<int> remaining, blocked;
    vector<unsigned char> used;
    int nc, nr;
    long long tested = 0, sat = 0, nodes = 0;

    Cover(int n, int h, const vector<Point>& a) {
        auto base = compositions(n-h);
        map<Point, int> ids;
        for (auto w : compositions(n)) {
            int index = int(ids.size());
            ids.emplace(w, index);
        }
        nr = int(base.size()) * 24;
        nc = int(ids.size()) * 8;
        by_row.resize(nr);
        by_col.resize(nc);
        used.resize(nc);
        blocked.resize(nr);
        remaining.resize(nc);
        target.resize(a.size()*4, vector<int>(nr));
        for (int code = 0; code < int(target.size()); ++code) {
            int row = 0;
            for (auto p : base) for (auto g : group) {
                auto w = act(g, add(p, a[code/4]));
                target[code][row++] = ids.at(w)*8 + g[code%4]*2 + parity(g);
            }
        }
    }

    bool solve(int open) {
        ++nodes;
        if (!open) return true;
        int chosen = -1, size = nr+1;
        for (int j = 0; j < nc; ++j) if (!used[j] && remaining[j] < size) {
            size = remaining[j];
            chosen = j;
            if (!size) return false;
            if (size == 1) break;
        }
        for (int row : by_col[chosen]) if (!blocked[row]) {
            for (int col : by_row[row]) used[col] = 1;
            bool viable = true;
            for (int col : by_row[row]) for (int r : by_col[col]) if (++blocked[r] == 1)
                for (int j : by_row[r]) if (--remaining[j] == 0 && !used[j]) viable = false;
            if (viable && solve(open-7)) return true;
            for (int col : by_row[row]) for (int r : by_col[col]) if (--blocked[r] == 0)
                for (int j : by_row[r]) ++remaining[j];
            for (int col : by_row[row]) used[col] = 0;
        }
        return false;
    }

    bool check(const Shape& shape, int signs) {
        ++tested;
        for (auto& v : by_col) v.clear();
        fill(used.begin(), used.end(), 0);
        fill(blocked.begin(), blocked.end(), 0);
        for (int i = 0; i < 7; ++i) {
            const auto& t = target[shape[i]];
            int sign = (signs >> i) & 1;
            for (int r = 0; r < nr; ++r) {
                int j = t[r] ^ sign;
                by_col[j].push_back(r);
                by_row[r][i] = j;
            }
        }
        for (int j = 0; j < nc; ++j) remaining[j] = int(by_col[j].size());
        if (!solve(nc)) return false;
        ++sat;
        return true;
    }
};

struct Enumeration {
    const vector<Point> a;
    Projection filter;
    Cover smaller, larger;
    vector<array<int, 24>> image;
    Shape shape{};
    long long canonical = 0;

    Enumeration(int h) : a(offsets(h)), filter(h, a), smaller(4, h, a), larger(5, h, a) {
        image.resize(a.size()*4);
        for (int code = 0; code < int(image.size()); ++code)
            for (int j = 0; j < 24; ++j) {
                auto g = group[j];
                auto v = act(g, a[code/4]);
                int id = int(find(a.begin(), a.end(), v) - a.begin());
                image[code][j] = 4*id + g[code%4];
            }
    }

    bool minimal(int length) const {
        for (int j = 1; j < 24; ++j) {
            Shape q{};
            bool has_zero = false;
            for (int i = 0; i < length; ++i) {
                q[i] = image[shape[i]][j];
                if (!q[i]) has_zero = true;
            }
            if (!has_zero) continue;
            sort(q.begin(), q.begin()+length);
            if (lexicographical_compare(q.begin(), q.begin()+length,
                                        shape.begin(), shape.begin()+length)) return false;
        }
        return true;
    }

    template<class Callback>
    void visit(Callback& consume, int length = 1, int start = 0, bool other = false,
               bool flat = false) {
        if (!other && start >= 16) return;
        if (length == 7) {
            if (!other || !flat || !minimal(length)) return;
            ++canonical;
            consume(shape);
            return;
        }
        if (length >= 2 && length <= 5 && !minimal(length)) return;
        for (int v = start; v < int(image.size()); ++v) {
            if (length > 1 && v == shape[length-2]) continue;
            shape[length] = v;
            auto w = a[v/4];
            bool arrow = v < 16 && v/4 != v%4;
            visit(consume, length+1, v, other || arrow,
                  flat || *max_element(w.begin(),w.end()) == 1);
        }
    }

    template<class Callback>
    static void each_sign(const Shape& s, Callback callback) {
        // Sign bit 0 is fixed. A repeated unsigned marker needs both signs.
        for (int mask = 0; mask < 128; mask += 2) {
            bool valid = true;
            for (int i = 1; i < 7; ++i) if (s[i] == s[i-1])
                if ((mask >> (i-1) & 1) || !(mask >> i & 1)) valid = false;
            if (valid) callback(mask);
        }
    }

    void generate() {
        auto check = [&](const Shape& s) {
            if (!filter.keep(s)) return;
            each_sign(s, [&](int mask) {
                if (smaller.check(s, mask) && larger.check(s, mask))
                    throw logic_error("both layers feasible; no exclusion proved");
            });
        };
        visit(check);
    }
};

#ifndef T21_LIBRARY
int main(int argc, char** argv) {
    for (int h = 1; h <= 3; ++h) {
        if (argc > 1 && atoi(argv[1]) != h) continue;
        Enumeration e(h);
        e.generate();
        printf("h=%d canonical=%lld mod=%lld kept=%lld (deferred=%lld) "
               "tested=%lld N4-sat=%lld N5-sat=%lld nodes=%lld\n",
               h, e.canonical, e.filter.mod_ok, e.filter.passed, e.filter.deferred,
               e.smaller.tested, e.smaller.sat, e.larger.sat,
               e.smaller.nodes+e.larger.nodes);
        fflush(stdout);
    }
}
#endif
