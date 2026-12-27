// O7-mixed.md. The case of a displacement (1,1,0).
// Compile with C++17. No data files, external libraries, or floating point.
#include <algorithm>
#include <array>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <vector>

using namespace std;
namespace {
void require(bool z) {
  if (!z)
    throw logic_error("internal check failed");
}
using B = unsigned long long;
using V = array<int, 3>;
constexpr B bit(int i) { return 1ULL << i; }
// Masks with 48 bits represent subsets of the group. The loop visits set bits.
int ix(B v) { return __builtin_ctzll(v); }
#define LOOP(j, b)                                                             \
  for (B tmp_##j = (b), j = tmp_##j ? ix(tmp_##j) : 0; tmp_##j;                \
       tmp_##j &= tmp_##j - 1, j = tmp_##j ? ix(tmp_##j) : 0)
// G[g][i] is the signed axis onto which g sends positive axis i (1-based).
vector<V> G;
int M[48][48], inv[48], sgn[48], mirror[48];
int rdiff[48][48];
V rot(int g, V p) {
  V a;
  for (int i = 0; i < 3; i++) {
    int j = G[g][i];
    a[abs(j) - 1] = j > 0 ? p[i] : -p[i];
  }
  return a;
}
void init() {
  V v = {1, 2, 3};
  do {
    int s = (v[0] > v[1]) + (v[0] > v[2]) + (v[1] > v[2]);
    for (int j = 0; j < 8; j++) {
      V w = v;
      for (int i = 0; i < 3; i++)
        if ((j << i) & 4)
          w[i] = -w[i];
      sgn[G.size()] = (__builtin_popcount(j) + s) % 2 ? -1 : 1;
      G.push_back(w);
    }
  } while (next_permutation(v.begin(), v.end()));
  for (int g = 0; g < 48; g++)
    for (int h = 0; h < 48; h++) {
      V w;
      for (int i = 0; i < 3; i++) {
        int j = G[h][i];
        w[i] = j > 0 ? G[g][j - 1] : -G[g][-j - 1];
      }
      int k = M[g][h] = find(G.begin(), G.end(), w) - G.begin();
      if (k == 0)
        inv[g] = h;
    }
  int n = 0;
  for (int g = 0; g < 48; g++)
    if (sgn[g] < 0 && !M[g][g] && g != 7) {
      mirror[g] = 1 << (n++);
    }
  require(n == 9);
  for (int i = 0; i < 48; i++)
    for (int j = 0; j < 48; j++) {
      rdiff[i][j] = mirror[M[inv[i]][j]];
    }
}
B right(B X, int g) {
  B r = 0;
  LOOP(i, X) r |= bit(M[i][g]);
  return r;
}
B left(B X, int g) {
  B r = 0;
  LOOP(i, X) r |= bit(M[g][i]);
  return r;
}
int mirrors(B X) {
  int m = 0;
  LOOP(i, X) LOOP(j, X) m |= rdiff[i][j];
  return m;
}
array<V, 9> normals;
long long stats[12] = {};
V add(V a, V b, int f = 1) {
  for (int i = 0; i < 3; i++)
    a[i] += f * b[i];
  return a;
}
int scale(V a, V b) { return inner_product(a.begin(), a.end(), b.begin(), 0); }
struct Face {
  int plus = 0, minus = 0;
  bool ok(int m, int a) const {
    return !(m & ((a & minus) | ((1023 ^ a) & plus)));
  }
};
void starts() {
  init();
  int k = 0;
  for (int i = 0; i < 48; i++)
    if (mirror[i])
      normals[k++] = add(rot(i, V{1, 2, 3}), V{1, 2, 3}, -1);
}
// Exact cover with propagation. A stopped search counts as a survivor.
struct Exact {
  vector<array<int, 24>> row;
  vector<int> n, trail, value;
  vector<array<int, 21>> col;
  vector<int> m;
  int cap, nodes;
  void init(int slots, int vars) {
    row.resize(slots);
    n.resize(slots);
    col.resize(vars);
    m.resize(vars);
    value.resize(vars, -1);
  }
  void clear(int limit) {
    for (auto i : trail)
      value[i] = -1;
    trail.clear();
    fill(n.begin(), n.end(), 0);
    fill(m.begin(), m.end(), 0);
    cap = limit;
    nodes = 0;
  }
  void link(int i, int v) {
    require(n[i] < 24 && m[v] < 21);
    row[i][n[i]++] = v;
    col[v][m[v]++] = i;
  }
  bool put(int v, int x) {
    if (value[v] >= 0)
      return value[v] == x;
    trail.push_back(v);
    value[v] = x;
    return true;
  }
  bool one(int i) {
    int y = 0, k = -1, a = 0;
    for (int j = 0; j < n[i]; j++) {
      int v = row[i][j];
      if (value[v] < 0) {
        k = v;
        a++;
      } else
        y += value[v];
    }
    if (y > 1 || a + y == 0)
      return false;
    if (y && a)
      for (int j = 0; j < n[i]; j++) {
        int v = row[i][j];
        if (value[v] < 0)
          put(v, 0);
      }
    return y || a != 1 || put(k, 1);
  }
  bool dfs(size_t start) {
    if (++nodes > cap)
      return true;
    for (size_t j = start; j < trail.size(); j++) {
      int v = trail[j];
      for (int k = 0; k < m[v]; k++)
        if (!one(col[v][k]))
          return false;
    }
    int b = 100, r = -1;
    for (int i = 0; i < int(n.size()); i++) {
      int a = 0;
      for (int j = 0; j < n[i]; j++)
        a += value[row[i][j]] < 0;
      if (a && a < b) {
        b = a;
        r = i;
        if (b <= 2)
          break;
      }
    }
    if (r < 0)
      return true;
    size_t old = trail.size();
    for (int j = 0; j < n[r]; j++) {
      int v = row[r][j];
      if (value[v] >= 0)
        continue;
      if (put(v, 1) && dfs(old))
        return true;
      while (trail.size() > old) {
        value[trail.back()] = -1;
        trail.pop_back();
      }
    }
    return false;
  }
};
// A variable for q p in Q links the labels E q at p to F q at p+q^-1 v.
struct Mark {
  int i, j, g;
  Face a, b;
};
struct Block {
  int dep;
  V eps;
  vector<Mark> var;
  vector<V> board;
  map<V, int> idx;
  Exact x;
  bool inside(V y) { return y[0] + abs(y[1]) + abs(y[2]) <= 0; }
  Face guard(V p, int g) {
    // Resolve signs at the smallest radius, then retain only those that
    // cannot change as the radius increases.
    V u =
        rot(g, add(add(V{140, 0, 0}, V{20 * p[0], 20 * p[1], 20 * p[2]}), eps));
    V slope = rot(g, V{1, 0, 0});
    Face signs;
    for (int j = 0; j < 9; j++) {
      int a = scale(normals[j], u), b = scale(normals[j], slope);
      if (normals[j][0] == normals[j][1] && normals[j][0] &&
          normals[j][2] == 0) {
        int h = a + 20 * normals[j][0];
        require(h != 0);
        if (h > 0 && b >= 0)
          signs.plus |= 512;
        if (h < 0 && b <= 0)
          signs.minus |= 512;
      }
      require(a != 0);
      if (a > 0 && b >= 0)
        signs.plus |= 1 << j;
      if (a < 0 && b <= 0)
        signs.minus |= 1 << j;
    }
    return signs;
  }
  explicit Block(int depth) : dep(depth), eps{-7, 2, 1} {
    for (int j = 0; j <= dep; j++)
      for (int y = -j; y <= j; y++)
        for (int z = -j; z <= j; z++) {
          V p = {-j, y, z};
          if (!inside(p) || (j + y + z) % 2)
            continue;
          idx[p] = board.size();
          board.push_back(p);
        }

    for (int g = 0; g < 48; g++) {
      V d = rot(inv[g], V{1, 1, 0});
      for (auto [p, i] : idx) {
        V q = add(p, d), r = add(p, d, -1);
        if (inside(q))
          var.push_back(
              {i, idx.count(q) ? idx[q] : -1, g, guard(p, g), guard(q, g)});
        if (!idx.count(r) && inside(r))
          var.push_back({-1, i, g, guard(r, g), guard(p, g)});
      }
    }
    x.init(48 * idx.size(), var.size());
  }
  int run(B e, B f, int me, int ae, int mf, int af, int cap) {
    x.clear(cap);
    B E[48], F[48];
    for (int i = 0; i < 48; i++) {
      E[i] = right(e, i);
      F[i] = right(f, i);
    }
    for (int j = 0; j < int(var.size()); j++) {
      auto &t = var[j];
      if (!t.a.ok(me, ae) || !t.b.ok(mf, af))
        continue;
      if (t.i >= 0) {
        LOOP(i, E[t.g]) x.link(48 * t.i + i, j);
      }
      if (t.j >= 0) {
        LOOP(i, F[t.g]) x.link(48 * t.j + i, j);
      }
    }
    for (int i = 0; i < int(x.n.size()); i++)
      if (!x.one(i))
        return 0;
    if (!x.dfs(0))
      return 0;
    return x.nodes > cap ? 2 : 1;
  }
};

// The two blocks at zero frequency for the signed axes.
using T = array<int, 9>;
struct Side {
  B w;
  T a{}, b{};
  int me;
  explicit Side(B w) : w(w), me(mirrors(w)) {
    LOOP(g, w) {
      for (int u = 0; u < 3; u++) {
        int r = G[g][u], q = 3 * (abs(r) - 1) + u;
        a[q]++;
        b[q] += r > 0 ? 1 : -1;
      }
    }
  }
};
bool singular(const T &a, const T &b) {
  int p = a[0] + b[0], q = a[1] + b[1], r = a[2] + b[2], s = a[3] + b[3],
      t = a[4] + b[4], u = a[5] + b[5], v = a[6] + b[6], w = a[7] + b[7],
      x = a[8] + b[8];
  return !(p * (t * x - u * w) - q * (s * x - u * v) + r * (s * w - t * v));
}
// Check row differences at z=2, in the field with 257 elements.
template <int n> struct Proj {
  int Mv[48][n], shift[n];
  void init(const vector<V> &D) {
    require((int)D.size() == n);
    for (int j = 0; j < n; j++) {
      shift[j] = D[j][0] + D[j][1] + (n == 6 ? 1 : 2);
      for (int i = 0; i < 48; i++) {
        V v = rot(i, D[j]);
        int m = find(D.begin(), D.end(), v) - D.begin();
        require(m < n);
        Mv[i][j] = m;
      }
    }
  }
  bool test(B E, B F) const {
    int m[n][n] = {};
    LOOP(u, E) for (int j = 0; j < n; j++) m[Mv[u][j]][j] += n == 6 ? 2 : 4;
    LOOP(u, F) for (int j = 0; j < n; j++) m[Mv[u][j]][j] += 1 << shift[j];
    constexpr int p = 257;
    for (int i = 0; i < n - 1; i++)
      for (int j = 0; j < n; j++)
        m[i][j] -= m[n - 1][j];
    int r = 0;
    for (int j = 0; j < n; j++) {
      int i = r;
      while (i < n - 1 && !m[i][j])
        i++;
      if (i == n - 1)
        continue;
      if (i != r)
        for (int k = j; k < n; k++)
          swap(m[i][k], m[r][k]);
      for (int h = r + 1; h < n - 1; h++)
        if (m[h][j])
          for (int k = j + 1; k < n; k++)
            m[h][k] = (m[h][k] * m[r][j] - m[h][j] * m[r][k]) % p;
      if (++r == n - 1)
        return false;
    }
    return true;
  }
};
Proj<6> A;
Proj<8> D;
B keep;
// Choose the least mask after right multiplication by the stabilizer
// of the shift and left multiplication fixing one entry at identity.
vector<Side> take(int k) {
  vector<Side> L;
  B w = bit(k) - 1;
  while (w < bit(48)) {
    if (w & 1) {
      bool usable = 1;
      {
        LOOP(i, keep) {
          B z = right(w, i);
          LOOP(j, z) if (left(z, inv[j]) < w) {
            usable = 0;
            break;
          }
          if (!usable)
            break;
        }
      }
      if (usable)
        L.emplace_back(w);
    }
    B u = w & (-w), y = w + u;
    w = (((w ^ y) >> 2) / u) | y;
  }
  return L;
}
void run(int first) {
  V v = {1, 1, 0};
  vector<V> Da, Db;
  for (int i = 0; i < 48; i++) {
    if (rot(i, v) == v)
      keep |= bit(i);
    V a = rot(i, {1, 0, 0}), b = rot(i, {1, 1, 1});
    if (find(Da.begin(), Da.end(), a) == Da.end())
      Da.push_back(a);
    if (find(Db.begin(), Db.end(), b) == Db.end())
      Db.push_back(b);
  }
  A.init(Da);
  D.init(Db);
  auto E = take(first);
  fill(stats, stats + 12, 0);
  Block c0(0), c1(1), c2(2), c3(3), c4(4);
  require(G[22] == V{-2, -1, 3});
  for (auto &e : E) {
    B w = bit(7 - first) - 1;
    while (w < bit(48)) {
      Side f(w);
      // Advance a fixed-population bit mask.
      B b = w & (-w), y = w + b;
      w = (((w ^ y) >> 2) / b) | y;
      stats[0]++;
      if (!singular(e.a, f.a) && !singular(e.b, f.b))
        continue;
      stats[1]++;
      if (!A.test(e.w, f.w))
        continue;
      stats[2]++;
      if (!D.test(e.w, f.w))
        continue;
      stats[3]++;
      int me = e.me, mf = f.me;
      // Bit 512 enforces the extra plane x+y=-1 when g^{-1}f is 22.
      if (right(e.w, 22) & f.w)
        me |= 512;
      if (!c0.run(e.w, f.w, 0, 0, 0, 0, 50))
        continue;
      stats[4]++;
      for (int ae = me; ae >= 0; ae = ae ? (ae - 1) & me : -1)
        for (int af = mf; af >= 0; af = af ? (af - 1) & mf : -1) {
          if ((me | mf) && !c0.run(e.w, f.w, me, ae, mf, af, 80))
            continue;
          stats[5]++;
          if (!c1.run(e.w, f.w, me, ae, mf, af, 100))
            continue;
          stats[6]++;
          if (!c2.run(e.w, f.w, me, ae, mf, af, 150))
            continue;
          stats[7]++;
          if (!c3.run(e.w, f.w, me, ae, mf, af, 500))
            continue;
          stats[8]++;
          int z = c4.run(e.w, f.w, me, ae, mf, af, 2000);
          if (!z)
            continue;
          stats[9]++;
        }
    }
  }
  cout << "edge h=" << first << " E=" << E.size() << " counts";
  for (int i = 0; i < 10; i++)
    cout << " " << stats[i];
  cout << endl;
  require(stats[9] == 0);
}
} // namespace
int main() {
  starts();
  for (int h = 1; h <= 3; h++)
    run(h);
  cout << "PASS all edge displacements excluded." << endl;
}
