// O21-axes.md. The proof uses all signed permutations of three coordinates.
// Compile with C++17. No data files, external libraries, or floating point.
#include <algorithm>
#include <array>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <unordered_map>
#include <vector>

using namespace std;
namespace {
void require(bool z) {
  if (!z)
    throw logic_error("internal check failed");
}
bool edge;
using B = unsigned long long;
using V = array<int, 3>;
constexpr B bit(int i) { return 1ULL << i; }
constexpr B U = bit(48) - 1;
// Masks with 48 bits represent subsets of the group. The loop visits set bits.
int pc(B v) { return __builtin_popcountll(v); }
int ix(B v) { return __builtin_ctzll(v); }
#define LOOP(j, b)                                                             \
  for (B tmp_##j = (b), j = tmp_##j ? ix(tmp_##j) : 0; tmp_##j;                \
       tmp_##j &= tmp_##j - 1, j = tmp_##j ? ix(tmp_##j) : 0)
// G[g][i] is the signed axis onto which g sends positive axis i (1-based).
vector<V> G;
int M[48][48], inv[48], sgn[48], mirror[48], sm[48], sm2[48][48];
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
      V N = rot(g, v);
      for (int i = 0; i < 3; i++)
        N[i] -= v[i];
      for (int y = 0; y < 48; y++) {
        auto z = rot(y, v);
        if (inner_product(N.begin(), N.end(), z.begin(), 0) > 0)
          sm[y] |= mirror[g];
      }
    }
  require(n == 9);
  for (int i = 0; i < 48; i++)
    for (int j = 0; j < 48; j++) {
      rdiff[i][j] = mirror[M[inv[i]][j]];
      sm2[i][j] = sm[M[i][j]] ^ sm[j];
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
// Can the four directions in A lie on one fixed side of every mirror in m?
// It suffices to test one representative from each strict signed ordering.
bool fit(B A, int m) {
  for (int i = 0; i < 48; i++) {
    bool ok = 1;
    LOOP(j, A) if (sm2[j][i] & m) {
      ok = 0;
      break;
    }
    if (ok)
      return true;
  }
  return false;
}
unordered_map<B, bool> cache;
// Test a type-I orbit. Normalize the first of the four preimages to identity.
bool good(B A) {
  auto it = cache.find(A);
  if (it != cache.end())
    return it->second;
  int t = mirrors(A);
  B x[48];
  B ids = 0;
  for (int g = 1; g < 48; g++) {
    x[g] = right(A, g);
    if (!(A & x[g]))
      ids |= bit(g);
  }
  LOOP(i, ids) LOOP(j, ids & ~(bit(i + 1) - 1)) {
    if (x[i] & x[j])
      continue;
    LOOP(k, ids & ~(bit(j + 1) - 1)) {
      if ((x[i] | x[j]) & x[k])
        continue;
      B V = 1 | bit(i) | bit(j) | bit(k);
      if (fit(V, t))
        return cache[A] = true;
    }
  }
  return cache[A] = false;
}
void further(B f, B A, int mir);
// In a type-II orbit enumerate F with identity in F and with the sets fD
// disjoint.
struct Search {
  B D;
  int lim[512] = {};
  B tab[48], ok[48];
  long long cnt[10] = {};

  void go(B rem, B f, B covered, int mir, int n) {
    if (n == 9) {
      cnt[1]++;
      B A = U ^ covered;
      if (!good(A))
        return;
      cnt[2]++;
      further(f, A, mir);
      return;
    }
    cnt[0]++;
    while (pc(rem) + n >= 9) {
      int g = ix(rem);
      rem ^= bit(g);
      int m = mir;
      LOOP(h, f) m |= rdiff[h][g];
      if (!lim[m])
        continue;
      go(rem & ok[g], f | bit(g), covered | tab[g], m, n + 1);
    }
  }
  void run(B X) {
    D = X;
    for (int i = 0; i < 512; i++)
      lim[i] = fit(D, i);
    for (int i = 0; i < 48; i++)
      tab[i] = left(D, i);
    for (int i = 0; i < 48; i++) {
      ok[i] = 0;
      for (int j = 0; j < 48; j++)
        if (!(tab[i] & tab[j]))
          ok[i] |= bit(j);
    }
    go(ok[0], 1, D, 0, 1);
  }
};
array<V, 9> normals;
int conjug[48][512];
long long stats[12] = {};
V add(V a, V b, int f = 1) {
  for (int i = 0; i < 3; i++)
    a[i] += f * b[i];
  return a;
}
int mag(V p) { return abs(p[0]) + abs(p[1]) + abs(p[2]); }
int scale(V a, V b) { return inner_product(a.begin(), a.end(), b.begin(), 0); }
struct Face {
  int plus = 0, minus = 0;
  void push(V v) {
    for (int j = 0; j < 9; j++) {
      int d = scale(normals[j], v);
      if (d > 0)
        plus |= 1 << j;
      if (d < 0)
        minus |= 1 << j;
    }
  }
  bool good(int m) const { return (plus & minus & m) == 0; }
  bool ok(int m, int a) const {
    return !(m & ((a & minus) | ((511 ^ a) & plus)));
  }
};
struct Place {
  V v, w, c;
  int rv, idx;
  Face EQ, FR;
  int he[48], hf[48];
  B hvalid = 0;
};
vector<Place> W;
void starts() {
  init();
  int k = 0;
  for (int i = 0; i < 48; i++)
    if (mirror[i])
      normals[k++] = add(rot(i, V{1, 2, 3}), V{1, 2, 3}, -1);
  for (int g = 0; g < 48; g++)
    for (int t = 0; t < 512; t++) {
      int y = 0;
      for (int j = 0; j < 48; j++)
        if (mirror[j] & t)
          y |= mirror[M[inv[g]][M[j][g]]];
      conjug[g][t] = y;
    }
}
// Pick d0 in D with d0*y = c + v in the limiting type-II orbit.
// Test all chart orientations. Every displayed sign or membership below
// is unchanged when the radius grows from 7. The axial chart is doubled.
void setup(B D) {
  W.clear();
  V v0 = edge ? V{1, 1, 0} : V{2, 0, 0}, c0 = {-7, 0, 0};
  B done = 0;
  LOOP(w, D) {
    if (done & bit(w))
      continue;
    LOOP(t, D) if (right(D, M[inv[w]][t]) == D) done |= bit(t);
    set<pair<V, V>> visited;
    for (int i = 0; i < 48; i++) {
      if (!visited.emplace(rot(i, v0), rot(i, c0)).second)
        continue;
      Place p{};
      p.idx = i;
      p.v = rot(i, v0);
      p.c = rot(i, c0);
      p.w = rot(inv[w], add(p.c, p.v));
      p.rv = M[i][M[edge ? 22 : 4][inv[i]]];
      require(rot(p.rv, p.v) == add(V{}, p.v, -1));
      bool ok = 1;
      p.FR.push(p.v);
      p.EQ.push(p.c);
      LOOP(d, D) {
        V u = rot(d, p.w), z = add(u, p.v, -1);
        if (mag(z) > 7) {
          ok = 0;
          break;
        }
        p.FR.push(u);
        p.EQ.push(z);
      }
      if (!ok)
        continue;
      for (int h = 0; h < 48; h++) {
        V u = rot(inv[h], p.w), z = add(u, p.v);
        if (mag(z) > 7)
          continue;
        p.hvalid |= bit(h);
        Face a = p.EQ, b = p.FR;
        a.push(u);
        b.push(z);
        p.he[h] = a.plus & a.minus;
        p.hf[h] = b.plus & b.minus;
      }
      W.push_back(p);
    }
  }
}
using Pair = pair<B, B>;
set<Pair> uniq;
map<B, vector<int>> Lcache;
map<B, B> Ecache;
// Canonicalize by common left multiplication and right actions fixing c,v.
void save(B e, B f) {
  Pair best{U, U};
  for (int u : {0, 1, 2, 3, 8, 9, 10, 11}) {
    if (edge && u > 1)
      continue;
    B x = right(e, u), y = right(f, u);
    if (!Lcache.count(x)) {
      B w = U;
      auto &V = Lcache[x];
      for (int i = 0; i < 48; i++) {
        B z = left(x, i);
        if (z < w) {
          w = z;
          V.clear();
        }
        if (z == w)
          V.push_back(i);
      }
      Ecache[x] = w;
    }
    for (auto i : Lcache.at(x))
      best = min(best, Pair{Ecache.at(x), left(y, i)});
  }
  uniq.insert(best);
}
// E = A h. A cross-mirror would force two required points onto opposite sides.
void further(B f, B A, int mir) {
  int em = mirrors(A);
  stats[0]++;
  B ok = 0;
  for (int g = 0; g < 48; g++)
    if (!(right(A, g) & f))
      ok |= bit(g);
  for (auto &p : W) {
    stats[1]++;
    if (!p.FR.good(mir))
      continue;
    stats[2]++;
    LOOP(k, ok) {
      int h = M[k][p.rv];
      if (!(bit(h) & p.hvalid))
        continue;
      stats[3]++;
      int me = conjug[h][em];
      if ((me & p.he[h]) || (mir & p.hf[h]))
        continue;
      stats[4]++;
      save(right(A, M[h][p.idx]), right(f, p.idx));
    }
  }
}
// Exact-one propagation. If a node cap is reached, retain the candidate.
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
    V u = rot(g, add(add(V{edge ? 140 : 70, 0, 0},
                         V{20 * p[0], 20 * p[1], 20 * p[2]}),
                     eps));
    V slope = rot(g, V{1, 0, 0});
    Face signs;
    for (int j = 0; j < 9; j++) {
      int a = scale(normals[j], u), b = scale(normals[j], slope);
      require(a != 0);
      if (a > 0 && b >= 0)
        signs.plus |= 1 << j;
      if (a < 0 && b <= 0)
        signs.minus |= 1 << j;
    }
    return signs;
  }
  Block(int depth, int ep = 0) : dep(depth) {
    eps = rot(ep, V{-7, 2, 1});
    for (int j = 0; j <= dep; j++)
      for (int y = -j; y <= j; y++)
        for (int z = -j; z <= j; z++) {
          V p = {-j, y, z};
          if (!inside(p) || (edge && (j + y + z) % 2))
            continue;
          idx[p] = board.size();
          board.push_back(p);
        }
    x.init(48 * idx.size(), 48 * idx.size() * 2);
    for (int g = 0; g < 48; g++) {
      V d = rot(inv[g], edge ? V{1, 1, 0} : V{1, 0, 0});
      for (auto [p, i] : idx) {
        V q = add(p, d), r = add(p, d, -1);
        if (inside(q))
          var.push_back(
              {i, idx.count(q) ? idx[q] : -1, g, guard(p, g), guard(q, g)});
        if (!idx.count(r) && inside(r))
          var.push_back({-1, i, g, guard(r, g), guard(p, g)});
      }
    }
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

// Representatives of the four-subsets under D -> a D b.
vector<B> shapes() {
  vector<B> out;
  set<B> seen;
  for (int i = 1; i < 48; i++)
    for (int j = i + 1; j < 48; j++)
      for (int k = j + 1; k < 48; k++) {
        B d = 1 | bit(i) | bit(j) | bit(k);
        if (seen.count(d))
          continue;
        out.push_back(d);
        for (int b = 0; b < 48; b++) {
          B t = right(d, b);
          LOOP(a, t) seen.insert(left(t, inv[a]));
        }
      }
  require(out.size() == 277 && seen.size() == 16215);
  return out;
}

void check(bool branch, const vector<B> &reps) {
  edge = branch;
  fill(stats, stats + 12, 0);
  uniq.clear();
  long long stage1 = 0, stage2 = 0;
  for (B d : reps) {
    Search q;
    setup(d);
    q.run(d);
    stage1 += q.cnt[1];
    stage2 += q.cnt[2];
  }
  cout << (edge ? "edge" : "axis") << "  F,D: " << stage1 << " -> " << stage2
       << "  raw charts: " << stats[4] << "  pairs: " << uniq.size() << endl;
  Face reqE, reqF;
  reqE.push(V{-7, 0, 0});
  reqF.push(edge ? V{1, 1, 0} : V{2, 0, 0});
  reqF.push(edge ? V{-6, 1, 0} : V{-5, 0, 0});
  vector<array<B, 4>> items;
  for (auto [e, f] : uniq) {
    int me = mirrors(e), mf = mirrors(f);
    set<int> AE, AF;
    for (int i = 0; i < 48; i++) {
      int a = sm[i] & me, b = sm[i] & mf;
      if (reqE.ok(me, a))
        AE.insert(a);
      if (reqF.ok(mf, b))
        AF.insert(b);
    }
    for (int a : AE)
      for (int b : AF)
        items.push_back({e, f, B(a), B(b)});
  }
  cout << "chambers: " << items.size();
  for (int depth = 0; depth <= (edge ? 3 : 1); depth++) {
    Block Z(depth);
    vector<array<B, 4>> kept;
    for (auto u : items) {
      auto [e, f, a, b] = u;
      if (Z.run(e, f, mirrors(e), int(a), mirrors(f), int(b), 250))
        kept.push_back(u);
    }
    items.swap(kept);
    cout << " -> " << items.size();
  }
  cout << endl;
  require(items.empty());
}
} // namespace
int main() {
  starts();
  auto reps = shapes();
  check(true, reps);
  check(false, reps);
  cout << "PASS" << endl;
}
