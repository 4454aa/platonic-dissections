// O21-all.md. The proof uses all signed permutations of three coordinates.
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
#include <utility>
#include <vector>

using namespace std;
namespace {
static_assert(sizeof(int) >= 4);
void require(bool z) {
  if (!z)
    throw logic_error("internal check failed");
}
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
  require(G.size() == 48 && G[0] == V{1, 2, 3} && G[7] == V{-1, -2, -3});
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

V add(V a, V b, int f = 1) {
  for (int i = 0; i < 3; i++)
    a[i] += f * b[i];
  return a;
}
int scale(V a, V b) { return inner_product(a.begin(), a.end(), b.begin(), 0); }
struct Face {
  int plus = 0, minus = 0;
  bool ok(int m, int a) const {
    return !(m & ((a & minus) | ((511 ^ a) & plus)));
  }
};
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

using Pair = pair<B, B>;
set<Pair> uniq;
map<B, vector<int>> Lcache;
map<B, B> Ecache;

// Normalize the pair only by common left multiplication.
void save(B e, B f) {
  auto &w = Ecache[e];
  auto &t = Lcache[e];
  if (!w) {
    w = U;
    for (int i = 0; i < 48; i++) {
      B z = left(e, i);
      if (z < w) {
        w = z;
        t.clear();
      }
      if (z == w)
        t.push_back(i);
    }
  }
  B y = U;
  for (int i : t)
    y = min(y, left(f, i));
  uniq.emplace(w, y);
}
// Exact-one propagation. If a node cap is reached, retain the candidate.
struct Exact {
  vector<array<int, 24>> row;
  vector<int> n, trail, value;
  vector<array<int, 48>> col;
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
    require(n[i] < 24 && m[v] < 48);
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
// Ray coordinates are (N,v_1,v_2,v_3), up to positive rescaling. A region
// denotes all strictly positive linear combinations of its listed rays.
using Ray = array<int, 4>;
using Region = vector<Ray>;
constexpr Ray O = {1, 0, 0, 0};
const Ray base[3] = {{4, 4, 0, 0}, {8, 4, 4, 0}, {8, 4, 2, 2}};
Ray shift(Ray t, int a) {
  t[0] += a * 4;
  return t;
}
Region width(int mask, int lo, int hi) {
  Region r;
  LOOP(i, mask) r.push_back(shift(base[i], lo));
  if (hi < 0)
    r.push_back(O);
  else if (hi > lo) {
    LOOP(i, mask) r.push_back(shift(base[i], hi));
  }
  return r;
}
// Entries past the last ray stay zero throughout.
using Points = array<V, 6>;
Points moveby(Points y, const Points &d, int sign = 1) {
  for (int i = 0; i < 6; i++)
    y[i] = add(y[i], d[i], sign);
  return y;
}
Points rotateBy(int g, const Points &y) {
  Points p;
  for (int i = 0; i < 6; i++)
    p[i] = rot(g, y[i]);
  return p;
}
Face combine(Face a, Face b) { return {a.plus | b.plus, a.minus | b.minus}; }
struct Domain {
  Region r;
  Points v{}, apex{};
  int n;
  explicit Domain(const Region &r) : r(r), n(r.size()) {
    require(n > 0 && n <= 6);
    for (int j = 0; j < n; j++) {
      for (int t : r[j])
        require(t >= 0 && t <= 16384);
      v[j] = {r[j][1], r[j][2], r[j][3]};
      apex[j] = {r[j][0], 0, 0};
    }
  }
  // The lower and upper bound tests can be inconclusive inside a region.
  // An all-zero support expression is resolved by a common infinitesimal.
  bool possible(const Points &p, V eps = {}) const {
    for (int k = 0; k < 8; k++) {
      V w = rot(k, V{1, 1, 1});
      bool pos = false, neg = false;
      for (int j = 0; j < n; j++) {
        int a = scale(w, p[j]) - r[j][0];
        if (a < 0) {
          neg = true;
          break;
        }
        if (a > 0)
          pos = true;
      }
      if (!neg && (pos || scale(w, eps) > 0))
        return false;
    }
    return true;
  }
  bool required(const Points &p, V eps) const {
    for (int k = 0; k < 8; k++) {
      V w = rot(k, V{1, 1, 1});
      bool neg = false;
      for (int j = 0; j < n; j++) {
        int a = scale(w, p[j]) - r[j][0];
        if (a > 0)
          return false;
        if (a < 0)
          neg = true;
      }
      if (!neg && scale(w, eps) > 0)
        return false;
    }
    return true;
  }
  Face side(const Points &p, V eps = {}) const {
    Face f;
    for (int k = 0; k < 9; k++) {
      bool pos = false, neg = false;
      for (int j = 0; j < n; j++) {
        int a = scale(normals[k], p[j]);
        pos |= a > 0;
        neg |= a < 0;
      }
      if (!pos && !neg) {
        int a = scale(normals[k], eps);
        pos = a > 0;
        neg = a < 0;
      }
      if (pos && !neg)
        f.plus |= 1 << k;
      if (neg && !pos)
        f.minus |= 1 << k;
    }
    return f;
  }
};

struct Chart {
  int i, h, badE, badF;
};
vector<Chart> charts[3];
int xmirrors, axisChoice[3], extraE, extraF;
vector<int> fixX, negX;
void axes() {
  for (int j = 0; j < 9; j++)
    if (normals[j][0])
      xmirrors |= 1 << j;
  for (int g = 0; g < 48; g++) {
    if (G[g][0] == 1)
      fixX.push_back(g);
    if (G[g][0] == -1)
      negX.push_back(g);
    if (G[g][0] > 0)
      axisChoice[G[g][0] - 1] = g;
  }
  require(fixX.size() == 8 && negX.size() == 8);
}
// Geometry of the type-II orbit tending to c+v. Unlike local probes,
// limiting points may sit exactly on a supporting plane or a mirror.
void setup(B D, const Domain &d) {
  for (auto &x : charts)
    x.clear();
  Points c0 = rotateBy(7, d.apex);
  auto cv = moveby(c0, d.v);
  Face signsF = combine(d.side(d.v), d.side(cv));
  Face signsE = combine(d.side(c0), d.side(rotateBy(7, cv)));
  extraE = signsE.plus & signsE.minus;
  extraF = signsF.plus & signsF.minus;
  B done = 0;
  LOOP(w, D) {
    if (done & bit(w))
      continue;
    LOOP(t, D) if (right(D, M[inv[w]][t]) == D) done |= bit(t);
    for (int i = 0; i < 48; i++)
      if (G[i][0] > 0) {
        auto v = rotateBy(i, d.v), c = rotateBy(i, c0);
        auto y = rotateBy(inv[w], moveby(c, v));
        Face a = d.side(c), b = d.side(v);
        bool good = true;
        LOOP(u, D) {
          auto p = rotateBy(u, y), q = moveby(p, v, -1);
          if (!d.possible(q)) {
            good = false;
            break;
          }
          a = combine(a, d.side(q));
          b = combine(b, d.side(p));
        }
        if (!good)
          continue;
        for (int h = 0; h < 48; h++) {
          auto p = rotateBy(inv[h], y), q = moveby(p, v);
          if (!d.possible(q))
            continue;
          Face x = combine(a, d.side(p)), z = combine(b, d.side(q));
          charts[G[i][0] - 1].push_back(
              {i, h, x.plus & x.minus, z.plus & z.minus});
        }
      }
  }
}
// At the positive x-apex, Q labels negate the x-axis and R labels fix it.
// A type-I cover can be normalized to include label 1 (the identity).
unordered_map<B, bool> firstCover;
bool typeI(B e) {
  auto it = firstCover.find(e);
  if (it != firstCover.end())
    return it->second;
  B r[8];
  for (int i = 0; i < 8; i++)
    r[i] = right(e, fixX[i]);
  for (int i = 1; i < 6; i++)
    if (!(e & r[i]))
      for (int j = i + 1; j < 7; j++)
        if (!((e | r[i]) & r[j]))
          for (int k = j + 1; k < 8; k++)
            if (!((e | r[i] | r[j]) & r[k]))
              return firstCover[e] = true;
  return firstCover[e] = false;
}
// A type-II cover using four F translates has a uniquely specified complement.
set<B> typeII(B f) {
  B r[8];
  for (int i = 0; i < 8; i++)
    r[i] = right(f, fixX[i]);
  set<B> result;
  for (int i = 0; i < 5; i++)
    for (int j = i + 1; j < 6; j++)
      if (!(r[i] & r[j]))
        for (int k = j + 1; k < 7; k++)
          if (!((r[i] | r[j]) & r[k]))
            for (int l = k + 1; l < 8; l++)
              if (!((r[i] | r[j] | r[k]) & r[l])) {
                B a = U ^ (r[i] | r[j] | r[k] | r[l]);
                for (int t : negX)
                  result.insert(right(a, t));
              }
  return result;
}
void further(B f, B A, int m) {
  int em = mirrors(A);
  for (int axis = 0; axis < 3; axis++) {
    auto &list = charts[axis];
    if (list.empty())
      continue;
    // g and any i in list differ on the right by a map fixing +x.
    int g = axisChoice[axis];
    // The number of mirrors involving x is unchanged by that right action.
    if (pc(conjug[g][m] & xmirrors) > pc(xmirrors & ~extraF))
      continue;
    set<B> T;
    bool built = false;
    array<int, 48> allowed{};
    for (auto z : list) {
      int me = conjug[z.h][em];
      if ((z.badF & m) || (z.badE & me))
        continue;
      int &pass = allowed[z.h];
      if (!pass) {
        B e = right(A, M[z.h][g]);
        if (typeI(e))
          pass = 1;
        else {
          if (!built) {
            T = typeII(right(f, g));
            built = true;
          }
          pass = T.count(e) ? 2 : -1;
        }
      }
      if (pass < 0)
        continue;
      if (pass == 2 && (conjug[z.i][me] & extraE))
        continue;
      save(right(A, M[z.h][z.i]), right(f, z.i));
    }
  }
}
struct Case {
  B e, f;
  int me, mf, a, b;
};
using Cases = vector<Case>;
Cases sides(const Domain &d) {
  auto c = rotateBy(7, d.apex);
  Face e0 = d.side(c), f0 = combine(d.side(d.v), d.side(moveby(c, d.v)));
  Cases out;
  for (auto [e, f] : uniq) {
    int me = mirrors(e), mf = mirrors(f);
    set<int> ae, af;
    for (int g = 0; g < 48; g++) {
      int a = sm[g] & me, b = sm[g] & mf;
      if (e0.ok(me, a))
        ae.insert(a);
      if (f0.ok(mf, b))
        af.insert(b);
    }
    for (int a : ae)
      for (int b : af)
        out.push_back({e, f, me, mf, a, b});
  }
  return out;
}

// One binary variable can have one or both of its ends on the marked board.
struct Edge {
  int i, j, g;
  Face a, b;
  bool allowed(const Case &t) const {
    return a.ok(t.me, t.a) && b.ok(t.mf, t.b);
  }
};
struct Probe {
  vector<Edge> edges;
  vector<char> required;
  int n;
  Exact x;
  // Additional starting points are used only for the last narrow cells.
  static V anchor(Ray ray, int mode) {
    auto [N, x, a, b] = ray;
    switch (mode) {
    case 0:
      return {N, 0, 0};
    case 1:
      return {N - x, x, 0};
    case 2:
      return {N - x + a, x - a, 0};
    case 3:
      return {N - x - a + b, x + a - b, 0};
    case 4:
      return {N - x + a - b, x - a + b, 0};
    case 5:
      return {N - a - b, a, b};
    case 6:
      return {N - x - a, x, a};
    case 7:
      return {N - 2 * a, a, a};
    case 8:
      return {N - 2 * b, b, b};
    case 9:
      return {x, a, b};
    case 10:
      return {N - x - b, 0, 0};
    default:
      throw logic_error("unknown anchor");
    }
  }
  Probe(const Region &r, int depth, int mode, bool exact) {
    Domain d(r);
    V eps = {-7, 2, 1};
    Points p0{}, delta[48];
    for (int j = 0; j < d.n; j++)
      p0[j] = anchor(r[j], mode);
    for (int g = 0; g < 48; g++)
      delta[g] = rotateBy(inv[g], d.v);
    vector<Points> board;
    map<Points, int> index;
    auto put = [&](const Points &p) {
      if (d.possible(p, eps) && index.emplace(p, board.size()).second)
        board.push_back(p);
    };
    put(p0);
    size_t first = 0;
    for (int step = 0; step < depth; step++) {
      size_t last = board.size();
      for (size_t i = first; i < last; i++)
        for (int g = 0; g < 48; g++)
          put(moveby(board[i], delta[g]));
      first = last;
    }
    n = board.size();
    for (auto &p : board)
      required.push_back(d.required(p, eps));
    for (int g = 0; g < 48; g++) {
      auto face = [&](const Points &p) {
        return d.side(rotateBy(g, p), rot(g, eps));
      };
      for (int i = 0; i < n; i++) {
        const auto &p = board[i];
        auto q = moveby(p, delta[g]), t = moveby(p, delta[g], -1);
        if (d.possible(q, eps)) {
          auto j = index.find(q);
          edges.push_back(
              {i, j == index.end() ? -1 : j->second, g, face(p), face(q)});
        }
        if (!index.count(t) && d.possible(t, eps))
          edges.push_back({-1, i, g, face(t), face(p)});
      }
    }
    if (exact)
      x.init(48 * n, edges.size() + n);
  }
  // Shallow boards use the exact-one equations directly. At an optional
  // site, an extra variable may cover all 48 rows, i.e. leave the site empty.
  bool run(const Case &t, int cap) {
    x.clear(cap);
    B e[48], f[48];
    for (int g = 0; g < 48; g++) {
      e[g] = right(t.e, g);
      f[g] = right(t.f, g);
    }
    for (int i = 0; i < n; i++)
      if (!required[i])
        for (int k = 0; k < 48; k++)
          x.link(48 * i + k, edges.size() + i);
    for (int i = 0; i < int(edges.size()); i++) {
      auto &a = edges[i];
      if (!a.allowed(t))
        continue;
      if (a.i >= 0) {
        LOOP(k, e[a.g]) x.link(48 * a.i + k, i);
      }
      if (a.j >= 0) {
        LOOP(k, f[a.g]) x.link(48 * a.j + k, i);
      }
    }
    for (int j = 0; j < 48 * n; j++)
      if (!x.one(j))
        return false;
    return x.dfs(0);
  }
};

// On larger boards use complete local label patterns. A pattern contains
// the Q and R label masks at one site, before applying E and F.
struct Patterns {
  vector<B> first, second[48];
  void enumerate(B *table, B used, B hit, vector<B> &out) {
    if (hit == U) {
      out.push_back(used);
      return;
    }
    B next = bit(ix(U ^ hit));
    for (int g = 0; g < 48; g++)
      if ((next & table[g]) && !(hit & table[g]))
        enumerate(table, used | bit(g), hit | table[g], out);
  }
  explicit Patterns(const Case &c) {
    B e[48], f[48];
    vector<B> u, v;
    for (int g = 0; g < 48; g++) {
      e[g] = right(c.e, g);
      f[g] = right(c.f, g);
    }
    // Normalize the first Q label to the identity.
    enumerate(e, 1, c.e, u);
    enumerate(f, 0, c.e, v);
    for (int g = 0; g < 48; g++) {
      for (B b : u)
        first.push_back(right(b, g));
      for (B b : v)
        second[g].push_back(right(b, g));
    }
    sort(first.begin(), first.end());
    first.erase(unique(first.begin(), first.end()), first.end());
  }
};
struct Masks {
  B Q = 0, R = 0, q = 0, r = 0; // Upper bounds followed by lower bounds.
  int count = 0;
};
struct Propagate {
  const Probe &b;
  const Patterns &patterns;
  vector<Masks> x;
  vector<array<int, 48>> out, in;
  int left;
  Propagate(const Probe &b, const Patterns &p, const Case &c, int cap)
      : b(b), patterns(p), x(b.n), out(b.n), in(b.n), left(cap) {
    for (int i = 0; i < b.n; i++) {
      out[i].fill(-1);
      in[i].fill(-1);
    }
    for (const Edge &t : b.edges) {
      if (!t.allowed(c))
        continue;
      if (t.i >= 0) {
        x[t.i].Q |= bit(t.g);
        out[t.i][t.g] = t.j;
      }
      if (t.j >= 0) {
        x[t.j].R |= bit(t.g);
        in[t.j][t.g] = t.i;
      }
    }
  }
  template <class F> void visit(int i, F add) const {
    const Masks &a = x[i];
    if (!a.r)
      for (B c : patterns.first)
        if (!(c & ~a.Q) && !(a.q & ~c))
          add(c, 0);
    LOOP(g, a.Q) {
      if (a.q & ~bit(g))
        continue;
      for (B d : patterns.second[g])
        if (!(d & ~a.R) && !(a.r & ~d))
          add(bit(g), d);
    }
  }
  bool dfs(int start = -1, B choiceQ = 0, B choiceR = 0) {
    if (--left < 0)
      return true;
    vector<int> todo;
    vector<char> queued(b.n);
    auto queue = [&](int i) {
      if (!queued[i]) {
        todo.push_back(i);
        queued[i] = true;
      }
    };
    if (start < 0) {
      for (int i = 0; i < b.n; i++)
        queue(i);
    } else
      queue(start);
    for (size_t k = 0; k < todo.size(); k++) {
      int i = todo[k];
      queued[i] = false;
      Masks &a = x[i];
      B Q = 0, R = 0, q = U, r = U;
      int n = 0;
      if (!b.required[i] && !a.q && !a.r && i != start)
        q = r = 0;
      // Union = potentially selected, intersection = forced.
      visit(i, [&](B c, B d) {
        if (i == start && (c != choiceQ || d != choiceR))
          return;
        Q |= c;
        R |= d;
        q &= c;
        r &= d;
        n++;
      });
      if (!n && (b.required[i] || a.q || a.r || i == start))
        return false;
      LOOP(g, a.Q & ~Q) {
        int j = out[i][g];
        if (j >= 0) {
          x[j].R &= ~bit(g);
          queue(j);
        }
      }
      LOOP(g, a.R & ~R) {
        int j = in[i][g];
        if (j >= 0) {
          x[j].Q &= ~bit(g);
          queue(j);
        }
      }
      LOOP(g, q & ~a.q) {
        int j = out[i][g];
        if (j >= 0) {
          x[j].r |= bit(g);
          queue(j);
        }
      }
      LOOP(g, r & ~a.r) {
        int j = in[i][g];
        if (j >= 0) {
          x[j].q |= bit(g);
          queue(j);
        }
      }
      a = {Q, R, q, r, n};
    }
    int i = -1;
    for (int j = 0; j < b.n; j++) {
      auto &a = x[j];
      if (a.count <= 1 || (!b.required[j] && !a.q && !a.r))
        continue;
      if (i < 0 || a.count < x[i].count)
        i = j;
      if (x[i].count == 2)
        break;
    }
    // When all forced sites are fixed it is safe to retain the case.
    if (i < 0)
      return true;
    vector<Pair> choices;
    visit(i, [&](B c, B d) { choices.emplace_back(c, d); });
    require(int(choices.size()) == x[i].count);
    auto old = x;
    for (auto [c, d] : choices) {
      if (dfs(i, c, d))
        return true;
      x = old;
    }
    return false;
  }
};
long long checks[5] = {}, boards[5] = {}, largest[5] = {};
Cases filter(const Region &r, const Cases &cases, int depth, int cap,
             int anchor = 0) {
  if (cases.empty())
    return {};
  bool exact = depth <= 1;
  Probe b(r, depth, anchor, exact);
  boards[depth]++;
  checks[depth] += cases.size();
  largest[depth] = max(largest[depth], static_cast<long long>(b.n));
  Cases out;
  for (const Case &c : cases) {
    if (exact) {
      if (b.run(c, cap))
        out.push_back(c);
    } else {
      Patterns p(c);
      if (Propagate(b, p, c, cap).dfs())
        out.push_back(c);
    }
  }
  return out;
}
// Break an open prism into open simplices, including every internal face.
vector<Region> prism(int mask, int lo) {
  Region L = width(mask, lo, lo), H = width(mask, lo + 1, lo + 1);
  vector<Region> out;
  int n = L.size();
  for (int j = 0; j < n; j++) {
    for (int t = j; t <= min(n - 1, j + 1); t++) {
      Region a(L.begin() + t, L.end());
      a.insert(a.end(), H.begin(), H.begin() + j + 1);
      out.push_back(a);
    }
  }
  return out;
}
// Bisect the longest edge. The factor two preserves a common denominator.
vector<Region> bisect(const Region &r) {
  int a = -1, b = -1, dmax = 0;
  for (int i = 0; i < int(r.size()); i++)
    for (int j = i + 1; j < int(r.size()); j++) {
      require(r[i][1] == r[j][1]);
      int d = 0;
      for (int t = 0; t < 4; t++) {
        int v = r[i][t] - r[j][t];
        d += v * v;
      }
      if (d > dmax) {
        a = i;
        b = j;
        dmax = d;
      }
    }
  require(a >= 0);
  auto twice = [](Ray r) {
    for (auto &x : r)
      x *= 2;
    return r;
  };
  Ray m = r[a];
  for (int t = 0; t < 4; t++)
    m[t] += r[b][t];
  Region other{m};
  for (int i = 0; i < int(r.size()); i++)
    if (i != a && i != b)
      other.push_back(twice(r[i]));
  Region L{twice(r[a])}, H{twice(r[b])};
  L.insert(L.end(), other.begin(), other.end());
  H.insert(H.end(), other.begin(), other.end());
  return {L, H, other};
}
int subregions, maxlevel;
void verify(const Region &r, const Cases &src, int level, bool bounded) {
  if (src.empty())
    return;
  subregions++;
  maxlevel = max(maxlevel, level);
  auto z = filter(r, src, 3, 45);
  if (z.empty())
    return;
  if (level >= 2) {
    for (int a : {9, 10})
      z = filter(r, z, 2, 35, a);
    if (z.empty())
      return;
  }
  z = filter(r, z, 4, 65);
  if (z.empty())
    return;
  if (level >= 4) {
    for (int a : {1, 2, 3, 4, 5, 6, 7, 8})
      z = filter(r, z, 3, 50, a);
    if (z.empty())
      return;
  }
  if (!bounded || r.size() < 2 || level >= 10) {
    cerr << "Unresolved " << z.size() << " at ";
    for (auto v : r) {
      for (int j : v)
        cerr << j << " ";
      cerr << " | ";
    }
    cerr << endl;
    throw logic_error("region not eliminated");
  }
  for (const auto &s : bisect(r))
    verify(s, z, level + 1, true);
}
void check(int mask, int high, const vector<B> &reps) {
  auto r = width(mask, 0, high);
  Domain d(r);
  uniq.clear();
  long long first = 0, second = 0;
  for (B s : reps) {
    setup(s, d);
    Search q;
    q.run(s);
    first += q.cnt[1];
    second += q.cnt[2];
  }
  require(first == 16349475 && second == 4635282 && !uniq.empty());
  auto z = sides(d);
  cout << "region " << mask << " " << high << " pairs " << uniq.size()
       << " cases " << z.size() << flush;
  for (int dep = 0; dep <= 3; dep++) {
    z = filter(r, z, dep, dep == 0 ? 15 : dep == 1 ? 25 : dep == 2 ? 25 : 30);
    cout << " -> " << z.size() << flush;
  }
  subregions = maxlevel = 0;
  if (!z.empty()) {
    if (!high)
      verify(r, z, 0, true);
    else {
      for (int t : {1, 2})
        verify(width(mask, t, t), z, 0, true);
      verify(width(mask, 2, -1), z, 0, false);
      for (int lo : {0, 1}) {
        auto broad = width(mask, lo, lo + 1);
        auto kept = filter(broad, z, 3, 40);
        kept = filter(broad, kept, 4, 20);
        cout << " band " << lo << " " << kept.size() << flush;
        for (auto &cell : prism(mask, lo))
          verify(cell, kept, 0, true);
      }
    }
  }
  cout << " subregions " << subregions << " bisections " << maxlevel << " PASS"
       << endl;
}
} // namespace
int main() {
  starts();
  axes();
  auto reps = shapes();
  for (int m : {7, 6, 5, 4, 3})
    for (int h : {-1, 0}) {
      check(m, h, reps);
    }
  for (int d = 0; d <= 4; d++)
    cout << "depth " << d << " boards " << boards[d] << " checks " << checks[d]
         << " largest " << largest[d] << endl;
  cout << "PASS" << endl;
}
