// O11-mixed.md. Standalone finite verification, C++17. All masks are subsets
// of the 48 signed coordinate permutations, written as images of e1,e2,e3.
// M[g][h] = g after h. R(X,h) and L(X,h) translate the set X to Xh and hX.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>
using namespace std;
using Mask = uint64_t;
using V = array<int, 3>;
constexpr Mask bit(int x) { return 1ull << x; }
constexpr Mask full = bit(48) - 1;
int pop(Mask s) { return __builtin_popcountll(s); }
int first(Mask s) { return __builtin_ctzll(s); }
#define each(i, z)                                                             \
  for (Mask rem##i = (z), i = rem##i ? first(rem##i) : 0; rem##i;              \
       rem##i &= rem##i - 1, i = rem##i ? first(rem##i) : 0)
int M[48][48], inv[48];
V G[48];
int sgn(int x) { return x < 0 ? -1 : 1; }
void init() {
  V v{1, 2, 3};
  int n = 0;
  do {
    for (int i = 0; i < 8; i++) {
      G[n] = v;
      for (int k = 0; k < 3; k++)
        if ((i >> k) & 1)
          G[n][k] *= -1;
      n++;
    }
  } while (next_permutation(v.begin(), v.end()));
  for (int i = 0; i < 48; i++)
    for (int j = 0; j < 48; j++) {
      for (int k = 0; k < 3; k++) {
        int x = G[j][k];
        v[k] = sgn(x) * G[i][abs(x) - 1];
      }
      M[i][j] = find(G, G + 48, v) - G;
      if (M[i][j] == 0)
        inv[i] = j;
    }
}
Mask R(Mask a, int h) {
  Mask v = 0;
  each(i, a) v |= bit(M[i][h]);
  return v;
}
Mask L(Mask a, int h) {
  Mask v = 0;
  each(i, a) v |= bit(M[h][i]);
  return v;
}
Mask product(Mask a, Mask b) {
  Mask v = 0;
  each(i, b) v |= R(a, i);
  return v;
}
bool canonical(Mask a) {
  each(i, a) if (L(a, inv[i]) < a || R(a, inv[i]) < a) return false;
  for (int t = 0; t < 48; t++) {
    Mask u = R(a, t);
    each(i, u) if (L(u, inv[i]) < a) return false;
  }
  return true;
}
bool rightcan(Mask a) {
  each(i, a) if (R(a, inv[i]) < a) return false;
  return true;
}
struct Table {
  Mask out[48], by[48] = {}, free[48] = {};
  Mask F;
  explicit Table(Mask f) : F(f) {
    for (int i = 0; i < 48; i++) {
      out[i] = R(f, i);
      each(j, out[i]) by[j] |= bit(i);
    }
    for (int i = 0; i < 48; i++)
      for (int j = 0; j < 48; j++)
        if (!(out[i] & out[j]))
          free[i] |= bit(j);
  }
  bool fill(Mask o) {
    if (!o)
      return true;
    each(i, by[first(o)]) if (!(out[i] & ~o) && fill(o ^ out[i])) return true;
    return false;
  }
  bool trans() {
    for (int h = 0; h < 3; h++) {
      int m = 0;
      each(g, F) m |= 1 << (3 + G[g][h]);
      if (__builtin_popcount(m) == 6)
        return true;
    }
    return false;
  }
  template <class Fn> void Y(Fn emit) {
    each(i, free[0]) each(j, free[0] & free[i]) {
      if (i < j && rightcan(1 | bit(i) | bit(j)))
        emit(1 | bit(i) | bit(j));
    }
  }
};
using K = tuple<Mask, Mask, Mask>;
V A{1, 0, 0}, B{1, 1, 0}, C{2, 1, 1};
V image(int g, V x) {
  V y;
  for (int i = 0; i < 3; i++) {
    int d = G[g][i];
    y[abs(d) - 1] = sgn(d) * x[i];
  }
  return y;
}
V add(V x, V y, int s = 1) {
  for (int i = 0; i < 3; i++)
    x[i] += s * y[i];
  return x;
}
bool trans(Mask f) {
  int b = 0;
  each(g, f) b |= 1 << (G[g][0] + 3);
  return __builtin_popcount(b) == 6;
}
Mask conj(Mask f, int g) { return R(L(f, g), inv[g]); }
Mask canleft(Mask f) {
  Mask t = full;
  each(i, f) t = min(t, L(f, inv[i]));
  return t;
}
int dot(V a, V b) { return inner_product(a.begin(), a.end(), b.begin(), 0); }
struct Directions {
  vector<V> D;
  int a[48][6], sign[48][6];
  int n;
  void prepare(int k) {
    for (int i = -1; i <= 1; i++)
      for (int j = -1; j <= 1; j++)
        for (int t = -1; t <= 1; t++) {
          V p{i, j, t};
          if (i * 9 + j * 3 + t > 0 && dot(p, p) == k)
            D.push_back(p);
        }
    n = D.size();
    for (int i = 0; i < n; i++)
      for (int g = 0; g < 48; g++) {
        V p = image(g, D[i]);
        int s = 1;
        if (p[0] * 9 + p[1] * 3 + p[2] < 0) {
          s = -1;
          for (int &x : p)
            x = -x;
        }
        sign[g][i] = s;
        a[g][i] = find(D.begin(), D.end(), p) - D.begin();
      }
  }
  bool singular(int z[][6]) const {
    long long v[64] = {1};
    for (int x = 1; x < (1 << n); x++) {
      int i = __builtin_popcount(x) - 1, c = 1;
      each(j, x) {
        v[x] += c * z[i][j] * v[x ^ (1 << j)];
        c = -c;
      }
    }
    return v[(1 << n) - 1] == 0;
  }
  bool test(Mask E, Mask F) const {
    int e[6][6] = {}, o[6][6] = {};
    for (Mask s : {E, F})
      each(g, s) for (int j = 0; j < n; j++) {
        e[a[g][j]][j]++;
        o[a[g][j]][j] += sign[g][j];
      }
    return singular(e) || singular(o);
  }
} dirs[3];
V mirrors[48];
void rankinit() {
  dirs[0].prepare(1);
  dirs[1].prepare(3);
  dirs[2].prepare(2);
  for (int g = 1; g < 48; g++) {
    int q = 0;
    for (int i = 0; i < 3; i++)
      if (abs(G[g][i]) == i + 1)
        q += sgn(G[g][i]);
    if (q == 1) {
      int j = 0;
      while (G[g][j] == j + 1)
        j++;
      mirrors[g][j] = 1;
      V x = add(mirrors[g], image(g, mirrors[g]), -1);
      if (x[0] * 9 + x[1] * 3 + x[2] < 0)
        for (int &t : x)
          t = -t;
      mirrors[g] = x;
    }
  }
}
Mask mir(Mask f) {
  Mask r = 0;
  each(g, f) each(h, f) if (h > g) {
    int k = M[inv[g]][h];
    if (mirrors[k] != V{})
      r |= bit(k);
  }
  return r;
}

bool rank_ok(Mask E, Mask F) {
  for (auto &d : dirs)
    if (!d.test(E, F))
      return false;
  return true;
}
// Every row requires exactly one true variable. Within the node budget,
// 0 means contradiction, 1 feasible, -1 unknown. We retain both 1 and -1.
struct ExactCover {
  struct List {
    int size = 0;
    int data[48];
    int *begin() { return data; }
    int *end() { return data + size; }
    void push_back(int x) {
      if (size >= 48)
        throw logic_error("oversize");
      data[size++] = x;
    }
  };
  vector<List> rows, incidence;
  vector<int> value, trail;
  int budget;
  ExactCover(int columns, int equations, int limit)
      : rows(equations), incidence(columns), value(columns, -1), budget(limit) {
  }
  void add(int row, int x) {
    rows[row].push_back(x);
    incidence[x].push_back(row);
  }
  void assign(int x, int v) {
    if (value[x] != -1)
      throw logic_error("double");
    value[x] = v;
    trail.push_back(x);
  }
  bool inspect(int i) {
    int ones = 0, free = 0, last = -1;
    for (int x : rows[i]) {
      if (value[x] == 1)
        ++ones;
      if (value[x] == -1) {
        ++free;
        last = x;
      }
    }
    if (ones > 1 || ones + free == 0)
      return false;
    if (ones == 1) {
      for (int x : rows[i])
        if (value[x] == -1)
          assign(x, 0);
    } else if (free == 1)
      assign(last, 1);
    return true;
  }
  bool propagate(size_t pos) {
    for (; pos < trail.size(); ++pos)
      for (int r : incidence[trail[pos]])
        if (!inspect(r))
          return false;
    return true;
  }
  int branch() {
    if (budget == 0)
      return -1;
    --budget;
    int best = -1, count = 100;
    for (int r = 0; r < int(rows.size()); ++r) {
      int free = 0;
      for (int x : rows[r])
        if (value[x] == -1)
          ++free;
      if (free && free < count) {
        count = free;
        best = r;
        if (count == 2)
          break;
      }
    }
    if (best == -1)
      return 1;
    size_t mark = trail.size();
    for (int x : rows[best])
      if (value[x] == -1) {
        assign(x, 1);
        if (propagate(mark)) {
          int answer = branch();
          if (answer)
            return answer;
        }
        while (trail.size() > mark) {
          value[trail.back()] = -1;
          trail.pop_back();
        }
      }
    return 0;
  }
  int solve() {
    for (int i = 0; i < int(rows.size()); ++i)
      if (!inspect(i))
        return 0;
    if (!propagate(0))
      return 0;
    return branch();
  }
};

// Normalize the 6-element F by left and right multiplication, require a
// factor F Y0 = G, then normalize |Y|=3 on the right. Factor G minus FY
// as E X with |E|=5, |X|=6. A fixed member of the complement belongs to X.
using Rows = map<K, vector<Mask>>;
Rows rows;
long long total = 0, tile = 0, axis = 0, trial = 0, found = 0, pairs = 0,
          nodes = 0;
struct Factor {
  Mask F, Y, goal;

  int n = 0;
  void dfs(Mask E, Mask X, Mask rest) {
    nodes++;
    if (!rest) {
      n++;
      rows[{F, X, Y}].push_back(E);
      return;
    }
    int p = first(rest);
    int a = pop(E), b = pop(X);
    auto extend = [&](int e, int x) {
      bool u = !(E & bit(e)), v = !(X & bit(x));
      if ((u && a == 5) || (v && b == 6))
        return;
      Mask h = bit(p);
      if (u && v) {
        Mask j = L(X, e);
        if (j & ~rest || j & h)
          return;
        h |= j;
        Mask k = R(E, x);
        if (k & ~rest || k & h)
          return;
        h |= k;
      } else if (u) {
        h = L(X, e);
        if (h & ~rest)
          return;
      } else if (v) {
        h = R(E, x);
        if (h & ~rest)
          return;
      } else
        throw logic_error("used");
      dfs(E | bit(e), X | bit(x), rest ^ h);
    };
    if (a == 5) {
      each(e, E) extend(e, M[inv[e]][p]);
    } else if (b == 6) {
      each(x, X) extend(M[p][inv[x]], x);
    } else {
      int j = first(X);
      each(x, goal) {
        int e = M[p][inv[x]];
        if (goal & bit(M[e][j]))
          extend(e, x);
      }
    }
  }
  void run() {
    trial++;
    int i = first(goal);
    dfs(1, bit(i), goal ^ bit(i));
    if (n) {
      found++;
      pairs += n;
    }
  }
};

void enumerate() {
  int m = 6;
  for (Mask x = bit(m - 1) - 1; x < bit(47);) {
    Mask f = 1 | x * 2, r = x & -x, t = x + r;
    x = (((x ^ t) >> 2) / r) | t;
    if (!canonical(f))
      continue;
    total++;
    Table u(f);
    if (!u.fill(full ^ f))
      continue;
    tile++;
    if (u.trans())
      axis++;

    u.Y([&](Mask y) {
      Factor test{f, y, full ^ product(f, y)};
      test.run();
    });
  }
  cout << "F canonical=" << total << " tile=" << tile << " transversal=" << axis
       << " FY=" << trial << " factorable=" << found << " EX=" << pairs << endl;
}
// Unique largest absolute displacement. Store the affine shift at each
// vertex of the parameter cell, multiplied by the vertex denominator.
struct Face {
  vector<V> vert;
  Mask X = 0, Y = 0, H = 0;
  int unknown = 0;
  explicit Face(vector<V> w) : vert(w) {
    for (int g = 0; g < 48; g++) {
      bool fix = true;
      for (int sign : {1, -1}) {
        bool ok = true, unk = false;
        for (int u : {-1, 1})
          for (int t : {-1, 1}) {
            bool pos = false, neg = false;
            for (auto v : vert) {
              auto d = add(v, image(inv[g], v), -sign);
              fix &= sign == -1 || d == V{};
              int val = -d[0] + u * d[1] + t * d[2];
              pos |= val > 0;
              neg |= val < 0;
            }
            if (pos && !neg)
              ok = false;
            if (pos && neg)
              unk = true;
          }
        if (ok)
          (sign == 1 ? X : Y) |= bit(g);
        unknown += ok && unk;
      }
      if (fix)
        H |= bit(g);
    }
    Y &= ~L(H, 7);
  }
};
Face mk(int j) {
  return Face((vector<vector<V>>{{A, B, C}, {A, B}, {A, C}, {B, C}, {C}})[j]);
}
struct Constraint {
  Mask X, Y;
  Mask posX[96] = {}, posY[96] = {}, negX[96] = {}, negY[96] = {};
  explicit Constraint(const Face &F, bool strict) : X(F.X), Y(F.Y) {
    Mask A = L(X, 0), B = L(Y, 0);
    for (int k = 1; k < 48; k++)
      if (mirrors[k] != V{})
        for (int u = 0; u < 2; u++)
          for (int v = 0; v < 2; v++) {
            V m = mirrors[k];
            each(i, v ? B : A) {
              int slope = dot(m, image(i, {1, 0, 0}));
              bool pos = strict && slope > 0, neg = strict && slope < 0;
              bool ge = true, le = true;
              for (auto w : F.vert) {
                int N = w[0] + w[1] + w[2];
                V p = image(i, add({N, 0, 0}, w, -1));
                int t = dot(m, add(p, w, u - v));
                ge &= t >= 0;
                le &= t <= 0;
                pos |= t > 0;
                neg |= t < 0;
              }
              int z = k + 48 * u;
              if (ge && pos && slope >= 0)
                (v ? posY : posX)[z] |= bit(i);
              if (le && neg && slope <= 0)
                (v ? negY : negX)[z] |= bit(i);
            }
          }
  }
  bool test(Mask E, Mask F, Mask x, Mask y) const {
    each(k, mir(F)) {
      if (!mirrors[k][0])
        return false;
      int z = k + 48;
      if ((x & negX[z]) || (y & negY[z]))
        return false;
    }
    each(k, mir(E)) {
      bool pos = (x & posX[k]) || (y & posY[k]);
      bool neg = (x & negX[k]) || (y & negY[k]);
      if (pos && neg)
        return false;
    }
    return true;
  }
};
using P = array<V, 3>;

P plusP(P p, P q, int s = 1) {
  for (int i = 0; i < 3; i++)
    p[i] = add(p[i], q[i], s);
  return p;
}
struct Geometry {
  P D[48] = {}; // q^-1 v
  Face f;
  Mask stab = 0;
  bool equal = false;
  Geometry(Face shape) : f(shape) {
    for (int g = 0; g < 48; g++) {
      if (G[g][0] == 1)
        stab |= bit(g);
      for (int j = 0; j < (int)f.vert.size(); j++)
        D[g][j] = image(inv[g], f.vert[j]);
    }
  }
  bool cone(P p) const {
    for (int y : {-1, 1})
      for (int z : {-1, 1}) {
        bool pos = false, neg = false;
        for (int j = 0; j < (int)f.vert.size(); j++) {
          auto [a, b, c] = p[j];
          int u = a + y * b + z * c;
          pos |= u > 0;
          neg |= u < 0;
        }
        if (pos && !neg)
          return false;
        if (equal) {
          bool outside = true;
          for (int j = 0; j < (int)f.vert.size(); j++) {
            auto [a, b, c] = p[j];
            auto [u, v, w] = f.vert[j];
            if (-a + y * b + z * c < 2 * (u + v + w))
              outside = false;
          }
          if (outside)
            return false;
        }
      }
    return true;
  }
};
struct Generic {
  Mask out[48], back[48] = {};
  explicit Generic(Mask e) {
    for (int i = 0; i < 48; i++) {
      out[i] = R(e, i);
      each(q, out[i]) back[q] |= bit(i);
    }
  }
};
struct Test {
  const Geometry &G;
  Generic E, F;
  Mask UE, UF;
  Test(const Geometry &g, Mask e, Mask f) : G(g), E(e), F(f) {}
  bool fill(Mask rest) {
    if (!rest)
      return true;
    int p = first(rest);
    each(q, UE & E.back[p]) if (!(E.out[q] & ~rest) &&
                                fill(rest ^ E.out[q])) return true;
    each(q, UF & F.back[p]) if (!(F.out[q] & ~rest) &&
                                fill(rest ^ F.out[q])) return true;
    return false;
  }
  bool local(P p, Mask x, Mask y) {
    Mask rest = full;
    each(q, x) {
      if (E.out[q] & ~rest)
        return false;
      rest ^= E.out[q];
    }
    each(q, y) {
      if (F.out[q] & ~rest)
        return false;
      rest ^= F.out[q];
    }
    if (!rest)
      return true;
    UE = UF = 0;
    for (int i = 0; i < 48; i++) {
      if (!(E.out[i] & ~rest) && G.cone(plusP(p, G.D[i])))
        UE |= bit(i);
      if (!(F.out[i] & ~rest) && G.cone(plusP(p, G.D[i], -1)))
        UF |= bit(i);
    }
    return fill(rest);
  }
  bool root(Mask x, Mask y) {
    map<P, pair<Mask, Mask>> W;
    auto a = plusP({}, G.D[0], -1);
    W[{}] = {0, G.stab};
    W[a] = {x, y};
    each(q, x) W[plusP(a, G.D[q])].second |= bit(q);
    each(q, y) W[plusP(a, G.D[q], -1)].first |= bit(q);
    each(q, G.stab) W[plusP({}, G.D[q], -1)].first |= bit(q);
    for (auto [p, c] : W)
      if (!G.cone(p) || !local(p, c.first, c.second))
        return false;
    return true;
  }
};
struct Patch {
  const Geometry &G;
  Mask e, f;
  vector<P> positions;
  vector<Mask> U, V;
  map<P, int> ids;
  Patch(const Geometry &g, Mask E, Mask F, int radius) : G(g), e(E), f(F) {
    auto ins = [&](P p) {
      if (!G.cone(p))
        return;
      auto [it, newp] = ids.emplace(p, int(positions.size()));
      if (newp)
        positions.push_back(p);
    };
    ins({});
    int a = 0;
    for (int t = 0; t < radius; t++) {
      int lim = positions.size();
      for (; a < lim; a++)
        for (int h : {1, -1})
          for (int q = 0; q < 48; q++)
            ins(plusP(positions[a], G.D[q], h));
    }
  }
  int solve(Mask X, Mask Y, int budget, int prefix = -1) {
    const auto n = positions.size();
    U.assign(n, full);
    V.assign(n, full);
    vector<int> forced(n);
    for (int i = 0; i < (int)n; i++) {
      P p = positions[i];
      if (p == P{})
        U[i] = 0, V[i] = G.stab, forced[i] = 1;
      else if (p == plusP({}, G.D[0], -1))
        U[i] = X, V[i] = Y, forced[i] = 1;
      else if (prefix > 0 && i < prefix)
        forced[i] = 1;
    }
    vector<array<int, 3>> edges;
    auto idx = [&](P p) {
      auto it = ids.find(p);
      return it == ids.end() ? -1 : it->second;
    };
    for (int i = 0; i < (int)n; i++) {
      P p = positions[i];
      each(q, U[i]) {
        auto t = plusP(p, G.D[q]);
        int j = idx(t);
        if ((j < 0 ? G.cone(t) : bool(V[j] & bit(q))))
          edges.push_back({i, j, int(q)});
      }
      each(q, V[i]) {
        auto t = plusP(p, G.D[q], -1);
        if (idx(t) < 0 && G.cone(t))
          edges.push_back({-1, i, int(q)});
      }
      if (!forced[i])
        edges.push_back({i, i, -1});
    }
    ExactCover s(int(edges.size()), n * 48, budget);
    for (int z = 0; z < (int)edges.size(); z++) {
      auto [i, j, q] = edges[z];
      if (q < 0) {
        for (int c = 0; c < 48; c++)
          s.add(48 * i + c, z);
        continue;
      }
      if (i >= 0)
        each(t, e) s.add(48 * i + M[t][q], z);
      if (j >= 0)
        each(t, f) s.add(48 * j + M[t][q], z);
    }
    return s.solve();
  }
};

void unique_case() {
  vector<Face> faces;
  vector<Geometry> geom;
  vector<Constraint> C, strict;
  for (int j = 0; j < 5; j++) {
    faces.push_back(mk(j));
    geom.emplace_back(faces.back());
    C.emplace_back(faces.back(), false);
    strict.emplace_back(faces.back(), true);
  }
  set<tuple<int, Mask, Mask, Mask, Mask>> seen;
  long long stats[5][4] = {}, special[5][4] = {};
  for (auto &[t, list] : rows) {
    auto [f, x, y] = t;
    if (!Table(f).trans())
      continue;
    for (int g = 0; g < 48; g++) {
      Mask a = conj(f, g);
      if (!trans(a))
        continue;
      Mask b = canleft(a);
      int l = 0;
      each(i, a) if (L(a, inv[i]) == b) {
        l = inv[i];
        break;
      }
      for (int r = 0; r < 48; r++) {
        Mask v = R(L(y, g), r);
        Mask z = R(x, r);
        each(s, z) {
          Mask u = L(z, inv[s]);
          for (int j = 0; j < 5; j++) {
            auto &w = faces[j];
            if ((u & ~w.X) || (w.H & ~u) || (v & ~w.Y))
              continue;
            int h = M[l][g];
            for (auto e : list) {
              Mask p = R(L(e, h), s);
              if (!C[j].test(p, b, u, v) || !rank_ok(p, b))
                continue;
              if (!seen.emplace(j, b, p, u, v).second)
                continue;
              geom[j].equal = !strict[j].test(p, b, u, v);
              auto &c = geom[j].equal ? special[j] : stats[j];
              c[0]++;
              Test t(geom[j], p, b);
              if (!t.root(u, v))
                continue;
              c[1]++;
              if (!Patch(geom[j], p, b, 2).solve(u, v, 5000))
                continue;
              c[2]++;
              if (!Patch(geom[j], p, b, 3).solve(u, v, 5000))
                continue;
              c[3]++;
            }
          }
        }
      }
    }
  }
  for (int j = 0; j < 5; j++) {
    cout << "unique " << j;
    for (auto c : stats[j])
      cout << " " << c;
    cout << " special";
    for (auto c : special[j])
      cout << " " << c;
    cout << endl;
    if (stats[j][3] || special[j][3])
      throw logic_error("surviving unique case");
  }
}
// Edge displacement e1+e2. At a mark (N-d,y,z) used here,
// d+y+z is odd and every end of an incident arc has d<=5.
struct Grid {
  vector<V> P;
  map<V, int> id;
  vector<array<int, 3>> arcs;
  int depth;
  bool valid(V p) { return -p[0] > abs(p[1]) + abs(p[2]); }
  Grid(int d) : depth(d) {
    for (int k = 1; k <= d; k++)
      for (int y = -k; y <= k; y++)
        for (int z = -k; z <= k; z++)
          if ((k + y + z) % 2 && abs(y) + abs(z) < k) {
            V p{-k, y, z};
            id[p] = P.size();
            P.push_back(p);
          }
    for (int i = 0; i < int(P.size()); i++) {
      auto p = P[i];
      for (int q = 0; q < 48; q++) {
        V b = image(inv[q], {1, 1, 0});
        V y = add(p, b);
        if (valid(y))
          arcs.push_back({i, id.count(y) ? id.at(y) : -1, q});
        V z = add(p, b, -1);
        if (valid(z) && !id.count(z))
          arcs.push_back({-1, i, q});
      }
    }
  }
  int solve(Mask E, Mask F, int limit, Mask X = full, Mask Y = full) {
    ExactCover t(arcs.size(), P.size() * 48, limit);
    for (int i = 0; i < int(arcs.size()); i++) {
      auto [u, v, q] = arcs[i];
      if ((u == 0 && !(X & bit(q))) || (v == 0 && !(Y & bit(q))))
        continue;
      if (u >= 0)
        each(g, E) t.add(u * 48 + M[g][q], i);
      if (v >= 0)
        each(g, F) t.add(v * 48 + M[g][q], i);
    }
    return t.solve();
  }
};
int signedimage(int g, int axis) { return sgn(axis) * G[g][abs(axis) - 1]; }
int edge(int a, int b) { return (1 << (a + 3)) | (1 << (b + 3)); }
struct EdgeSet {
  int vertices[48];
  Mask pool[7][48] = {};
  vector<int> rep;
  EdgeSet() {
    for (int g = 0; g < 48; g++) {
      vertices[g] = edge(G[g][0], G[g][1]);

      bool first = true;
      for (int h = 0; h < g; h++)
        if (vertices[h] == vertices[g])
          first = false;
      if (first)
        rep.push_back(g);
      for (int d : {1, -1, 2, -2, 3, -3})
        for (int q = 0; q < 48; q++) {
          int i = signedimage(q, d);
          if (vertices[g] & (1 << (i + 3)))
            pool[3 + d][g] |= bit(q);
        }
    }
  }
  bool pure(const Table &t, Mask P, Mask rest = full) {
    if (!rest)
      return true;
    each(q, t.by[first(rest)] & P) if (!(t.out[q] & ~rest) &&
                                       pure(t, P, rest ^ t.out[q])) return true;
    return false;
  }
  vector<int> allowed(Mask F) {
    vector<int> L;
    Table t(F);
    for (int g : rep)
      if (pure(t, pool[4][g]))
        L.push_back(g);
    return L;
  }
};
struct PairCase {
  EdgeSet d;
  vector<int> order, edges;
  Mask touches[48][48] = {}, crosses[48][48] = {};
  PairCase() {

    for (int g = 0; g < 48; g++)
      if (G[g][2] > 0)
        order.push_back(g);
    edges = d.rep;
    for (int s : edges)
      for (int r : order) {
        for (int i = 0; i < 48; i++) {
          int a = G[M[i][r]][0], b = G[M[i][r]][1], c = d.vertices[s];
          if (edge(a, b) & c)
            touches[s][r] |= bit(i);
          if ((c & (1 << (-a + 3))) && (c & (1 << (b + 3))))
            crosses[s][r] |= bit(i);
        }
      }
  }
  bool can(Mask x, Mask y, Mask f, vector<array<int, 3>> &good) {
    Table t(f);
    for (int s : edges)
      for (int r : order) {
        if ((x & ~touches[s][r]) || pop(x & crosses[s][r]) < 2)
          continue;
        for (int b : edges) {
          if (y & ~touches[b][r])
            continue;
          if (!d.pure(t, d.pool[4][b]))
            continue;
          good.push_back({s, r, b});
        }
      }
    return good.size();
  }
};

// For h=5 the mixed factor occurs either at p, or at a neighbor sharing
// at least two of the eight labels at a pure p.
void edge5() {
  PairCase pc;
  set<std::pair<Mask, Mask>> actions;
  long long counts[8] = {};
  for (auto &[k, P] : rows) {
    auto [f, x, y] = k;
    vector<array<int, 3>> U;
    if (!pc.can(x, y, f, U))
      continue;
    counts[0] += P.size() * U.size();
    for (auto [a, r, b] : U)
      for (int t = 0; t < 48; t++)
        if (pc.d.vertices[M[t][7]] == pc.d.vertices[a]) {
          Mask F = R(f, b), X = R(L(x, inv[t]), r), Y = R(::L(y, inv[b]), r);
          Mask P0 = 0;
          each(g, X) if (G[g][0] > 0 && G[g][0] <= 2 && G[g][1] < 0 &&
                         G[g][1] >= -2) P0 |= bit(g);
          if (pop(P0) < 2)
            throw logic_error("missing X");
          Mask out = product(F, P0);
          Mask pool = pc.d.pool[4][0];
          for (int g = 0; g < 48; g++)
            if (G[g][1] == -1 || G[g][1] == -2)
              pool &= ~bit(g);
          Table T(F);
          if (pop(out) != 6 * pop(P0) || !pc.d.pure(T, pool, full ^ out))
            continue;
          counts[1] += P.size();
          for (auto E0 : P) {
            Mask E = R(E0, t);
            if (!dirs[0].test(E, F) || !dirs[1].test(E, F) ||
                !dirs[2].test(E, F))
              continue;
            counts[2]++;
            if (pop(product(E, X) | product(F, Y)) != 48)
              throw logic_error("factor");
            actions.emplace(E, F);
          }
        }
  }
  for (auto &[k, P] : rows) {
    auto [f, x, y] = k;
    for (int h : {-1, 1, -2, 2, -3, 3})
      for (int a : pc.d.rep)
        if (!(x & ~pc.d.pool[h + 3][a]))
          for (int b : pc.d.rep)
            if (!(y & ~pc.d.pool[h + 3][b]))
              for (int t = 0; t < 48; t++)
                if (pc.d.vertices[M[t][7]] == pc.d.vertices[a])
                  for (auto E0 : P) {
                    Mask E = R(E0, t), F = R(f, b);
                    if (!dirs[0].test(E, F) || !dirs[1].test(E, F) ||
                        !dirs[2].test(E, F))
                      continue;
                    counts[3]++;
                    actions.emplace(E, F);
                  }
  }

  cout << "edge h=5";
  for (int i = 0; i < 4; i++)
    cout << " " << counts[i];
  cout << " distinct=" << actions.size();
  for (int d = 2; d <= 4; d++) {
    Grid grid(d);
    for (auto it = actions.begin(); it != actions.end();) {
      if (!grid.solve(it->first, it->second, 1000))
        it = actions.erase(it);
      else
        ++it;
    }
    cout << " " << actions.size();
  }
  cout << endl;
  if (!actions.empty())
    throw logic_error("surviving h=5 edge case");
}
// For h=3 exclude a pure F or mixed p. Independent left actions on X,Y
// and a common right action normalize the finite label enumeration.
Mask stab = 0, axisgroup = 0, S = 0, T = 0;
struct Cover {
  Mask out[48], by[48] = {};
  explicit Cover(Mask z) {
    for (int g = 0; g < 48; g++) {
      out[g] = L(z, g);
      each(i, out[g]) by[i] |= bit(g);
    }
  }
  template <class Fn> void fill(Mask rem, Mask f, Fn &fn) {
    if (!rem) {
      fn(f);
      return;
    }
    int b = 100, p = -1;
    each(i, rem) {
      int n = 0;
      each(g, by[i]) if (!(out[g] & ~rem)) n++;
      if (!n)
        return;
      if (n < b)
        b = n, p = i;
      if (b == 1)
        break;
    }
    each(g, by[p]) if (!(out[g] & ~rem)) fill(rem ^ out[g], f | bit(g), fn);
  }
};
bool leftnorm(Mask a, Mask subgroup) {
  each(g, subgroup) if (L(a, g) < a) return false;
  return true;
}
vector<Mask> pick(Mask u, int size, bool right) {
  vector<Mask> ans;
  for (Mask s = u; s; s = (s - 1) & u) {
    if (pop(s) != size || !leftnorm(s, stab))
      continue;
    bool ok = true;
    if (right)
      each(i, axisgroup) {
        Mask a = R(s, i);
        each(g, stab) if (L(a, g) < s) ok = false;
        if (!ok)
          break;
      }
    if (ok)
      ans.push_back(s);
  }
  return ans;
}
void base() {
  init();
  rankinit();
  for (int g = 0; g < 48; g++) {
    if (edge(G[g][0], G[g][1]) == edge(1, 2))
      stab |= bit(g);
    if (G[g][0] == 1)
      axisgroup |= bit(g);
    if (G[g][0] == 1 || G[g][0] == 2)
      S |= bit(g);
    if (G[g][0] == -1 || G[g][0] == -2)
      T |= bit(g);
  }
}

void edge3() {
  Grid g2(2), g3(3);
  auto YY = pick(S, 6, true);
  long long count = 0;
  set<Mask> fs;
  for (auto y : YY) {
    Cover g(y);
    auto fn = [&](Mask f) {
      fs.insert(canleft(f));
      count++;
    };
    g.fill(full ^ y, 1, fn);
  }
  long long stats[2][4] = {};
  auto check = [&](int i, Mask e, Mask f, Mask x, Mask y) {
    auto &c = stats[i];
    c[0]++;
    if (!rank_ok(e, f))
      return;
    c[1]++;
    if (!g2.solve(e, f, 500, x, y))
      return;
    c[2]++;
    if (!g3.solve(e, f, 500, x, y))
      return;
    c[3]++;
  };
  for (auto f : fs)
    for (int i = 0; i < 48; i++)
      for (int j = 0; j < i; j++)
        for (int k = 0; k < j; k++)
          check(0, bit(i) | bit(j) | bit(k), f, 0, full);
  auto Xs = pick(T, 8, false), Ys = pick(S, 3, true);
  long long c[4] = {};
  for (auto y : Ys) {
    Cover g(y);
    for (auto x : Xs) {
      Cover t(x);
      for (int i = 1; i < 48; i++) {
        Mask u = t.out[i];
        if (u & x)
          continue;
        for (int j = i + 1; j < 48; j++) {
          Mask v = t.out[j];
          if (v & (u | x))
            continue;
          Mask e = 1 | bit(i) | bit(j);
          if (canleft(e) != e)
            continue;
          c[0]++;
          auto fn = [&](Mask f) {
            c[1]++;
            Table v(f);
            if (!v.fill(full ^ f))
              return;
            c[2]++;
            each(k, stab) check(1, R(e, k), f, L(x, inv[k]), y);
          };
          g.fill(full ^ (u | v | x), 0, fn);
        }
      }
    }
  }
  cout << "edge h=3 pure lists " << YY.size() << " " << count << " "
       << fs.size() << endl;
  cout << "edge h=3 mixed lists " << Xs.size() << " " << Ys.size() << " "
       << c[0] << " " << c[1] << " " << c[2] << endl;
  for (int i = 0; i < 2; i++) {
    cout << "edge h=3 " << i;
    for (auto v : stats[i])
      cout << " " << v;
    cout << endl;
    if (stats[i][3])
      throw logic_error("surviving h=3 edge case");
  }
}
int main() {
  base();
  edge3();
  enumerate();
  edge5();
  unique_case();
  cout << "PASS" << endl;
}
