// Vertex displacements of a tetrahedron: no connected interior for k=10,14.
// See T10-T14-vertex.md. The initial vertex enumeration and cap data
// structures are adapted from ../unbounded/check_vertices.cpp.
// All arithmetic is integral. Requires only C++17 and GCC/Clang bit counts.
// S4 labels use lexicographic order and G[p][j] is the image of j.
// A 24-bit word denotes a set of labels. No SAT package is used.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
using namespace std;
using P = array<int, 4>;
using U = uint32_t;
P G[24];
int mul[24][24], iv[24];
U M[24][24], fix[4];
void init() {
  P p = {0, 1, 2, 3};
  int t = 0;
  do {
    G[t] = p;
    fix[p[0]] |= 1u << t;
    t++;
  } while (next_permutation(p.begin(), p.end()));
  for (int i = 0; i < 24; i++)
    for (int j = 0; j < 24; j++) {
      for (int k = 0; k < 4; k++)
        p[k] = G[i][G[j][k]];
      int id = find(G, G + 24, p) - G;
      mul[i][j] = id;
      M[i][j] = 1u << id;
      if (!id)
        iv[i] = j;
    }
}
inline int first(U w) { return __builtin_ctz(w); }
inline int pop(U w) { return __builtin_popcount(w); }
constexpr U all = (1u << 24) - 1;
// Minimize the bit mask among h R t containing the identity, t(0)=0.
bool canonical(U R) {
  for (int g = 0; g < 6; g++)
    for (U v = R; v; v &= v - 1) {
      int h = iv[mul[first(v)][g]];
      U x = 0;
      for (U w = R; w && x < R; w &= w - 1)
        x |= M[h][mul[first(w)][g]];
      if (x < R)
        return false;
    }
  return true;
}
// For output 0, enumerate rows p with pairwise disjoint pR covering all
// labels that send 0 to 0. Contributions away from that vertex are allowed.
struct Apex {
  U R, X[24];
  int maxr;
  vector<U> L[9];
  void rec(U c, U t, U mask, int d) {
    if ((mask & fix[0]) == fix[0])
      L[d].push_back(t);
    if (d == maxr)
      return;
    for (; c; c &= c - 1) {
      int p = first(c);
      if (mask & X[p])
        continue;
      rec(c & (c - 1), t | (1u << p), mask | X[p], d + 1);
    }
  }
  void solve(U w, int k) {
    R = w;
    maxr = min(24 / pop(w), min(k - 3, 8));
    for (auto &q : L)
      q.clear();
    for (int i = 0; i < 24; i++) {
      X[i] = 0;
      for (U v = R; v; v &= v - 1)
        X[i] |= M[i][first(v)];
    }
    rec(all, 0, 0, 0);
  }
};
using B = array<int, 9>;
using BB = array<int, 16>;
struct Record {
  B a;
  U row;
};
Record makeRec(U m, int l) {
  int h = 6 * l; // G[h](0)=l
  U x = 0;
  for (U z = m; z; z &= z - 1)
    x |= M[h][first(z)];
  B a{};
  for (U z = x; z; z &= z - 1) {
    int p = first(z);
    for (int i = 0; i < 3; i++) {
      int r = G[p][i];
      if (r == 3) {
        for (int j = 0; j < 3; j++)
          a[j * 3 + i]--;
      } else
        a[r * 3 + i]++;
    }
  }
  return {a, x};
}
inline int det(int a, int b, int c, int d, int e, int f, int g, int h, int i) {
  return (b * f - c * e) * g + (c * d - a * f) * h + (a * e - b * d) * i;
}
inline B plus2(const B &a, const B &b) {
  B z;
  for (int i = 0; i < 9; i++)
    z[i] = a[i] + b[i];
  return z;
}
// All 3-by-3 minors after subtracting row 3.
inline bool eval(const BB &f) {
  int c[12];
  for (int i = 0; i < 12; i++)
    c[i] = f[i] - f[12 + (i & 3)];
  return !(det(c[0], c[1], c[2], c[4], c[5], c[6], c[8], c[9], c[10]) ||
           det(c[0], c[1], c[3], c[4], c[5], c[7], c[8], c[9], c[11]) ||
           det(c[0], c[2], c[3], c[4], c[6], c[7], c[8], c[10], c[11]) ||
           det(c[1], c[2], c[3], c[5], c[6], c[7], c[9], c[10], c[11]));
}
using Family = array<U, 4>;
// Replace the last column by the sum of columns. For z=1+t,
// this is t times the row-count difference vector d. As k is
// 10 or 14, its first entry is nonzero. Divide by t symbolically,
// then project out d. The remaining 2 by 3 matrix must have rank <=1.
struct Rank {
  B b;
  P d;
  bool init(const BB &m) {
    if (!eval(m))
      return false;
    for (int i = 0; i < 3; i++) {
      d[i] = 0;
      for (int j = 0; j < 4; j++) {
        int v = m[4 * i + j] - m[12 + j];
        d[i] += v;
        if (j < 3)
          b[3 * i + j] = v;
      }
    }
    if (!d[0])
      throw logic_error("nonsorted sizes");
    return true;
  }
  bool ok(const B &a) const {
    int p = d[0] * a[3] - d[1] * a[0], q = d[0] * a[4] - d[1] * a[1],
        r = d[0] * a[5] - d[1] * a[2];
    int s = d[0] * a[6] - d[2] * a[0], t = d[0] * a[7] - d[2] * a[1],
        u = d[0] * a[8] - d[2] * a[2];
    return p * t == q * s && p * u == r * s && q * u == r * t;
  }
  bool pass(const B &a) const { return ok(a) && ok(plus2(a, b)); }
};
constexpr int Z = 12;
// Radius-n cap. D records the last three coordinates of each site.
// out[y][i] is y+e_i, or -1 when that target lies outside this cap.
struct Geometry {
  int nbase = 0, nsite;
  vector<P> D;
  vector<P> out;
  int col(P p) const { return (p[1] * Z + p[2]) * Z + p[3]; }
  explicit Geometry(int n) {
    if (n < 1 || n > Z - 2)
      throw logic_error("unsupported radius");
    int ix[Z * Z * Z];
    fill_n(ix, Z * Z * Z, -1);

    for (int t = 0; t <= n; t++)
      for (int i = 0; i <= t; i++)
        for (int j = 0; j <= t - i; j++) {
          P w = {n - t, i, j, t - i - j};
          ix[col(w)] = D.size();
          D.push_back(w);
        }
    nsite = D.size();
    nbase = nsite;
    out.resize(nbase);
    for (int y = 0; y < nbase; y++)
      for (int i = 0; i < 4; i++) {
        P z = D[y];
        z[i]++;
        out[y][i] = ix[col(z)];
      }
  }
};
// Exact cover on all cap targets. Cap rows contain at most 14 incidences.
// An ignored outside target only relaxes the constraints.
struct S {
  struct Row {
    int n, l[24];
  };
  vector<Row> rows, cols;
  vector<int> ban, used, free;
  int nr, nc, nodes = 0, budget, left;
  Geometry *geom;
  S(Geometry *geom) : geom(geom) {
    nr = 24 * geom->nbase;
    nc = 24 * geom->nsite;
    rows.resize(nr);
    cols.resize(nc);
    ban.resize(nr);
    used.resize(nc);
    free.resize(nc);
  }
  void build(const Family &A, U R) {

    fill(ban.begin(), ban.end(), 0);
    fill(used.begin(), used.end(), 0);
    for (int i = 0; i < 24; i++) {
      Row m{};
      m.n = 0;
      for (int j = 0; j < 4; j++)
        for (U u = A[j]; u; u &= u - 1) {
          int p = first(u), v = mul[p][i], r = G[iv[v]][j];
          m.l[m.n++] = 24 * r + v;
        }
      for (int r = 0; r < nr; r += 24) {
        const auto &s = geom->out[r / 24];
        auto &x = rows[r + i];
        x.n = 0;
        for (int j = 0; j < m.n; j++) {
          int t = m.l[j], q = s[t / 24];
          if (q < 0)
            continue;
          int c = q * 24 + t % 24;
          x.l[x.n++] = c;
        }
      }
    }
    for (auto &c : cols)
      c.n = 0;
    for (int i = 0; i < nr; i++) {
      if (i < 24 && R && !(R & (1u << i))) {
        ban[i] = 1;
        continue;
      }
      for (int j = 0; j < rows[i].n; j++) {
        auto &c = cols[rows[i].l[j]];
        c.l[c.n++] = i;
      }
    }
    for (int i = 0; i < nc; i++)
      free[i] = cols[i].n;
    left = nc;
    if (R)
      for (U u = R; u; u &= u - 1)
        put(first(u));
  }
  bool put(int r) {
    auto &w = rows[r];
    bool ok = true;
    left -= w.n;
    for (int j = 0; j < w.n; j++)
      used[w.l[j]] = 1;
    for (int j = 0; j < w.n; j++) {
      auto &c = cols[w.l[j]];
      for (int t = 0; t < c.n; t++) {
        int q = c.l[t];
        if (++ban[q] == 1) {
          auto &b = rows[q];
          for (int k = 0; k < b.n; k++) {
            int z = b.l[k];
            if (--free[z] == 0 && !used[z])
              ok = false;
          }
        }
      }
    }
    return ok;
  }
  void popout(int r) {
    auto &w = rows[r];
    left += w.n;
    for (int j = 0; j < w.n; j++) {
      int z = w.l[j];
      used[z] = 0;
      auto &c = cols[z];
      for (int t = 0; t < c.n; t++) {
        int q = c.l[t];
        if (--ban[q] == 0) {
          auto &b = rows[q];
          for (int k = 0; k < b.n; k++)
            free[b.l[k]]++;
        }
      }
    }
  }
  // A budget return of 2 is never interpreted as infeasibility.
  int dfs() {
    if (!left)
      return 1;
    if (++nodes > budget)
      return 2;
    int best = 30, at = -1;
    for (int i = 0; i < nc; i++)
      if (!used[i] && free[i] < best) {
        best = free[i];
        at = i;
        if (!best)
          return 0;
        if (best == 1)
          break;
      }
    if (at < 0)
      throw logic_error("uncovered column");
    auto &c = cols[at];
    for (int j = 0; j < c.n; j++) {
      int r = c.l[j];
      if (ban[r])
        continue;
      if (put(r)) {
        int u = dfs();
        if (u) {
          return u;
        }
      }
      popout(r);
    }
    return 0;
  }
  int run(const Family &A, U R, int limit) {
    build(A, R);
    budget = limit;
    nodes = 0;
    return dfs();
  }
};

struct Group {
  P b;
  U E;
  vector<Record> L;
};
// When R is the full stabilizer of 0, aggregate by b and E.
bool ls(Group *q[], P &h) {
  BB b;
  for (int i = 0; i < 4; i++)
    for (int j = 0; j < 4; j++)
      b[4 * i + j] = q[i]->b[j];
  if (!eval(b))
    return false;
  for (int j = 0; j < 4; j++) {
    h[j] = 0;
    for (int i = 0; i < 4; i++)
      if (!(q[i]->E & fix[j]))
        h[j] += 2;
  }
  return true;
}
bool wvalid(Group *q[], const P &h, U &possible) {
  possible = 0;
  int n = h[0] + h[1] + h[2] + h[3];
  for (int a = 0; a <= n; a++)
    for (int b = 0; a + b <= n; b++)
      for (int c = 0; a + b + c <= n; c++) {
        bool z = true;
        for (int i = 0; i < 4; i++)
          if (q[i]->b[1] * a + q[i]->b[2] * b + q[i]->b[3] * c != h[i]) {
            z = false;
            break;
          }
        if (z)
          possible |= (a ? fix[1] : 0) | (b ? fix[2] : 0) | (c ? fix[3] : 0);
      }
  return possible;
}
// The six unordered coordinate pairs give a second row-rank test.
int axis[6][4], action[24][6];
void initsets() {
  int a = 0;
  for (int i = 0; i < 4; i++)
    for (int j = i + 1; j < 4; j++) {
      axis[a][i]++;
      axis[a][j]++;
      a++;
    }
  for (int p = 0; p < 24; p++)
    for (int i = 0; i < 6; i++)
      for (int j = 0; j < 6; j++) {
        bool ok = 1;
        for (int a = 0; a < 4; a++)
          if (axis[i][a] != axis[j][G[p][a]])
            ok = false;
        if (ok)
          action[p][i] = j;
      }
}
int rankmod(int (&a)[6][6]) {
  int r = 0;
  for (int j = 0; j < 6; j++) {
    int s = r;
    while (s < 5 && !a[s][j])
      s++;
    if (s == 5)
      continue;
    if (s != r)
      for (int h = j; h < 6; h++)
        swap(a[r][h], a[s][h]);
    for (int i = r + 1; i < 5; i++)
      for (int h = j + 1; h < 6; h++)
        a[i][h] = (a[i][h] * a[r][j] - a[i][j] * a[r][h]) % 10007;
    r++;
    if (r == 5)
      break;
  }
  return r;
}
bool pairrank(Family f) {
  int m[6][6] = {}, t[6][6] = {};
  for (int j = 0; j < 4; j++)
    for (U b = f[j]; b; b &= b - 1) {
      int p = first(b);
      for (int u = 0; u < 6; u++) {
        int v = action[p][u];
        m[v][u]++;
        t[v][u] += axis[v][j];
      }
    }
  for (int a = 1; a <= 6; a++) {
    int x[6][6] = {};
    for (int i = 0; i < 5; i++)
      for (int j = 0; j < 6; j++)
        x[i][j] = m[i][j] - m[5][j] + a * (t[i][j] - t[5][j]);
    if (rankmod(x) >= 5)
      return false;
  }
  return true;
}
// Possible affine mirror planes x[a]-x[b]=t for t=-1,0,1.
struct Mir {
  U mirrors = 0;
  int thresh[18][3];
  void init(Family f) {
    int n = 0;
    for (int a = 0; a < 4; a++)
      for (int b = a + 1; b < 4; b++)
        for (int t = -1; t <= 1; t++) {
          thresh[n][0] = a;
          thresh[n][1] = b;
          thresh[n][2] = t;
          for (int j = 0; j < 4; j++)
            for (U p = f[j]; p; p &= p - 1) {
              int x = first(p);
              P y = G[x];
              swap(y[a], y[b]);
              int z = find(G, G + 24, y) - G;
              int k = t == 0  ? j
                      : t > 0 ? (j == y[a] ? y[b] : -1)
                              : (j == y[b] ? y[a] : -1);
              if (k >= 0 && ((f[k] >> z) & 1))
                mirrors |= 1u << n;
            }
          n++;
        }
  }
  bool apex(U R) {
    for (U m = mirrors; m; m &= m - 1) {
      int h = first(m), a = thresh[h][0], b = thresh[h][1], t = thresh[h][2];
      if ((R & fix[a]) && (R & fix[b]))
        return false;
      if (t > 0 && (R & fix[a]) && (R & ~fix[a]))
        return false;
      if (t < 0 && (R & fix[b]) && (R & ~fix[b]))
        return false;
      if (t == 0)
        for (int c = 0; c < 4; c++)
          if (c != a && c != b) {
            for (U h = R & fix[c]; h; h &= h - 1) {
              int p = first(h);
              P x = G[p];
              swap(x[G[iv[p]][a]], x[G[iv[p]][b]]);
              if (R & (1u << (find(G, G + 24, x) - G)))
                return false;
            }
          }
    }
    return true;
  }
};
// The first two shells. The chosen labels at a parent have four sets
// of outputs, indexed by the coordinate incremented in the target.
// At shell one we include optional labels with no output on this shell,
// since their outputs can still affect the next shell.
struct CapTwo {
  struct Mark {
    U a[4];
  };
  Mark out[24]{}, tails[4]{};
  U inv[24]{}, ban[24]{}, ordinary = 0, W[4];
  int nodes = 0, limit = 150;
  bool stopped = false;
  // Test the candidate parent(s) at a single site in shell 2.
  // No conflicts beyond the cap are required.
  bool finish(U left) {
    if (!left)
      return true;
    if (++nodes > limit)
      return stopped = true;
    U c = all;
    for (U x = left; x; x &= x - 1) {
      U z = inv[first(x)];
      if (!z)
        return false;
      if (pop(z) < pop(c))
        c = z;
    }
    for (; c; c &= c - 1) {
      U z = out[first(c)].a[0];
      if (!(z & ~left) && finish(left ^ z))
        return true;
    }
    return false;
  }
  bool step(int i) {
    if (i == 4)
      return true;
    U allowed = 0;
    for (int g = 0; g < 24; g++) {
      bool ok = !(out[g].a[0] & ~W[i]);
      for (int j = 1; j < i; j++)
        if (out[g].a[j] & tails[j].a[i])
          ok = false;
      if (ok)
        allowed |= 1u << g;
    }
    return child(i, W[i], allowed, Mark{});
  }
  bool child(int i, U left, U allowed, Mark m) {
    if (++nodes > limit)
      return stopped = true;
    U c = allowed;
    if (!left) {
      bool ok = finish(all ^ m.a[i]);
      for (int j = 1; j < i && ok; j++)
        ok = finish(all ^ m.a[j] ^ tails[j].a[i]);
      if (stopped)
        return true;
      if (ok) {
        tails[i] = m;
        if (step(i + 1))
          return true;
      }
      c &= ~ordinary;
    } else {
      for (U w = left; w; w &= w - 1) {
        U z = inv[first(w)] & allowed;
        if (!z)
          return false;
        if (pop(z) < pop(c))
          c = z;
      }
    }
    for (; c; c &= c - 1) {
      int g = first(c);
      Mark m2 = m;
      for (int j = 1; j < 4; j++)
        m2.a[j] |= out[g].a[j];
      if (!left)
        allowed &= ~(1u << g);
      if (child(i, left ^ out[g].a[0], allowed & ~ban[g], m2))
        return true;
    }
    return false;
  }
  bool solve(const Family &A, U R) {
    U b = 1;
    for (int i = 0; i < 4; i++) {
      for (U t = A[i]; t; t &= t - 1) {
        int p = first(t);
        for (U y = A[i]; y; y &= y - 1)
          b |= M[iv[p]][first(y)];
        for (int g = 0; g < 24; g++) {
          int h = mul[p][g];
          out[g].a[G[iv[h]][i]] |= 1u << h;
        }
      }
    }
    for (int g = 0; g < 24; g++) {
      for (U t = b; t; t &= t - 1)
        ban[g] |= M[first(t)][g];
      if (out[g].a[0])
        ordinary |= 1u << g;
      for (U y = out[g].a[0]; y; y &= y - 1)
        inv[first(y)] |= 1u << g;
    }
    for (int i = 0; i < 4; i++) {
      U x = all;
      for (U y = R; y; y &= y - 1)
        x ^= out[first(y)].a[i];
      W[i] = x;
    }
    if (W[0])
      throw logic_error("invalid apex");
    // Traverse the first-shell site with the most holes first.
    int site = 1;
    for (int j = 2; j < 4; ++j)
      if (pop(W[j]) > pop(W[site]))
        site = j;
    if (site != 1) {
      for (auto &label : out)
        swap(label.a[1], label.a[site]);
      swap(W[1], W[site]);
    }
    return step(1);
  }
};

// Enumerate a cap from the apex in order of increasing shell number.
struct Boards {
  struct Word {
    U out[4], con, inv;
  };
  struct Frame {
    U inc, must;
    int dest[4];
  };
  array<Word, 24> labels;
  U ordinary = 0;
  vector<Frame> points;
  int limit, nodes;
  Geometry geom;
  bool whole;
  explicit Boards(int r, bool w = false) : geom(r), whole(w) {
    points.resize(geom.nsite + 1);
    for (int u = 0; u < geom.nsite; u++)
      for (int j = 0; j < 4; j++)
        points[u].dest[j] = geom.out[u][j] < 0 ? geom.nsite : geom.out[u][j];
  }
  void label(Family f) {
    for (auto &w : labels)
      w = {};
    ordinary = 0;
    for (int g = 0; g < 24; g++) {
      auto &v = labels[g];
      for (int i = 0; i < 4; i++)
        for (U q = f[i]; q; q &= q - 1) {
          int h = mul[first(q)][g], r = G[iv[h]][i];
          v.out[r] |= 1u << h;
        }
      for (int i = 0; i <= g; i++)
        for (int j = 0; j < 4; j++)
          if (v.out[j] & labels[i].out[j]) {
            v.con |= 1u << i;
            labels[i].con |= 1u << g;
            break;
          }
      for (U q = v.out[0]; q; q &= q - 1)
        labels[first(q)].inv |= 1u << g;
      if (v.out[0])
        ordinary |= 1u << g;
    }
  }
  int recurse(int id, U undec, U need) {
    if (++nodes > limit)
      return 2;
    auto &f = points[id];
    if (!need) {
      // Labels with empty first output are optional. Try no more first.
      int z = proceed(id + 1);
      if (z)
        return z;
      undec &= ~ordinary;
      if (!undec || id >= geom.nsite || f.dest[1] == geom.nsite)
        return 0;
    }
    U best = undec;
    for (U t = need; t; t &= t - 1) {
      U c = labels[first(t)].inv & undec;
      if (!c)
        return 0;
      if (pop(c) < pop(best))
        best = c;
      if (pop(best) == 1)
        break;
    }
    for (; best; best &= best - 1) {
      int g = first(best);
      auto &v = labels[g];
      if (!need)
        undec &= ~(1u << g);
      for (int j = 1; j < 4; j++)
        points[f.dest[j]].inc ^= v.out[j];
      int z = recurse(id, undec & ~v.con, need ^ v.out[0]);
      if (z)
        return z;
      for (int j = 1; j < 4; j++)
        points[f.dest[j]].inc ^= v.out[j];
    }
    return 0;
  }
  int proceed(int id) {
    if (id == geom.nsite)
      return 1;
    auto &f = points[id];
    U need = all ^ f.inc;
    if (whole && !geom.D[id][0])
      return need ? 0 : proceed(id + 1);
    U ok = 0;
    for (U t = f.must; t; t &= t - 1) {
      int g = first(t);
      auto &v = labels[g];
      if (v.out[0] & f.inc)
        continue;
      if (f.dest[1] != geom.nsite && ((v.out[1] & points[f.dest[1]].inc) |
                                      (v.out[2] & points[f.dest[2]].inc) |
                                      (v.out[3] & points[f.dest[3]].inc)))
        continue;
      ok |= 1u << g;
    }
    return recurse(id, ok, need);
  }
  int solve(Family f, U R, int budget) {
    label(f);
    nodes = 0;
    limit = budget;
    for (auto &p : points)
      p.inc = 0;
    if (R) {
      for (U t = R; t; t &= t - 1) {
        auto &v = labels[first(t)];
        for (int j = 0; j < 4; j++)
          points[points[0].dest[j]].inc |= v.out[j];
      }
      if (points[0].inc != all)
        return 0;
      return proceed(1);
    }
    return proceed(0);
  }
  int run(Family f, U R, int budget) {
    for (auto &p : points)
      p.must = all;
    return solve(f, R, budget);
  }
};

// Tiny SAT solver, learning a resolvent at a conflict. One-based variables.
// A zero return is a contradiction, a budget stop is counted as a survivor.
struct Cnf {
  int n, depth = 0, head = 0, conflicts = 0;
  vector<vector<int>> clauses, occ;
  vector<int> trail, value, reason, level, active, seen;
  explicit Cnf(int n)
      : n(n), occ(2 * n + 2), value(n + 1), reason(n + 1), level(n + 1),
        active(n + 1), seen(n + 1) {}
  int literal(int x) const { return 2 * abs(x) + (x < 0); }
  int add(vector<int> c) {
    int id = clauses.size();
    for (int u : c) {
      if (!u || abs(u) > n)
        throw logic_error("variable range");
      occ[literal(u)].push_back(id);
    }
    clauses.push_back(std::move(c));
    return id;
  }
  void put(int lit, int r) {
    int v = abs(lit);
    if (value[v])
      throw logic_error("duplicate assignment");
    trail.push_back(lit);
    value[v] = lit < 0 ? -1 : 1;
    reason[v] = r;
    level[v] = depth;
  }
  int propagate() {
    while (head < int(trail.size())) {
      int x = trail[head++];
      for (int id : occ[literal(-x)]) {
        int a = 0;
        for (int t : clauses[id]) {
          int b = value[abs(t)];
          if (!b) {
            if (a) {
              a = 0;
              break;
            }
            a = t;
          } else if ((b > 0) == (t > 0)) {
            a = 0;
            break;
          }
        }
        // A second pass only when a is zero distinguishes satisfied,
        // undetermined and genuinely conflicting clauses.
        if (a)
          put(a, id);
        else {
          bool bad = true;
          for (int t : clauses[id]) {
            int b = value[abs(t)];
            if (!b || (b > 0) == (t > 0)) {
              bad = false;
              break;
            }
          }
          if (bad)
            return id;
        }
      }
    }
    return -1;
  }
  void back(int d) {
    while (!trail.empty() && level[abs(trail.back())] > d) {
      value[abs(trail.back())] = 0;
      trail.pop_back();
    }
    depth = d;
    head = trail.size();
  }
  void learn(int id) {
    // All literals in a conflict are false on the current trail.
    // Resolve the latest variable at this depth with its reason until
    // just one literal at this depth remains.
    vector<int> out;
    int pending = 0, skip = 0, pos = trail.size(), top = 0;
    for (;;) {
      if (id < 0)
        throw logic_error("missing reason");
      for (int x : clauses[id]) {
        int v = abs(x);
        if (v == skip || seen[v])
          continue;
        if (!value[v] || (value[v] > 0) == (x > 0))
          throw logic_error("invalid resolvent");
        if (level[v] == 0)
          continue;
        seen[v] = 1;
        active[v]++;
        if (level[v] == depth)
          pending++;
        else {
          out.push_back(x);
          top = max(top, level[v]);
        }
      }
      if (pending < 1)
        throw logic_error("conflict level");
      do {
        if (!pos)
          throw logic_error("missing assigned variable");
        skip = abs(trail[--pos]);
      } while (!seen[skip]);
      seen[skip] = 0;
      if (!--pending)
        break;
      id = reason[skip];
    }
    for (int x : out)
      seen[abs(x)] = 0;
    int lit = -trail[pos];
    out.push_back(lit);
    back(top);
    put(lit, add(std::move(out)));
  }
  int solve(int budget) {
    for (int i = 0; i < int(clauses.size()); i++) {
      if (clauses[i].empty())
        return 0;
      if (clauses[i].size() == 1) {
        int x = clauses[i][0];
        int b = value[abs(x)];
        if (!b)
          put(x, i);
        else if ((x > 0) != (b > 0))
          return 0;
      }
    }
    for (;;) {
      int id = propagate();
      if (id >= 0) {
        if (!depth)
          return 0;
        if (++conflicts > budget)
          return 2;
        learn(id);
        if (conflicts % 128 == 0)
          for (int &v : active)
            v /= 2;
        continue;
      }
      int x = 0;
      for (int i = 1; i <= n; i++)
        if (!value[i] && (!x || active[i] > active[x]))
          x = i;
      if (!x)
        return 1;
      depth++;
      put(-x, -1);
    }
  }
};
int satcheck(Family f, U mirrors, int n, int cap, int budget) {
  Geometry p(cap);
  bool full = (cap == n);
  int size = 0;
  for (auto y : p.D)
    size += (!full || y[0] > 0);
  int base = 24 * size;
  Cnf test(base + 18);
  vector<vector<int>> rows(p.nsite * 24);
  for (int k = 0; k < size; k++) {
    P b = p.D[k];
    b[0] += n - 1 - cap;
    for (int g = 0; g < 24; g++) {
      int v = 1 + 24 * k + g;
      for (int i = 0; i < 4; i++)
        for (U t = f[i]; t; t &= t - 1) {
          int h = mul[first(t)][g];
          int dest = p.out[k][G[iv[h]][i]];
          if (dest >= 0)
            rows[dest * 24 + h].push_back(v);
        }
      int m = 0;
      for (int a = 0; a < 4; a++)
        for (int c = a + 1; c < 4; c++)
          for (int t = -1; t <= 1; t++, m++) {
            if (!(mirrors >> m & 1u))
              continue;
            int i = G[iv[g]][a], j = G[iv[g]][c];
            int z = 8 * (b[i] - b[j] - t) + i - j;
            if (full || (z > 0 ? j != 0 : i != 0))
              test.add({-v, z > 0 ? base + m + 1 : -base - m - 1});
          }
    }
  }
  for (auto &row : rows) {
    test.add(row);
    for (int i = 0; i < int(row.size()); i++)
      for (int j = 0; j < i; j++)
        test.add({-row[i], -row[j]});
  }
  return test.solve(budget);
}

// Relaxed mirror inequalities. Only R=Stab(0) allows a fixed order.
struct Fast {
  Boards b;
  vector<array<array<U, 18>, 2>> masks;
  bool tied, large;
  int order;
  Fast(int r, int n, bool whole, bool tied, int order)
      : b(r, whole), tied(tied), large(!whole), order(order) {
    masks.resize(b.geom.nsite);
    for (int u = 0; u < b.geom.nsite; u++) {
      P y = b.geom.D[u];
      y[0] += n - r - 1;
      int id = 0;
      for (int a = 0; a < 4; a++)
        for (int c = a + 1; c < 4; c++)
          for (int t = -1; t <= 1; t++) {
            for (int g = 0; g < 24; g++) {
              int i = G[iv[g]][a], j = G[iv[g]][c];
              int z = 10 * (y[i] - y[j] - t) +
                      (tied ? (G[order][i] - G[order][j]) : 0);
              if (z >= 0 || (large && i == 0))
                masks[u][1][id] |= 1u << g;
              if (z <= 0 || (large && j == 0))
                masks[u][0][id] |= 1u << g;
            }
            id++;
          }
    }
  }
  int run(Family f, U R, U m, int budget) {
    for (auto &p : b.points)
      p.must = all;
    for (U c = m; c; c &= c - 1) {
      int t = first(c);
      bool neg = !(R & ~masks[0][0][t]), pos = !(R & ~masks[0][1][t]);
      if (!neg && !pos)
        return 0;
      if (neg && pos)
        continue;
      for (int u = 1; u < b.geom.nsite; u++)
        b.points[u].must &= masks[u][pos][t];
    }
    return b.solve(f, R, budget);
  }
};

// A whole board omits all parents on the outermost shell.
struct Whole {
  Geometry a;
  S solver;
  Whole(int n) : a(n), solver(&a) {

    a.nbase = 0;
    for (auto it : a.D)
      if (it[0] > 0)
        a.nbase++;
    solver.nr = 24 * a.nbase;
  }
  int run(Family f, U R) { return solver.run(f, R, 10000); }
};

struct Totals {
  long long apex = 0, rank = 0, edge = 0, second = 0;
};

struct Sweep {
  int m;
  Geometry near3{3}, near4{4};
  S cap3{&near3}, cap4{&near4};
  Totals sums;
  Fast large{5, 9, false, true, 0}, unknown{5, 9, false, false, 0};
  Whole whole3{3}, whole4{4};
  Geometry near5{5}, near7{7};
  S cap5{&near5}, cap7{&near7};
  long long cnt[20] = {};
  explicit Sweep(int m) : m(m) {}
  void trial(U R, const Family &A) {

    sums.rank++;
    CapTwo c;
    if (!c.solve(A, R))
      return;
    sums.edge += c.stopped;
    sums.second++;
    if (m == 10 && !pairrank(A))
      return;
    cnt[0]++;
    Mir mir;
    mir.init(A);
    if (!mir.apex(R))
      return;
    if (m == 10) {
      if (whole3.run(A, 0)) {
        cnt[1]++;
        if (whole4.run(A, R)) {
          cout << "small " << R;
          for (U v : A)
            cout << " " << v;
          cout << endl;
          cnt[2]++;
        }
      }
      Fast &u = R == 63 ? large : unknown;
      if (!u.run(A, R, mir.mirrors, 300))
        return;
      cnt[3]++;
      if (!cap5.run(A, R, 2000))
        return;
      cnt[4]++;
      if (!cap7.run(A, R, 50000))
        return;
    } else {
      if (!cap3.run(A, R, 2000))
        return;
      cnt[5]++;
      if (!cap4.run(A, R, 1000))
        return;
    }
    cnt[6]++;
    if (m == 10) {
      if (!satcheck(A, mir.mirrors, 9, 8, 10000))
        return;
    } else {
      if (!satcheck(A, mir.mirrors, 6, 6, 10000) &&
          !satcheck(A, mir.mirrors, 13, 8, 10000))
        return;
    }
    cnt[7]++;
    cerr << R;
    for (U v : A)
      cerr << " " << v;
    cerr << " UNRESOLVED\n";
  }
  // Record the input multiplicities B_l and the apex outputs E_l.
  static Group groupOf(const Record &t, int i, U R) {
    P b{};
    U E = 0;
    for (U z = t.row; z; z &= z - 1) {
      int p = first(z);
      b[G[iv[p]][i]]++;
      for (U r = R; r; r &= r - 1)
        E |= M[p][first(r)];
    }
    return {b, E, {}};
  }
  void block(Group *q[], U R) {
    // The leading coefficient of each three-row minor must vanish.
    BB b;
    for (int i = 0; i < 4; i++)
      for (int j = 0; j < 4; j++)
        b[4 * i + j] = q[i]->b[j];
    Rank rank;
    if (!rank.init(b))
      return;
    if (R != 63 || m != 14) {
      for (const auto &t : q[0]->L)
        for (const auto &u : q[1]->L) {
          B b1 = plus2(t.a, u.a);
          for (const auto &v : q[2]->L) {
            B b2 = plus2(b1, v.a);
            for (const auto &w : q[3]->L) {
              if (rank.pass(plus2(b2, w.a)))
                trial(R, {t.row, u.row, v.row, w.row});
            }
          }
        }
      return;
    }
    // For m=14 and R=Stab(0), two ordered pairs (k,l) are missing.
    // A seed with gamma(0)=0 has four distinct first outputs; it cannot fit.
    P h;
    U possible;
    if (!ls(q, h) || !wvalid(q, h, possible))
      return;
    U W = 0;
    for (int i = 0; i < 24; i++)
      if (!(q[G[i][1]]->E & (1u << i)))
        W |= 1u << i;
    // Enumerate the nonempty first-child cover sets contributing to W.
    // Their total number of labels is at most four.
    vector<U> options;
    auto generate = [&](auto &&self, U left, U used, P remaining) -> void {
      bool done = true;
      for (int x : remaining)
        if (x)
          done = false;
      if (done) {
        U y = 0;
        for (U z = used; z; z &= z - 1)
          y |= M[first(z)][1];
        if (y >= used)
          options.push_back(used);
        return;
      }
      for (U t = left; t; t &= t - 1) {
        int g = first(t), d = G[g][0];
        P r = remaining;
        bool good = true;
        for (int i = 0; i < 4; i++) {
          r[i] -= q[i]->b[d];
          if (r[i] < 0)
            good = false;
        }
        if (good)
          self(self, t & (t - 1), used | (1u << g), r);
      }
    };
    generate(generate, possible, 0, h);
    if (options.empty())
      return;
    vector<array<vector<Record>, 4>> packs;
    vector<U> masks;
    for (U subset : options) {
      array<vector<Record>, 4> lists;
      int a = 0;
      for (int i = 0; i < 4; i++) {
        for (const auto &r : q[i]->L) {
          U claimed = 0;
          bool good = true;
          for (U v = subset; v && good; v &= v - 1) {
            int g = first(v), d = G[g][0];
            for (U t = r.row; t; t &= t - 1) {
              int p = first(t);
              U x = M[p][g];
              if ((x & claimed) || (G[p][d] == i && !(x & W))) {
                good = false;
                break;
              }
              claimed |= x;
            }
            P swap0 = G[0];
            swap(swap0[0], swap0[d]);
            int z = find(G, G + 24, swap0) - G;
            for (U t = r.row; t && good; t &= t - 1)
              if (M[first(t)][z] & r.row)
                good = false;
          }
          if (good)
            lists[i].push_back(r);
        }
        if (lists[i].empty())
          break;
        a++;
      }
      if (a == 4) {
        masks.push_back(subset);
        packs.push_back(std::move(lists));
      }
    }
    if (!packs.size())
      return;
    // Each set of labels must keep its dominant coordinate and coordinate
    // 0 on the same side of every relative mirror. Check cross-row ones.
    for (int ix = 0; ix < int(packs.size()); ix++) {
      auto &L = packs[ix];
      U support = 0;
      for (int j = 1; j <= 3; j++)
        if (masks[ix] & fix[j])
          support |= 1u << j;
      auto ok = [&](const Record &a, int i, const Record &b, int j) {
        for (U v = support; v; v &= v - 1) {
          int d = first(v);
          for (U q = a.row; q; q &= q - 1) {
            int p = first(q);
            if ((G[p][0] == i && G[p][d] == j) ||
                (G[p][0] == j && G[p][d] == i)) {
              P y = G[p];
              swap(y[0], y[d]);
              if ((b.row >> (find(G, G + 24, y) - G)) & 1u)
                return false;
            }
          }
        }
        return true;
      };
      for (auto &i : L[0])
        for (auto &j : L[1]) {
          if (!ok(i, 0, j, 1))
            continue;
          B a = plus2(i.a, j.a);
          for (auto &k : L[2]) {
            if (!ok(i, 0, k, 2) || !ok(j, 1, k, 2))
              continue;
            B b = plus2(a, k.a);
            for (auto &l : L[3]) {
              if (!rank.pass(plus2(b, l.a)))
                continue;
              if (!ok(i, 0, l, 3) || !ok(j, 1, l, 3) || !ok(k, 2, l, 3))
                continue;
              trial(R, {i.row, j.row, k.row, l.row});
            }
          }
        }
    }
  }
  static U transform(U row, int out, int in) {
    U t = 0;
    for (U a = row; a; a &= a - 1)
      t |= M[out][mul[first(a)][iv[in]]];
    return t;
  }
  void scan(Apex &a, P counts) {
    // Keep one minimal first row under output relabelings fixing 0
    // and preserving row sizes, and input relabelings preserving R up to t.
    vector<pair<int, int>> stabilizer;
    for (int h = 0; h < 24; h++) {
      bool present = false;
      for (int t = 0; t < 6; t++)
        if (transform(a.R, h, t) == a.R)
          present = true;
      if (!present)
        continue;
      for (int w = 0; w < 6; w++) {
        bool same = true;
        for (int j = 0; j < 4; j++)
          if (counts[G[w][j]] != counts[j])
            same = false;
        if (same)
          stabilizer.emplace_back(w, h);
      }
    }
    vector<Group> L[4];
    long long n = 1;
    for (int i = 0; i < 4; i++) {
      map<pair<P, U>, int> ix;
      int size = 0;
      for (U u : a.L[counts[i]]) {
        Record t = makeRec(u, i);
        if (i == 0) {
          bool replace = false;
          for (auto [w, h] : stabilizer)
            if (transform(t.row, w, h) < t.row) {
              replace = true;
              break;
            }
          if (replace)
            continue;
        }
        auto g = groupOf(t, i, a.R);
        auto key = make_pair(g.b, (a.R == 63 && m == 14) ? g.E : 0u);
        if (!ix.count(key)) {
          ix[key] = int(L[i].size());
          L[i].push_back(g);
        }
        L[i][ix[key]].L.push_back(t);
        size++;
      }
      n *= size;
    }
    sums.apex += n;
    for (auto &x : L[0])
      for (auto &y : L[1])
        for (auto &z : L[2])
          for (auto &w : L[3]) {
            Group *q[4] = {&x, &y, &z, &w};
            block(q, a.R);
          }
  }
  bool run(int lo, int hi) {
    int unresolved = 0;
    for (int r = lo; r <= hi; r++) {
      sums = {};
      fill(cnt, cnt + 20, 0);
      int kept = 0, total = 0;
      // Gosper's successor enumerates r-1 of the 23 nonidentity labels.
      for (U t = (1u << (r - 1)) - 1; t < 1u << 23;) {
        U R = 1u | (t << 1);
        U z = t & (-t), y = t + z;
        t = (((t ^ y) >> 2) / z) | y;
        if (!canonical(R))
          continue;
        total++;
        Apex a;
        a.solve(R, m);
        bool live = false;
        for (int i = 1; i <= a.maxr; i++)
          for (int j = i; j <= a.maxr; j++)
            for (int k = j; k <= a.maxr; k++) {
              int l = m - i - j - k;
              if (l < k || l > a.maxr)
                continue;
              if (a.L[i].empty() || a.L[j].empty() || a.L[k].empty() ||
                  a.L[l].empty())
                continue;
              live = true;
              scan(a, {i, j, k, l});
            }
        if (live)
          kept++;
      }
      cout << "m=" << m << " r=" << r << " sets=" << total << " live=" << kept
           << " trial=" << sums.apex << " rank=" << sums.rank
           << " cap2=" << sums.second << " cap2_stopped=" << sums.edge;
      if (m == 10) {
        cout << " pairs=" << cnt[0] << " full3=" << cnt[1]
             << " full4=" << cnt[2] << " guarded=" << cnt[3]
             << " cap5=" << cnt[4] << " cap7=" << cnt[6];
      } else
        cout << " cap3=" << cnt[5] << " cap4=" << cnt[6];
      cout << " unresolved=" << cnt[7] << endl;
      if (cnt[7] || cnt[2])
        unresolved++;
    }
    return !unresolved;
  }
};

int main(int argc, char **argv) {
  ios::sync_with_stdio(false);
  init();
  initsets();
  for (int d = 2; d * d <= 10007; d++)
    if (!(10007 % d))
      throw logic_error("modulus");
  int selected = argc > 1 ? atoi(argv[1]) : 0;
  if (argc > 2 || (argc > 1 && selected != 10 && selected != 14))
    return 2;
  for (int m : {10, 14})
    if (!selected || selected == m) {
      Sweep sweep(m);
      if (!sweep.run(m == 10 ? 3 : 2, m == 10 ? 8 : 6))
        return 1;
      cout << "PASS m=" << m << endl;
    }
}
