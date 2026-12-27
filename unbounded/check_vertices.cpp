// Exact integer checks for the vertex-translation model. See vertices.md.
// S4 labels use lexicographic order and G[p][j] is the image of j.
// A 24-bit word denotes a set of labels. No SAT package is used.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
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
inline bool test(const B &a) {
  return det(a[0], a[1], a[2], a[3], a[4], a[5], a[6], a[7], a[8]) == 0;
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
bool ranktest(const Family &a) {
  BB m{}, t{};
  for (int i = 0; i < 4; i++)
    for (U z = a[i]; z; z &= z - 1) {
      int p = first(z);
      for (int j = 0; j < 4; j++) {
        int r = G[p][j];
        m[r * 4 + j]++;
        if (i == r)
          t[r * 4 + j]++;
      }
    }
  for (int z = 0; z < 3; z++) {
    for (int i = 0; i < 16; i++)
      m[i] += t[i];
    if (!eval(m))
      return false;
  }
  return true;
}
// Given R, each of the three children next to the apex must be filled
// by one further parent. Test their residual labels separately.
struct Edge {
  U cover[24], inv[24], ban[24];
  bool rec(U W, U und) {
    if (!W)
      return true;
    U best = all;
    int m = 25;
    for (U w = W; w; w &= w - 1) {
      int p = first(w);
      U c = inv[p] & und;
      int n = pop(c);
      if (!n)
        return false;
      if (n < m) {
        m = n;
        best = c;
        if (m == 1)
          break;
      }
    }
    while (best) {
      int p = first(best);
      if (rec(W ^ cover[p], und & ~ban[p]))
        return true;
      best &= best - 1;
    }
    return false;
  }
  bool setup(const Family &A, U R) {
    U W[4] = {all, all, all, all}, x[24][4] = {};
    for (int j = 0; j < 4; j++)
      for (U z = A[j]; z; z &= z - 1) {
        int p = first(z);
        for (int g = 0; g < 24; g++) {
          int h = mul[p][g], i = G[iv[h]][j];
          U b = 1u << h;
          x[g][i] |= b;
          if ((R >> g) & 1u)
            W[i] ^= b;
        }
      }
    if (W[0])
      return false;
    for (int g = 0; g < 24; g++) {
      cover[g] = x[g][0];
      inv[g] = 0;
      ban[g] = 1u << g;
    }
    for (int g = 0; g < 24; g++) {
      for (U z = cover[g]; z; z &= z - 1)
        inv[first(z)] |= 1u << g;
      for (int j = 0; j < g; j++)
        if ((x[g][0] & x[j][0]) | (x[g][1] & x[j][1]) | (x[g][2] & x[j][2]) |
            (x[g][3] & x[j][3])) {
          ban[g] |= 1u << j;
          ban[j] |= 1u << g;
        }
    }
    for (int i = 1; i < 4; i++) {
      U c = 0;
      for (int g = 0; g < 24; g++)
        if (!(cover[g] & ~W[i]))
          c |= 1u << g;
      if (!rec(W[i], c))
        return false;
    }
    return true;
  }
};
constexpr int Z = 8;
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
// Exact cover on all cap targets. Cap rows contain at most 13 incidences.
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
    assert(at >= 0);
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
struct Totals {
  long long apex = 0, rank = 0, edge = 0, second = 0, third = 0, fourth = 0;
};
struct Sweep {
  int m;
  Geometry near2{2}, near3{3}, near4{4};
  S cap2{&near2}, cap3{&near3}, cap4{&near4};
  Totals sums;
  explicit Sweep(int m) : m(m) {}
  void trial(U R, const Family &A) {
    if (!ranktest(A))
      return;
    sums.rank++;
    Edge g;
    if (!g.setup(A, R))
      return;
    sums.edge++;
    if (!cap2.run(A, R, 150))
      return;
    sums.second++;
    if (!cap3.run(A, R, 2000))
      return;
    sums.third++;
    int t = cap4.run(A, R, 100000);
    if (t) {
      sums.fourth++;
      cerr << "UNRESOLVED code=" << t << " R=" << R;
      for (U r : A)
        cerr << ' ' << r;
      cerr << endl;
    }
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
    // The leading coefficient of every determinant must vanish.
    BB b;
    for (int i = 0; i < 4; i++)
      for (int j = 0; j < 4; j++)
        b[4 * i + j] = q[i]->b[j];
    if (!eval(b))
      return;
    if (R != 63 || m != 13) {
      for (const auto &t : q[0]->L)
        for (const auto &u : q[1]->L) {
          B b1 = plus2(t.a, u.a);
          for (const auto &v : q[2]->L) {
            B b2 = plus2(b1, v.a);
            for (const auto &w : q[3]->L) {
              if (test(plus2(b2, w.a)))
                trial(R, {t.row, u.row, v.row, w.row});
            }
          }
        }
      return;
    }
    // For m=13 and R=Stab(0), three ordered pairs (k,l) are missing.
    // A seed with gamma(0)=0 has four distinct first outputs; it cannot fit.
    P h;
    U possible;
    if (!ls(q, h) || !wvalid(q, h, possible))
      return;
    U W = 0;
    for (int i = 0; i < 24; i++)
      if (!(q[G[i][1]]->E & (1u << i)))
        W |= 1u << i;
    struct Restricted {
      Record r;
      U ok;
    };
    vector<Restricted> L[4];
    for (int i = 0; i < 4; i++)
      for (auto &r : q[i]->L) {
        U ok = possible;
        for (U v = possible; v; v &= v - 1) {
          int g = first(v);
          for (U a = r.row; a; a &= a - 1) {
            int p = first(a);
            if (G[mul[p][g]][0] == i && !(W & M[p][g])) {
              ok ^= 1u << g;
              break;
            }
          }
        }
        if (ok)
          L[i].push_back({r, ok});
      }
    for (auto &i : L[0])
      for (auto &j : L[1]) {
        U ij = i.ok & j.ok;
        if (!ij)
          continue;
        B b1 = plus2(i.r.a, j.r.a);
        for (auto &k : L[2]) {
          U ijk = ij & k.ok;
          if (!ijk)
            continue;
          B b2 = plus2(b1, k.r.a);
          for (auto &l : L[3]) {
            if (!(ijk & l.ok))
              continue;
            if (test(plus2(b2, l.r.a)))
              trial(R, {i.r.row, j.r.row, k.r.row, l.r.row});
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
        auto key = make_pair(g.b, (a.R == 63 && m == 13) ? g.E : 0u);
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
           << " edge=" << sums.edge << " cap2=" << sums.second
           << " cap3=" << sums.third << " cap4=" << sums.fourth << endl;
      if (sums.fourth)
        unresolved++;
    }
    return !unresolved;
  }
};
int main(int argc, char **argv) {
  init();
  if (argc != 2) {
    cerr << "usage: check_vertices 11|13\n";
    return 2;
  }
  string arg = argv[1];
  int m = arg == "11" ? 11 : arg == "13" ? 13 : 0;
  if (!m) {
    cerr << "Choose 11 or 13.\n";
    return 2;
  }
  Sweep s(m);
  return s.run(m == 11 ? 3 : 2, 96 / m) ? 0 : 1;
}
