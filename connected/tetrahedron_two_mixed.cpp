// Finite tests in T10-T14-two.md. Standalone C++17, only integer arithmetic.
#include <algorithm>
#include <array>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <vector>
using namespace std;
// G is lexicographic S4, M[p][q]=p after q. A set uses one bit per element.
using I = long long;
using B = unsigned;
using V = array<int, 4>;
V G[24];
int M[24][24], inv[24], sw[6];
constexpr B bit(int i) { return 1u << i; }
constexpr B all = bit(24) - 1;
int first(B v) { return __builtin_ctz(v); }
int pop(B w) { return __builtin_popcount(w); }
#define each(g, s)                                                             \
  for (B m##g = (s), g = m##g ? first(m##g) : 0; m##g;                         \
       m##g &= m##g - 1, g = m##g ? first(m##g) : 0)
int sl[6], sr[6];
void init() {
  V p = {0, 1, 2, 3};
  int z = 0;
  do {
    G[z++] = p;
  } while (next_permutation(p.begin(), p.end()));
  for (int i = 0; i < 24; i++)
    for (int j = 0; j < 24; j++) {
      for (int k = 0; k < 4; k++)
        p[k] = G[i][G[j][k]];
      int q = M[i][j] = find(G, G + 24, p) - G;
      if (!q)
        inv[i] = j;
    }
  int k = 0;
  for (int i = 0; i < 4; i++)
    for (int j = i + 1; j < 4; j++) {
      p = G[0];
      swap(p[i], p[j]);
      sw[k] = find(G, G + 24, p) - G;
      sl[k] = i;
      sr[k++] = j;
    }
}
B right(B v, int g) {
  B z = 0;
  each(i, v) z |= bit(M[i][g]);
  return z;
}
B left(B v, int g) {
  B z = 0;
  each(i, v) z |= bit(M[g][i]);
  return z;
}
B mir(B e) {
  B z = 0;
  for (int i = 0; i < 6; i++)
    if (e & right(e, sw[i]))
      z |= bit(i);
  return z;
}
bool canonical(B e) {
  each(i, e) if (left(e, inv[i]) < e) return false;
  return true;
}
set<B> allE;
int h, m;
// Build E one block (image of 0) at a time. Use transposition t for h=8,12.
void append(int t, int d, B e) {
  if (d == 4) {
    if ((e & 1) && canonical(e))
      allE.insert(e);
    return;
  }
  if (h == 4)
    for (int i = 0; i < 6; i++)
      append(t, d + 1, e | bit(6 * d + i));
  else {
    int a[3], b[3], n = 0;
    for (int i = 6 * d; i < 6 * d + 6; i++) {
      int j = M[i][t];
      if (i < j) {
        a[n] = i;
        b[n++] = j;
      }
    }
    if (n != 3)
      throw logic_error("pair");
    if (h == 8)
      for (int k = 0; k < 3; k++)
        append(t, d + 1, e | bit(a[k]) | bit(b[k]));
    else
      for (int f = 0; f < 8; f++) {
        B z = e;
        for (int k = 0; k < 3; k++)
          z |= bit((f >> k & 1) ? a[k] : b[k]);
        append(t, d + 1, z);
      }
  }
}
vector<B> apex(B e) {
  vector<B> choices;
  B mask = mir(e);
  for (B q = 1; q < 64; q++) {
    if (pop(q) * h != 24)
      continue;
    B occupied = 0;
    each(i, q) occupied |= right(e, i);
    if (occupied != all)
      continue;
    bool ok = true;
    each(k, mask) {
      bool pos = false, neg = false;
      each(g, q) {
        int i = G[inv[g]][sl[k]], j = G[inv[g]][sr[k]];
        if (!i || (j && i > j))
          pos = 1;
        else
          neg = 1;
      }
      if (pos && neg)
        ok = false;
    }
    if (ok)
      choices.push_back(q);
  }
  return choices;
}
// Transpose the coordinate-count matrix after subtracting its final row.
struct Matrix {
  int a[4][3] = {};
  Matrix(B x) {
    each(g, x) for (int i = 0; i < 4; i++) {
      int j = G[g][i];
      if (j < 3)
        a[i][j]++;
      else
        for (int u = 0; u < 3; u++)
          a[i][u]--;
    }
  }
};
bool rank4(const Matrix &e, const Matrix &f, V z) {
  int x[4][3];
  for (int i = 0; i < 4; i++)
    for (int j = 0; j < 3; j++)
      x[i][j] = e.a[i][j] * (i ? 1 : z[0]) + f.a[i][j] * (i ? z[i] : 1);
  for (int p = 0; p < 4; p++) {
    auto a = x[(p + 1) % 4], b = x[(p + 2) % 4], c = x[(p + 3) % 4];
    if (I(a[0]) * (b[1] * c[2] - b[2] * c[1]) +
        I(a[1]) * (b[2] * c[0] - b[0] * c[2]) +
        I(a[2]) * (b[0] * c[1] - b[1] * c[0]))
      return false;
  }
  return true;
}
// ABC; AB; AC; BC; B; C. A vector of values for exponents.
V W[6] = {{0, 1, 2, 3}, {0, 0, 1, 2}, {0, 1, 1, 2},
          {0, 1, 2, 2}, {0, 0, 1, 1}, {0, 1, 1, 1}};
B ranks(const Matrix &e, const Matrix &f) {
  if (!rank4(e, f, {1, 1, 1, 1}))
    return 0;
  B z = 0;
  for (int i = 0; i < 6; i++) {
    V w = W[i];
    w[0] = w[1] + w[2] + w[3];
    for (int &j : w)
      j = 1 << j;
    if (rank4(e, f, w))
      z |= bit(i);
  }
  return z;
}
// Tables for right translates of a set of motions.
struct Direct {
  B val[24], by[24] = {};
  B mirrors;
  explicit Direct(B e) : mirrors(mir(e)) {
    for (int g = 0; g < 24; g++) {
      val[g] = right(e, g);
      each(p, val[g]) by[p] |= bit(g);
    }
  }
};
// One exact cover at the shifted site of each apex seed.
struct Try {
  const Direct &E, &F;
  B allowedE, allowedF;
  bool fill(B avail) {
    if (!avail)
      return true;
    int p = first(avail);
    each(q, E.by[p] & allowedE) if (!(E.val[q] & ~avail) &&
                                    fill(avail ^ E.val[q])) return true;
    each(q, F.by[p] & allowedF) if (!(F.val[q] & ~avail) &&
                                    fill(avail ^ F.val[q])) return true;
    return false;
  }
  bool run(B X, int tag) {
    V w = W[tag];
    w[0] = 99;

    B yes = 0, no = 0;
    each(g, X) {
      each(k, F.mirrors) {
        int i = sl[k], j = sr[k];
        int a = w[i] - w[j];
        if (!a)
          a = G[inv[g]][i] - G[inv[g]][j];
        if (a > 0)
          yes |= bit(k);
        else
          no |= bit(k);
      }
    }
    if (yes & no)
      return false;
    each(g, X) {
      allowedE = 63;
      allowedF = 0;
      B avail = all;
      for (int q = 0; q < 24; q++) {
        bool ok = true;
        V c;
        for (int i = 0; i < 4; i++) {
          c[i] = w[G[inv[q]][i]];
          if (i && c[i] < w[i])
            ok = false;
        }
        if (!ok)
          continue;
        each(k, F.mirrors) {
          int i = sl[k], j = sr[k], t = M[q][g];
          int d = c[i] - c[j];
          if (!d)
            d = G[inv[t]][i] - G[inv[t]][j];
          if ((d > 0) != bool(yes & bit(k)))
            ok = false;
        }
        if (q < 6) {
          if (X & bit(M[q][g])) {
            if (!ok || (F.val[q] & ~avail))
              return false;
            avail ^= F.val[q];
          }
        } else if (ok)
          allowedF |= bit(q);
      }
      if (!fill(avail))
        return false;
    }
    return true;
  }
};
using Params = array<int, 3>;
using Reg = vector<Params>;
const Params VA{0, 0, 1}, VB{0, 1, 2}, VC{1, 1, 3};
const Reg Region[6] = {{VA, VB, VC}, {VA, VB}, {VA, VC}, {VB, VC}, {VB}, {VC}};
using Point = array<int, 12>;
Point move(Point p, const Point &d, int s) {
  for (int i = 0; i < 12; i++)
    p[i] += s * d[i];
  return p;
}
struct Arc {
  int a, b, q;
  B pos = 0, neg = 0;
};
// A site is labeled by 24 permutations. Arc(a,b,q) contributes Eq at a
// and Fq at b. A negative site index means an unmarked endpoint.
struct Patch {
  Reg reg;
  vector<Point> pts;
  map<Point, int> id;
  Point d[24]{};
  vector<Arc> arcs;
  V v(int j) const {
    auto [a, b, n] = reg[j];
    return {-n, a, b, n - a - b};
  }
  void insert(Point p, int cap) {
    for (int j = 0; j < int(reg.size()); j++) {
      int total = 0;
      for (int i = 1; i < 4; i++) {
        int t = p[4 * j + i];
        if (t < 0)
          return;
        total += t;
      }
      if (total > reg[j][2] * cap)
        return;
    }
    if (id.emplace(p, int(pts.size())).second)
      pts.push_back(p);
  }
  bool allowed(Point p, int q) {
    for (int i = 1; i < 4; i++) {
      bool neg = false, pos = false;
      for (int j = 0; j < int(reg.size()); j++) {
        int t = p[4 * j + i] - (G[q][i] ? 0 : reg[j][2]);
        neg |= t < 0;
        pos |= t > 0;
      }
      if (neg && !pos)
        return false;
    }
    return true;
  }
  // Determine the strict signs forced for all N>2.
  void polygon(Point p, int q, Arc &edge) {
    for (int k = 0; k < 12; k++) {
      int i = sl[k % 6], j = sr[k % 6], r = G[inv[q]][i], s = G[inv[q]][j];
      int slope = (r == 0) - (s == 0);
      int minval = 100000, maxval = -100000;
      for (int z = 0; z < int(reg.size()); z++) {
        int N0 = 2 * reg[z][2];
        int x0 = N0 - p[4 * z + 1] - p[4 * z + 2] - p[4 * z + 3];
        int val = (r ? p[4 * z + r] : x0) - (s ? p[4 * z + s] : x0);
        if (k >= 6)
          val += v(z)[i] - v(z)[j];
        minval = min(minval, val);
        maxval = max(maxval, val);
      }
      bool pos =
          minval >= 0 && (maxval > 0 || r > s || slope > 0) && slope >= 0;
      bool neg =
          maxval <= 0 && (minval < 0 || s > r || slope < 0) && slope <= 0;
      if (pos && neg)
        throw logic_error("sign");
      if (pos)
        edge.pos |= bit(k);
      if (neg)
        edge.neg |= bit(k);
    }
  }
  Patch(Reg rg, int radius, int cap = 2) : reg(rg) {
    for (int q = 0; q < 24; q++)
      for (int z = 0; z < int(reg.size()); z++)
        for (int i = 1; i < 4; i++)
          d[q][4 * z + i] = v(z)[G[q][i]];
    insert({}, cap);
    for (int i = 1; i < 4; i++)
      for (int a = 1; a < 4; a++)
        for (int b = 0; b < a; b++) {
          Point p{};
          for (int z = 0; z < int(reg.size()); z++)
            p[4 * z + i] = v(z)[a] - (b ? v(z)[b] : 0);
          insert(p, cap);
        }
    int k = 0;
    for (int t = 0; t < radius; t++) {
      int stop = pts.size();
      for (; k < stop; k++)
        for (int s : {-1, 1})
          for (int q = 0; q < 24; q++)
            insert(move(pts[k], d[q], s), cap);
    }
    for (int a = 0; a < int(pts.size()); a++)
      for (int q = 0; q < 24; q++) {
        Point p = pts[a];
        if (allowed(p, q)) {
          Point y = move(p, d[q], 1);
          Arc arc{a, id.count(y) ? id.at(y) : -1, q};
          polygon(p, q, arc);
          arcs.push_back(arc);
        }
        Point y = move(p, d[q], -1);
        if (!id.count(y) && allowed(y, q)) {
          Arc arc{-1, a, q};
          polygon(y, q, arc);
          arcs.push_back(arc);
        }
      }
  }
  // At B,C use integer points plus a fraction vector ordered 1<2<3<0.
  Patch(Params w, int n, int depth, bool full) : reg{w} {
    V shift = v(0);
    for (int q = 0; q < 24; q++)
      for (int i = 0; i < 4; i++)
        d[q][i] = shift[G[q][i]];
    for (int s = 0; s <= depth; s++)
      for (int i = 0; i <= s; i++)
        for (int j = 0; j <= s - i; j++) {
          Point p{n - s, i, j, s - i - j};
          id.emplace(p, int(pts.size()));
          pts.push_back(p);
        }

    for (int a = 0; a < int(pts.size()); a++)
      for (int q = 0; q < 24; q++) {
        Point p = pts[a], y = move(p, d[q], 1), z = move(p, d[q], -1);
        auto ok = [&](Point t) {
          return *min_element(t.begin(), t.begin() + 4) >= 0;
        };
        if (ok(y)) {
          Arc arc{a, id.count(y) ? id.at(y) : -1, q};
          for (int k = 0; k < 12; k++) {
            int r = G[inv[q]][sl[k % 6]], s = G[inv[q]][sr[k % 6]];
            Point a = k >= 6 ? y : p;
            int delta = 4 * (a[r] - a[s]) + (r ? r : 4) - (s ? s : 4);
            if (delta > 0 && (full || s))
              arc.pos |= bit(k);
            if (delta < 0 && (full || r))
              arc.neg |= bit(k);
          }
          arcs.push_back(arc);
        }
        if (!id.count(z) && ok(z)) {
          Arc arc{-1, a, q};
          for (int k = 0; k < 12; k++) {
            int r = G[inv[q]][sl[k % 6]], s = G[inv[q]][sr[k % 6]];
            Point x = k >= 6 ? p : z;
            int delta = 4 * (x[r] - x[s]) + (r ? r : 4) - (s ? s : 4);
            if (delta > 0 && (full || s))
              arc.pos |= bit(k);
            if (delta < 0 && (full || r))
              arc.neg |= bit(k);
          }
          arcs.push_back(arc);
        }
      }
  }
  // AC, k=14, h=8. The size bound N>=4d and fixed mirrors guarantee
  // all retained marks lie in T_N. X,Y are scaled by d/4,e/4.
  Patch() {
    auto valid = [](const Point &p) {
      for (int i = 0; i < 4; i++) {
        int x = p[i] + 4, y = x + p[i + 4];
        if (x < 0 || y < 0 || (!x && !y))
          return false;
      }
      return true;
    };
    auto negative = [](const Point &p, int i, int j, int t) {
      int x = p[i] - p[j], y = x + p[i + 4] - p[j + 4] + t;
      return x <= 0 && y <= 0 && (x < 0 || y < 0 || i < j);
    };
    auto possible = [&](const Point &p, int q) {
      auto [i, j, k, l] = G[inv[q]];
      return !negative(p, i, j, 0) && !negative(p, l, k, 0);
    };
    for (int q = 0; q < 24; q++)
      for (int i = 0; i < 4; i++) {
        d[q][i] = 1 - 4 * (G[q][i] == 0);
        d[q][i + 4] = -1 + 4 * (G[q][i] == 3);
      }
    pts.push_back({});
    id[{}] = 0;
    int k = 0;
    for (int t = 0; t < 4; t++) {
      int last = pts.size();
      for (; k < last; k++)
        for (int q = 0; q < 24; q++)
          for (int s : {-1, 1}) {
            if (s > 0 && !possible(pts[k], q))
              continue;
            if (s < 0 && negative(pts[k], G[inv[q]][3], G[inv[q]][2], -4))
              continue;
            Point p = move(pts[k], d[q], s);
            if (valid(p) && id.emplace(p, int(pts.size())).second)
              pts.push_back(p);
          }
    }
    for (int a = 0; a < int(pts.size()); a++)
      for (int q = 0; q < 24; q++) {
        Point p = pts[a], y = move(p, d[q], 1), z = move(p, d[q], -1);
        if (possible(p, q))
          arcs.push_back({a, id.count(y) ? id.at(y) : -1, q});
        if (!id.count(z) && possible(z, q))
          arcs.push_back({-1, a, q});
      }
  }
};
// Fast bounded exact cover. A budget stop returns -1 and is retained.
struct Local {
  struct Entry {
    int n;
    int dst[14];
  };
  vector<Entry> candidates;
  struct Column {
    int n;
    int src[14];
  };
  vector<Column> incidence;
  vector<int> dcnt;
  vector<int> trail;
  vector<int> denied, used;
  int budget, freecount;
  Local(const Patch &P)
      : candidates(P.arcs.size()), incidence(P.pts.size() * 24),
        dcnt(incidence.size()), denied(candidates.size()),
        used(incidence.size()) {}
  bool take(int i) {
    Entry &u = candidates[i];
    if (denied[i])
      throw logic_error("denied");
    for (int j = 0; j < u.n; j++) {
      int c = u.dst[j];
      if (used[c])
        throw logic_error("repeated");
      used[c]++;
      freecount--;
      auto &col = incidence[c];
      for (int k = 0; k < col.n; k++) {
        int v = col.src[k];
        if (denied[v]++)
          continue;
        auto &entry = candidates[v];
        for (int d = 0; d < entry.n; d++)
          dcnt[entry.dst[d]]--;
      }
    }
    trail.push_back(i);
    for (int j = 0; j < u.n; j++) {
      int c = u.dst[j];
      auto &col = incidence[c];
      for (int k = 0; k < col.n; k++) {
        int v = col.src[k];
        auto &entry = candidates[v];
        for (int d = 0; d < entry.n; d++) {
          int h = entry.dst[d];
          if (!used[h] && dcnt[h] == 0)
            return false;
        }
      }
    }
    return true;
  }
  void undo(int n) {
    while (int(trail.size()) > n) {
      int i = trail.back();
      trail.pop_back();
      auto &u = candidates[i];
      for (int j = 0; j < u.n; j++) {
        int c = u.dst[j];
        used[c]--;
        freecount++;
        auto &col = incidence[c];
        for (int k = 0; k < col.n; k++) {
          int v = col.src[k];
          if (--denied[v])
            continue;
          auto &entry = candidates[v];
          for (int d = 0; d < entry.n; d++)
            dcnt[entry.dst[d]]++;
        }
      }
    }
  }
  int dfs() {
    while (freecount) {
      if (--budget < 0)
        return -1;
      int c = -1;
      for (int i = 0; i < int(dcnt.size()); i++)
        if (!used[i]) {
          if (dcnt[i] == 0)
            return 0;
          if (c < 0 || dcnt[i] < dcnt[c]) {
            c = i;
            if (dcnt[c] == 1)
              break;
          }
        }
      if (c < 0)
        throw logic_error("missing column");
      auto &col = incidence[c];
      if (dcnt[c] == 1) {
        bool found = false;
        for (int j = 0; j < col.n; j++)
          if (!denied[col.src[j]]) {
            found = true;
            if (!take(col.src[j]))
              return 0;
            break;
          }
        if (!found)
          throw logic_error("unexpected unit");
        continue;
      }
      int n = trail.size();
      for (int j = 0; j < col.n; j++)
        if (!denied[col.src[j]]) {
          if (take(col.src[j])) {
            int v = dfs();
            if (v)
              return v;
          }
          undo(n);
        }
      return 0;
    }
    return 1;
  }
  int test(const Patch &P, B E, B F, B X, int limit) {
    B m = mir(E) | (mir(F) << 6), yes = 0, no = 0;
    for (auto &edge : P.arcs)
      if (edge.a == 0 && (X & bit(edge.q))) {
        yes |= edge.pos;
        no |= edge.neg;
      }
    if (yes & no & m)
      return 0;
    yes &= m;
    no &= m;
    freecount = incidence.size();
    budget = limit;
    for (auto &c : incidence)
      c.n = 0;
    fill(used.begin(), used.end(), 0);
    fill(denied.begin(), denied.end(), 0);
    trail.clear();
    int n = 0;
    for (auto &edge : P.arcs) {
      if ((edge.pos & no) || (edge.neg & yes) ||
          (edge.a == 0 && !(X & bit(edge.q))))
        continue;
      auto &r = candidates[n];
      r.n = 0;
      auto add = [&](int c) {
        auto &t = incidence[c];
        if (t.n >= 14 || r.n >= 14)
          throw logic_error("incidence bound");
        r.dst[r.n++] = c;
        t.src[t.n++] = n;
      };
      if (edge.a >= 0)
        each(p, E) add(edge.a * 24 + M[p][edge.q]);
      if (edge.b >= 0)
        each(p, F) add(edge.b * 24 + M[p][edge.q]);
      n++;
    }
    for (int j = 0; j < int(incidence.size()); j++)
      if (!(dcnt[j] = incidence[j].n))
        return 0;
    return dfs();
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

int testSat(const Patch &P, B E, B F, B X, int limit) {
  B m = mir(E) | (mir(F) << 6), yes = 0, no = 0;
  for (auto &edge : P.arcs)
    if (edge.a == 0 && (X & bit(edge.q))) {
      yes |= edge.pos;
      no |= edge.neg;
    }
  if (yes & no & m)
    return 0;
  yes &= m;
  no &= m;
  vector<vector<int>> cols(P.pts.size() * 24);
  int n = 0;
  for (auto &edge : P.arcs) {
    if ((edge.pos & no) || (edge.neg & yes) ||
        (edge.a == 0 && !(X & bit(edge.q))))
      continue;
    n++;
    if (edge.a >= 0)
      each(p, E) cols[edge.a * 24 + M[p][edge.q]].push_back(n);
    if (edge.b >= 0)
      each(p, F) cols[edge.b * 24 + M[p][edge.q]].push_back(n);
  }
  Cnf test(n);
  for (auto &row : cols) {
    test.add(row);
    for (int i = 0; i < int(row.size()); i++)
      for (int j = 0; j < i; j++)
        test.add({-row[i], -row[j]});
  }
  int ans = test.solve(limit);

  return ans == 2 ? -1 : ans;
}
struct Candidate {
  B E, F, X;
};
using Pool = vector<Candidate>;
void filter(Pool &C, const Patch &P, int budget, bool sat = false) {
  Local check(P);
  Pool kept;
  for (auto c : C) {
    int result = sat ? testSat(P, c.E, c.F, c.X, budget)
                     : check.test(P, c.E, c.F, c.X, budget);
    if (result)
      kept.push_back(c);
  }
  C.swap(kept);
}
void verify(bool ok) {
  if (!ok)
    throw logic_error("unclassified table");
}
B conjugate(B a, int g) { return left(right(a, inv[g]), g); }
void conclude(const Pool &C, int j) {
  if (C.empty())
    return;
  verify(j == 2 || j == 3 || j == 4);
  if (j == 2) {
    verify(h == 8);
    static Patch center;
    set<B> seen;
    for (auto c : C) {
      int g = 0;
      if (c.E == 8733345)
        g = sw[3]; // (12)
      auto E = conjugate(c.E, g), F = conjugate(c.F, g);
      verify(E == 12779715 && mir(E) == (bit(0) | bit(5)));
      // The forced mirrors are x0>x1, x2<x3. Relabeling the
      // perturbation acts on values, not their original ranks.
      each(t, c.X) {
        int u = M[g][t];
        verify(G[u][0] == 0 && G[inv[u]][2] < G[inv[u]][3]);
      }
      if (m == 10) {
        verify(!(F & ~E));
        int t = first(F);
        B y = left(F, inv[t]);
        verify(y == (1 | bit(sw[5])) || y == (1 | bit(M[sw[0]][sw[5]])));
      } else {
        bool ok = false;
        for (int i = 0; i < 4; i++) {
          V z{};
          each(p, F) z[G[inv[p]][i]]++;
          ok |= (z == V{0, 0, 3, 3} || z == V{3, 3, 0, 0});
        }
        verify(ok);
        B y = all;
        each(p, E) y = min(y, left(F, p));
        if (seen.insert(y).second)
          verify(testSat(center, E, y, all, 100000) == 0);
      }
    }
    if (m == 14)
      cout << " center=" << center.pts.size() << " marks, " << seen.size()
           << " tests";
    return;
  }
  verify(h == 12 && m == 14);
  for (auto c : C) {
    for (int i = 0; i < 4; i++) {
      V z{};
      each(p, c.E) z[G[inv[p]][i]]++;
      verify(z == V{3, 3, 3, 3});
    }
    if (c.E != 10066329) {
      verify((mir(c.E) & 7) == 7);
      continue;
    }
    int t = first(c.F), u = first(c.F ^ bit(t));
    int f = M[inv[t]][u];
    verify(G[f] == V{2, 3, 0, 1} || G[f] == V{3, 2, 1, 0});
  }
}
void run(int size, int head) {
  m = size;
  h = head;
  allE.clear();
  if (h == 4)
    append(0, 0, 0);
  else
    for (int k = 3; k < 6; k++)
      append(sw[k], 0, 0);
  vector<B> A;
  vector<vector<B>> XX;
  for (B e : allE) {
    auto X = apex(e);
    if (!X.empty()) {
      A.push_back(e);
      XX.push_back(X);
    }
  }
  vector<Matrix> mats;
  for (B e : A)
    mats.emplace_back(e);
  Pool C[6];
  B v = bit(m - h) - 1;
  long long total = 0, step1 = 0;
  while (v < bit(24)) {
    B f = v, r = v & (-v), t = v + r;
    v = (((v ^ t) >> 2) / r) | t;
    Matrix coeff(f);
    for (int i = 0; i < int(A.size()); i++) {
      total++;
      B tags = ranks(mats[i], coeff);
      if (!tags)
        continue;
      step1++;
      B e = A[i];
      Direct E(e), F(f);
      Try trial{E, F, 0, 0};
      each(j, tags) for (B x : XX[i]) if (trial.run(x, j)) C[j].push_back(
          {e, f, x});
    }
  }
  cout << "m=" << m << " h=" << h << " E=" << A.size() << " EF=" << total
       << " rank=" << step1 << endl;
  for (int j = 0; j < 6; j++) {
    auto &pool = C[j];
    if (pool.empty())
      continue;
    cout << "  region=" << j << " apex=" << pool.size();
    filter(pool, Patch(Region[j], 1), 2000);
    cout << " patch1=" << pool.size();
    if (!pool.empty()) {
      Patch patch(Region[j], 2);
      if (h == 12 && j == 3)
        filter(pool, patch, 20000, true);
      else
        filter(pool, patch, 4000);
      cout << " patch2=" << pool.size();
    }
    if (!pool.empty() && j >= 4 && h != 12) {
      Params w = Region[j].front();
      int top = m / 2;
      while (top <= 2 * w[2])
        top += m / 2;
      Pool kept;
      for (int n : {top - 1, top + m / 2 - 1}) {
        Pool subset = pool;
        int depth = min(n, n == top - 1 ? 7 : n - w[2]);
        depth = min(depth, 7);
        for (int t = min(5, depth); t <= depth && !subset.empty(); t++) {
          Patch patch(w, n, t, n == top - 1);
          if (t == 7)
            filter(subset, patch, 20000, true);
          else
            filter(subset, patch, 10000);
        }
        kept.insert(kept.end(), subset.begin(), subset.end());
      }
      pool.swap(kept);
      cout << " integer=" << pool.size();
    }
    conclude(pool, j);
    cout << endl;
  }
}
int main() {
  init();
  for (int size : {10, 14})
    for (int head = 4; head < size; head += 4)
      run(size, head);
  cout << "PASS" << endl;
}
