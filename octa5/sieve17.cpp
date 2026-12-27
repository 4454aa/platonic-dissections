// Exhaustive first stage for the 14+3 two-position problem.
// This standalone program writes the remaining signed permutations to stdout.
// No geometric grid assumption on the unknown pieces is made.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <set>
#include <utility>
#include <vector>
using namespace std;
using Vec = array<int, 3>;
vector<Vec> group;
vector<int> stab;
int compose[48][48], inverse[48];
Vec dir[48];
const Vec unit = {1, 1, 0};
const Vec axis = {1, 2, 3};
int eval(int h, int x) { return x > 0 ? group[h][x - 1] : -group[h][-1 - x]; }
Vec action(int h, Vec p) {
  Vec y{};
  for (int i = 0; i < 3; i++) {
    int z = group[h][i];
    y[abs(z) - 1] = z > 0 ? p[i] : -p[i];
  }
  return y;
}
// Permutations are stored as signed images of the three positive coordinate
// vectors.
void init() {
  Vec p = axis;
  do {
    for (int j = 0; j < 8; j++) {
      Vec q = p;
      for (int i = 0; i < 3; i++)
        if (j >> i & 1)
          q[i] = -q[i];
      group.push_back(q);
    }
  } while (next_permutation(p.begin(), p.end()));
  for (int i = 0; i < 48; i++) {
    if (action(i, unit) == unit)
      stab.push_back(i);
    for (int j = 0; j < 48; j++) {
      Vec q = group[j];
      for (int &k : q)
        k = eval(i, k);
      compose[i][j] = find(group.begin(), group.end(), q) - group.begin();
      if (compose[i][j] == 0)
        inverse[i] = j;
    }
  }
  for (int i = 0; i < 48; i++)
    dir[i] = action(inverse[i], unit);
}
struct Constraint {
  int n = 0, v[17];
  void add(int x) {
    assert(n < 17);
    v[n++] = x;
  }
};
// Each constraint asks that exactly one variable be true. Each variable can
// occur in at most seventeen constraints, once for each placement. A search
// that reaches the node cap is kept as a candidate, never reported as a
// rejection.
struct Exact {
  vector<Constraint> rows, occ;
  vector<int> status, trail;
  int len = 0, nodes = 0, cap = 200;
  void resize(int nrows, int nvars) {
    rows.resize(nrows);
    occ.resize(nvars);
    status.assign(nvars, -1);
    trail.reserve(nvars);
  }
  void reset() {
    for (int v : trail)
      status[v] = -1;
    trail.clear();
    for (int i = 0; i < len; i++)
      for (int j = 0; j < rows[i].n; j++)
        occ[rows[i].v[j]].n = 0;
    len = 0;
    nodes = 0;
  }
  bool put(int v, int b) {
    if (status[v] >= 0)
      return status[v] == b;
    status[v] = b;
    trail.push_back(v);
    return true;
  }
  bool one(int i) {
    const Constraint &q = rows[i];
    int h = 0, u = 0, k = 0;
    for (int j = 0; j < q.n; j++) {
      int v = q.v[j];
      if (status[v] < 0) {
        u++;
        k = v;
      } else
        h += status[v];
    }
    if (h > 1 || h + u == 0)
      return false;
    if (h && u) {
      for (int j = 0; j < q.n; j++) {
        int v = q.v[j];
        if (status[v] < 0 && !put(v, 0))
          return false;
      }
    }
    return h || u != 1 || put(k, 1);
  }
  bool dfs(int start) {
    if (++nodes > cap)
      return true;
    for (size_t j = start; j < trail.size(); j++) {
      const Constraint &a = occ[trail[j]];
      for (int k = 0; k < a.n; k++)
        if (!one(a.v[k]))
          return false;
    }
    int best = 18, h = -1;
    for (int i = 0; i < len; i++) {
      int n = 0;
      auto &q = rows[i];
      for (int j = 0; j < q.n; j++)
        n += status[q.v[j]] < 0;
      if (n && n < best) {
        best = n;
        h = i;
        if (n == 2)
          break;
      }
    }
    if (h < 0)
      return true;
    size_t st = trail.size();
    for (int j = 0; j < rows[h].n; j++) {
      int v = rows[h].v[j];
      if (status[v] >= 0)
        continue;
      if (put(v, 1) && dfs(st))
        return true;
      while (trail.size() > st) {
        status[trail.back()] = -1;
        trail.pop_back();
      }
    }
    return false;
  }
};

// For each small displacement p in the cone and each h in G, build the
// exact-one equation for the target h(p+anchor). A source is indexed by
// a displacement q and an orientation r. For the two placements it can
// contribute at q or q + r^{-1}v. Reject only sources leaving the cone.
Vec plusdir(Vec p, Vec v, int sign) {
  for (int j = 0; j < 3; j++)
    p[j] += v[j] * sign;
  return p;
}
bool inside(Vec p) { return p[0] + abs(p[1]) + abs(p[2]) <= 0; }
struct Probe {
  vector<array<array<int, 48>, 2>> idx;
  Exact sat;
  explicit Probe(int depth) {
    map<Vec, int> number;
    for (int x = 0; x <= depth; x++)
      for (int y = -x; y <= x; y++)
        for (int z = -x; z <= x; z++) {
          Vec p = {-x, y, z};
          if ((x + y + z) % 2 != 0 || !inside(p))
            continue;
          idx.emplace_back();
          for (int h = 0; h < 48; h++)
            for (int j = 0; j < 2; j++) {
              Vec q = plusdir(p, dir[h], -j);
              int var = -1;
              if (inside(q) && inside(plusdir(q, dir[h], 1)))
                var = 48 * number.emplace(q, number.size()).first->second + h;
              idx.back()[j][h] = var;
            }
        }
    sat.resize(idx.size() * 48, number.size() * 48);
  }
  bool test(const vector<int> &a, int cap) {
    assert(a.size() == 17);
    sat.reset();
    sat.cap = cap;
    for (auto &w : idx)
      for (int h = 0; h < 48; h++) {
        int n = sat.len++;
        auto &q = sat.rows[n];
        q.n = 0;
        for (int i = 0; i < 17; i++) {
          int var = w[i >= 14][compose[inverse[a[i]]][h]];
          if (var < 0)
            continue;
          q.add(var);
          sat.occ[var].add(n);
        }
        if (!sat.one(n))
          return false;
      }
    return sat.dfs(0);
  }
};
using Mask = unsigned long long;
Mask b1(int x) { return Mask(1) << x; }
int bfirst(Mask m) { return __builtin_ctzll(m); }
int pop(Mask m) { return __builtin_popcountll(m); }
Mask right(Mask A, int d) {
  Mask ans = 0;
  while (A) {
    ans |= b1(compose[bfirst(A)][d]);
    A &= A - 1;
  }
  return ans;
}
Mask left(int d, Mask A) {
  Mask ans = 0;
  while (A) {
    ans |= b1(compose[d][bfirst(A)]);
    A &= A - 1;
  }
  return ans;
}

constexpr Mask full = (Mask(1) << 48) - 1;
// B must tile the group by some of its right translates. Branch on the
// smallest uncovered group element and try every translate through it.
bool tiles(Mask B, Mask remain) {
  if (!remain)
    return true;
  int i = bfirst(remain);
  for (Mask p = B; p; p &= p - 1) {
    Mask row = right(B, compose[inverse[bfirst(p)]][i]);
    if ((row & remain) == row && tiles(B, remain ^ row))
      return true;
  }
  return false;
}
set<Mask> candidates() {
  set<Mask> out;
  for (int i = 1; i < 48; i++)
    for (int j = i + 1; j < 48; j++) {
      Mask B = b1(0) | b1(i) | b1(j);
      if (!tiles(B, full))
        continue;
      Mask rep = full;
      for (int g : stab) {
        Mask z = right(B, g);
        for (Mask p = z; p; p &= p - 1)
          rep = min(rep, left(inverse[bfirst(p)], z));
      }
      out.insert(rep);
    }
  return out;
}
struct Cover {
  Mask col[48], opts[48];
  long long cnt[6] = {};
  set<Mask> seen;
  vector<int> bs;
  vector<pair<int, int>> sym;
  Probe first{1}, second{2}, third{4};
  // Once B is fixed we still may act by (i,j) such that i B j=B
  // and j preserves v.
  void initB(Mask B) {
    seen.clear();
    bs.clear();
    sym.clear();
    for (Mask p = B; p; p &= p - 1)
      bs.push_back(bfirst(p));
    for (int g : stab) {
      Mask z = right(B, g);
      for (Mask p = z; p; p &= p - 1) {
        int j = inverse[bfirst(p)];
        if (left(j, z) == B)
          sym.emplace_back(j, g);
      }
    }
  }
  void probe(Mask A) {
    cnt[1]++;
    for (auto [i, j] : sym)
      if (left(i, right(A, j)) < A)
        return;
    if (!seen.insert(A).second)
      return;
    cnt[2]++;
    vector<int> X;
    for (Mask p = A; p; p &= p - 1)
      X.push_back(bfirst(p));
    for (int g : bs)
      X.push_back(g);
    if (!first.test(X, 90))
      return;
    cnt[3]++;
    if (!second.test(X, 90))
      return;
    cnt[4]++;
    if (!third.test(X, 250))
      return;
    cnt[5]++;
    for (size_t j = 0; j < X.size(); j++) {
      if (j)
        cout << " ";
      auto g = group[X[j]];
      cout << g[0] << " " << g[1] << " " << g[2];
    }
    cout << '\n';
  }
  // Every element g of A contributes gX. Complete the remaining group
  // elements by disjoint triples, choosing the first uncovered element.
  void search(Mask A, Mask remain) {
    if (!remain) {
      probe(A);
      return;
    }
    int u = bfirst(remain);
    for (Mask q = opts[u]; q; q &= q - 1) {
      int p = bfirst(q);
      if ((col[p] & remain) == col[p])
        search(A | b1(p), remain ^ col[p]);
    }
  }
  void generate(Mask X, const set<Mask> &holes) {
    fill(opts, opts + 48, 0);
    for (int g = 0; g < 48; g++) {
      col[g] = left(g, X);
      for (Mask q = col[g]; q; q &= q - 1)
        opts[bfirst(q)] |= b1(g);
    }
    for (Mask p : holes) {
      cnt[0]++;
      search(0, full ^ p);
    }
  }
};
int main() {
  init();
  vector<int> inward, outward;
  vector<Mask> allX;
  for (int g = 0; g < 48; g++) {
    if (dir[g][0] < 0)
      inward.push_back(g);
    if (dir[g][0] > 0)
      outward.push_back(g);
  }
  for (int a : inward)
    for (int b : inward)
      for (int c : inward)
        if (a < b && b < c)
          allX.push_back(b1(a) | b1(b) | b1(c));
  Cover cc;
  auto Bs = candidates();
  for (Mask B : Bs) {
    cc.initB(B);
    set<Mask> holes;
    for (int y : outward)
      for (int z : outward)
        if (y < z) {
          Mask p = right(B, y) | right(B, z);
          if (pop(p) == 6)
            holes.insert(p);
        }
    for (Mask X : allX)
      cc.generate(X, holes);
  }
  cerr << "B classes " << Bs.size() << ", X choices " << allX.size() << '\n';
  for (long long v : cc.cnt)
    cerr << v << " ";
  cerr << '\n';
}
