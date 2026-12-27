#include <algorithm>
#include <array>
#include <bitset>
#include <cassert>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <map>
#include <set>
#include <utility>
#include <vector>

// Conditional reduction for five congruent pieces of a regular octahedron.
// See the proof in the same directory. C++17, standard library only.
// stdout lists the surviving orientation tuples, stderr records the counts.
using namespace std;
using Vec = array<int, 3>;
using Five = array<int, 5>;
using Form =
    array<int, 3>; // values at the 1, 2 or 3 vertices of a simplex; repeat vertices if needed
using Trio = array<Vec, 3>;
using Offsets = array<Form, 5>;
vector<Vec> group;
vector<int> stab;
int compose[48][48], inverse[48], corners[48];
Vec dir[48];
const Vec unit = {1, 1, 0};
const Vec axis = {1, 2, 3};
const Form ZERO = {0, 0, 0};
int opposite;
int eval(int h, int x) { return x > 0 ? group[h][x - 1] : -group[h][-1 - x]; }
Vec action(int h, Vec p) {
  Vec y{};
  for (int i = 0; i < 3; i++) {
    int z = group[h][i];
    y[abs(z) - 1] = z > 0 ? p[i] : -p[i];
  }
  return y;
}
int bit(int k) { return 1 << (k > 0 ? k - 1 : 2 - k); }
// Permutations are stored as signed images of the three positive coordinate vectors.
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
    if (group[i] == Vec{-1, -2, -3})
      opposite = i;
    corners[i] = bit(-group[i][0]) | bit(-group[i][1]);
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
Trio shift(Trio p, const Vec &w, const Form &t, int sign = 1) {
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      p[i][j] += sign * w[j] * t[i];
  return p;
}
bool target(const Trio &p, int depthden) {
  for (auto &x : p)
    if (x[0] + abs(x[1]) + abs(x[2]) > 0 || -2 * x[0] > 3 * depthden)
      return false;
  return true;
}
// The cone is defined by the four inequalities x_0 +/- x_1 +/- x_2 <= 0.
// A linear form positive throughout the relative interior excludes the source.
// If its sign is mixed, keep it. Dropping a restriction can only admit more cases.
bool forbidden(const Trio &p) {
  for (int a : {1, -1})
    for (int b : {1, -1}) {
      bool negative = false, positive = false;
      for (auto &x : p) {
        int h = x[0] + a * x[1] + b * x[2];
        negative |= h < 0;
        positive |= h > 0;
      }
      if (!negative && positive)
        return true;
    }
  return false;
}
struct Constraint {
  int n = 0, v[5];
  void add(int x) { v[n++] = x; }
};
// Each constraint asks that exactly one variable be true. Each variable can
// occur in at most five constraints, once for each placement. A search that
// reaches the node cap is kept as a candidate, never reported as a rejection.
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
    int best = 6, h = -1;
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
// Generate probe points by moving from a target to a possible source and
// on to its five images. Only include targets guaranteed to lie in the domain.
// This rule selects finitely many valid constraints. It need not select all.
struct Local {
  vector<Trio> board;
  vector<array<array<int, 48>, 5>> idx;
  Exact sat;
  Local(Offsets ts, int m, int d, int maxdepth) {
    Form D{d, d, d};
    board.push_back(Trio{});
    set<Trio> U(board.begin(), board.end());
    set<Vec> W(begin(dir), end(dir));
    int lo = 0;
    for (int level = 0; level < m; level++) {
      int hi = board.size();
      for (; lo < hi; lo++)
        for (auto &w : W)
          for (auto &a : ts) {
            Trio q = shift(board[lo], w, a, -1);
            if (forbidden(q) || forbidden(shift(q, w, D)))
              continue;
            for (auto &t : ts) {
              Trio p = shift(q, w, t);
              if (!target(p, maxdepth))
                continue;
              if (U.insert(p).second)
                board.push_back(p);
            }
          }
    }
    idx.resize(board.size());
    map<Trio, int> number;
    for (size_t k = 0; k < board.size(); k++)
      for (int i = 0; i < 5; i++)
        for (int h = 0; h < 48; h++) {
          Trio q = shift(board[k], dir[h], ts[i], -1);
          if (forbidden(q) || forbidden(shift(q, dir[h], D)))
            idx[k][i][h] = -1;
          else
            idx[k][i][h] = 48 * number.emplace(q, number.size()).first->second + h;
        }
    sat.resize(board.size() * 48, number.size() * 48);
  }
  bool test(Five a, int cap) {
    sat.reset();
    sat.cap = cap;
    int rev[5][48];
    for (int i = 0; i < 5; i++)
      for (int h = 0; h < 48; h++)
        rev[i][h] = compose[inverse[a[i]]][h];
    for (auto &w : idx)
      for (int h = 0; h < 48; h++) {
        int n = sat.len++;
        auto &q = sat.rows[n];
        q.n = 0;
        for (int i = 0; i < 5; i++) {
          int v = w[i][rev[i][h]];
          if (v < 0)
            continue;
          q.add(v);
          auto &occ = sat.occ[v];
          assert(occ.n < 5);
          occ.add(n);
        }
        if (!sat.one(n))
          return false;
      }
    return sat.dfs(0);
  }
};
// This function is called only after both exact-one tests. It combines
// orientation tuples related by a simultaneous change of basis, by choosing
// another first reference placement, and by reordering equal-offset slots.
Five canonical(const Five &a, const Offsets &t, int na, int nb, int d) {
  Five best = a;
  bool flip = na == nb && t[4] == Form{d / 2, d / 2, d / 2};
  for (int j = 0; j < na + (flip ? nb : 0); j++)
    for (int h : stab) {
      int k = j < na ? h : compose[h][opposite];
      int u = compose[inverse[k]][inverse[a[j]]];
      Five b;
      for (int i = 0; i < 5; i++)
        b[i] = compose[compose[u][a[i]]][k];
      if (j >= na)
        for (int i = 0; i < na; i++)
          swap(b[i], b[i + na]);
      sort(b.begin(), b.begin() + na);
      sort(b.begin() + na, b.begin() + na + nb);
      if (na + nb == 3 && t[3] == t[4])
        sort(b.begin() + 3, b.end());
      best = min(best, b);
    }
  return best;
}
void dump(const Five &a) {
  for (int j = 0; j < 5; j++) {
    if (j)
      cout << "    ";
    const auto &p = group[a[j]];
    cout << p[0] << ' ' << p[1] << ' ' << p[2];
  }
  cout << endl;
}
// na = number of zero offsets, nb = number of unit offsets, nc = 5-na-nb.
// The remaining offsets are y/den (one slot), or x/den and y/den (two slots).
// x,y store the numerator at each vertex of the parameter simplex.
void run(int na, int nb, Form x, Form y, int den = 2) {
  int nc = 5 - na - nb;
  Offsets t{};
  for (int i = na; i < na + nb; i++)
    t[i] = Form{den, den, den};
  if (nc)
    t[4] = y;
  if (nc == 2)
    t[3] = x;
  Five a{};
  int maxdepth = nc ? den : 2 * den;
  Local first(t, 1, den, maxdepth), second(t, nc == 2 && x == y ? 3 : (nc ? 2 : 3), den, maxdepth);
  long cnt[3] = {};
  set<Five> forms;
  function<void(int, int)> visit = [&](int i, int seen) {
    if (i == na + nb && seen != 63)
      return;
    if (i == 5) {
      cnt[0]++;
      if (!first.test(a, 200))
        return;
      cnt[1]++;
      if (!second.test(a, 500))
        return;
      cnt[2]++;
      forms.insert(canonical(a, t, na, nb, den));
      return;
    }
    // Equal-offset copies can be sorted. The first zero-offset copy is I.
    int m = i > 0 && t[i] == t[i - 1] ? a[i - 1] + 1 : 0;
    for (a[i] = m; a[i] < (i ? 48 : 1); a[i]++) {
      int mask = seen;
      if (i < na)
        mask |= corners[a[i]];
      else if (i < na + nb)
        mask |= corners[compose[a[i]][opposite]];
      if (i < na + nb && int(bitset<6>(mask).count()) + 2 * (na + nb - i - 1) < 6)
        continue;
      visit(i + 1, mask);
    }
  };
  visit(0, 0);
  for (auto a : forms)
    dump(a);
  cerr << na << nb << nc << " " << den << " ";
  for (auto z : x)
    cerr << z;
  cerr << " ";
  for (auto z : y)
    cerr << z;
  cerr << " " << first.board.size() << "+" << second.board.size();
  for (long n : cnt)
    cerr << " " << n;
  cerr << " -> " << forms.size() << endl;
}
int main() {
  init();
  // No intermediate offset.
  run(4, 1, ZERO, ZERO);
  run(3, 2, ZERO, ZERO);
  // One intermediate offset, or two identical offsets no greater than 1/2.
  for (Form y : vector<Form>{{0, 1, 1}, {1, 1, 1}, {1, 1, 2}}) {
    run(3, 1, ZERO, y);
    if (y[2] <= 1)
      run(2, 2, ZERO, y);
    if (y[2] <= 1)
      run(2, 1, y, y);
  }
  // Equal offsets above 1/2. Split at 3/4 for stronger probes.
  run(2, 1, {2, 3, 3}, {2, 3, 3}, 4);
  run(2, 1, {3, 3, 3}, {3, 3, 3}, 4);
  run(2, 1, {3, 3, 4}, {3, 3, 4}, 4);
  // Two distinct intermediate offsets.
  run(2, 1, {0, 0, 1}, {0, 1, 1}); // a<b<.5
  run(2, 1, {1, 1, 2}, {1, 2, 2}); // .5<a<b
  run(2, 1, {0, 0, 1}, {1, 2, 1}); // a<.5<b and a+b<1
  run(2, 1, {0, 1, 1}, {2, 2, 1}); // a<.5<b and a+b>1
  run(2, 1, {0, 1, 1}, {2, 1, 1}); // a+b=1
  run(2, 1, {0, 1, 1}, {1, 1, 1}); // a<b=.5
  run(2, 1, {1, 1, 1}, {1, 1, 2}); // a=.5<b
}
