#pragma once
#include "../forced/cases.hpp"
#include <deque>
#include <map>
#include <memory>
#include <set>
#include <tuple>
// The double-valued board proposes finite trees only. Its output is checked
// symbolically on a new root point by rebuild.hpp.
using V = array<double, 4>;
using Theta = array<double, 8>;
using Pack = array<Perm, 4>;
using ProbeKey = pair<int, array<Z, 4>>;
template <class T> struct Site {
  int i;
  array<T, 4> x;
};
using SiteD = Site<double>;
template <class T> using Tensor = array<array<T, 4>, 4>;

inline double val(const Form &f, const Theta &z) {
  double d = 0;
  for (int j = 0; j < 8; j++)
    d += double(f[j].lo) / scale * z[j];
  return d;
}
template <class T> T sum4(const array<T, 4> &x) { return x[0] + x[1] + x[2] + x[3]; }
inline Form one(Form) { return A; }
inline double one(double) { return 1; }

template <class T> array<T, 4> rename(const array<T, 4> &x, const Perm &s) {
  return {x[s[0]], x[s[1]], x[s[2]], x[s[3]]};
}
template <class T> struct Shift {
  T L{};
  Tensor<T> v{};
};
struct Setup {
  Pack p, r;
  Perm label, other;
  vector<Perm> neg;
  array<pair<int, int>, 4> masks{};
  Shift<Form> lin;
  Point u{};
  Setup(Pack pp) : p(pp) {
    for (int i : I) {
      Perm t = p[i];
      sort(t.begin(), t.end());
      assert(t == I);
      r[i] = inv(p[i]);
      label[i] = p[i][i];
    }
    assert(label[0] == label[1] && label[2] == label[3] && label[0] != label[2]);
    for (int i : I) {
      other[i] = r[i][label[i ^ 2]];
      masks[label[i]] = {p[i][i ^ 1], p[i ^ 1][i]};
    }
    vector<Perm> group{I};
    map<Perm, int> val{{I, 1}};
    for (unsigned j = 0; j < group.size(); j++)
      for (int i : {0, 2}) {
        Perm a = compose(r[i + 1], p[i]);
        Perm b = compose(a, group[j]);
        int z = -val[group[j]];
        if (!val.count(b)) {
          group.push_back(b);
          val[b] = z;
          if (z < 0)
            neg.push_back(b);
        } else
          assert(val[b] == z);
      }
    assert(neg.size() == 2 || neg.size() == 4);
    auto V = [](int j) { return 32 * (axis(j) - A); };
    auto a = V(0), b = V(1), c = V(2), x = V(3), y = V(4), z = V(5);
    u = {a, b, c, A - a - b - c};
    array<Point, 4> K{};
    K[0] = {Form{}, x, y, -x - y};
    K[1] = {-x, Form{}, z, x - z};
    K[2] = {-y, -z, Form{}, y + z};
    K[3] = {x + y, -x + z, -y - z, Form{}};
    for (int i : I)
      for (int j : I)
        if (i != j)
          lin.v[i][j] = u[j] + K[j][i];
    lin.L = Band::ratio(35, 16) * A;
  }
  Shift<double> numeric(const Theta &t) const {
    Shift<double> w;
    for (int i : I)
      for (int j : I)
        w.v[i][j] = val(lin.v[i][j], t);
    w.L = val(lin.L, t);
    return w;
  }
  template <class T> Site<T> image(Site<T> t, int k, const Shift<T> &g) const {
    if (k == 4) {
      for (int j : I)
        t.x[j] = t.x[j] + g.v[t.i][j];
      return t;
    }
    int h = r[k][t.i];
    t.x = rename(t.x, p[k]);
    if (h != k)
      t.x[k] = t.x[k] + one(t.x[k]);
    t.i = h;
    return t;
  }
  template <class T> Site<T> source(Site<T> t, int k, const Shift<T> &g) const {
    if (k == 4) {
      for (int j : I)
        t.x[j] = t.x[j] - g.v[t.i][j];
      return t;
    }
    if (t.i != k)
      t.x[k] = t.x[k] - one(t.x[k]);
    t.x = rename(t.x, r[k]);
    t.i = p[k][t.i];
    return t;
  }
  template <class T> T cap(Site<T> s) const {
    auto [j, k] = masks[s.i];
    return 2 * sum4(s.x) + s.x[j] + s.x[k];
  }
  bool active(int i) const { return i == label[0] || i == label[2]; }
};
enum Why { Outside, Need, CapHit, NoMate, Derived, Root };
struct Rule;
using Ptr = shared_ptr<Rule>;
struct Rule {
  bool full = false;
  Why why{};
  int k = -1, j = -1;
  array<Ptr, 5> others{};
  int moves = 0;
};
struct Request {
  SiteD t;
  int depth;
  bool again;
};
struct Board {
  const Setup &g;
  Theta theta;
  Shift<double> v;
  int limit;
  double margin;
  map<ProbeKey, Ptr> known;
  map<ProbeKey, vector<Request>> watched;
  set<ProbeKey> seen;
  deque<Request> todo;
  SiteD root;
  Ptr left, right;
  int stepBudget = 12;
  Board(const Setup &q, Theta x, int depth, double margin)
      : g(q), theta(x), v(g.numeric(x)), limit(depth), margin(margin) {}
  ProbeKey key(SiteD t) const {
    ProbeKey r{t.i, {}};
    for (int i : I)
      r.second[i] = llround(1e6 * t.x[i]);
    return r;
  }
  int negative(const SiteD &t) const {
    int idx = -1;
    double x = -margin;
    for (int j : I)
      if (t.x[j] < x) {
        idx = j;
        x = t.x[j];
      }
    return idx;
  }
  bool positive(const SiteD &t, bool mother) const {
    for (int j : I)
      if (j != t.i && t.x[j] <= margin)
        return false;
    return !mother || sum4(t.x) < v.L + 1 - margin;
  }
  Ptr basic(SiteD t, bool checkNeed = true) {
    auto result = [](bool full, Why why, int k, int j, int moves) {
      auto u = make_shared<Rule>();
      u->full = full;
      u->why = why;
      u->k = k;
      u->j = j;
      u->moves = moves;
      return u;
    };
    int j = negative(t);
    if (j >= 0)
      return result(false, Outside, -1, j, 0);
    if (checkNeed && g.active(t.i) && g.cap(t) < 2 - 3 * margin && positive(t, false))
      return result(true, Need, -1, -1, 0);
    auto y = g.image(t, 4, v);
    j = negative(y);
    if (j >= 0)
      return result(false, Outside, 4, j, 1);
    for (int i : I)
      if (y.i == i || g.other[i] == y.i) {
        if (i != y.i && y.x[i] <= 1 + margin)
          continue;
        auto x = g.source(y, i, v);
        if (g.cap(x) < 2 - 3 * margin)
          return result(false, CapHit, i, -1, 2);
      }
    int bits = 0, n = 0;
    for (auto p : g.neg) {
      SiteD z{p[y.i], rename(y.x, inv(p))};
      auto a = g.source(z, 4, v);
      int r = negative(a);
      if (r < 0)
        return {};
      bits |= r << (2 * n++);
    }
    return result(false, NoMate, bits, -1, 2);
  }
  bool put(SiteD t, Ptr r, int depth) {
    if (r->moves > stepBudget)
      return true;
    auto k = key(t);
    auto u = known.find(k);
    if (u != known.end()) {
      if (u->second->full != r->full) {
        root = t;
        left = u->second;
        right = r;
        return false;
      }
      return true;
    }
    known[k] = r;
    if (depth < limit)
      for (int i = 0; i < 5; i++)
        todo.push_back({g.image(t, i, v), depth + 1, false});
    if (watched.count(k))
      for (auto &q : watched.at(k))
        todo.push_back(q);
    return true;
  }
  bool examine(Request q) {
    auto key0 = key(q.t);
    if (!q.again && !seen.insert(key0).second)
      return true;
    if (negative(q.t) >= 0)
      return true;
    SiteD pts[5];
    array<Ptr, 5> f{};
    int full = -1, unknown = 0, last = -1;
    for (int i = 0; i < 5; i++) {
      auto x = pts[i] = g.source(q.t, i, v);
      auto b = basic(x);
      if (b && b->full) {
        auto u = basic(x, false);
        if (u) {
          root = x;
          left = b;
          right = u;
          return false;
        }
      }
      auto it = known.find(key(x));
      if (it != known.end()) {
        if (b && b->full != it->second->full) {
          root = x;
          left = b;
          right = it->second;
          return false;
        }
        if (!b || b->moves > it->second->moves)
          b = it->second;
      }
      f[i] = b;
      if (b && b->full) {
        if (full != -1) {
          auto r = make_shared<Rule>();
          r->why = Root;
          r->others[full] = f[full];
          r->others[i] = b;
          r->moves = 1 + max(f[full]->moves, b->moves);
          root = q.t;
          left = r;
          right = {};
          return false;
        }
        full = i;
      } else if (!b) {
        unknown++;
        last = i;
      }
    }
    if (full != -1) {
      for (int i = 0; i < 5; i++)
        if (!f[i]) {
          auto r = make_shared<Rule>();
          r->why = Derived;
          r->k = i;
          r->moves = 2 + f[full]->moves;
          r->others[full] = f[full];
          if (!put(pts[i], r, q.depth))
            return false;
        }
    } else if (unknown <= 1 && positive(q.t, true)) {
      auto r = make_shared<Rule>();
      r->full = true;
      r->others = f;
      for (auto h : f)
        if (h)
          r->moves = max(r->moves, h->moves);
      if (!unknown) {
        r->why = Root;
        r->moves++;
        root = q.t;
        left = r;
        right = {};
        return false;
      }
      r->why = Derived;
      r->k = last;
      r->moves += 2;
      if (!put(pts[last], r, q.depth))
        return false;
    } else if (!q.again && unknown > 1)
      for (int i = 0; i < 5; i++)
        if (!f[i])
          watched[key(pts[i])].push_back({q.t, q.depth, true});
    return true;
  }
  void seed(double s, int kind) {
    for (int i : I) {
      V zero{};
      for (int j : I)
        if (i != j)
          zero[j] = s;
      auto submit = [&](V x) {
        todo.push_back({{i, x}, 0, false});
        if (kind >= 2)
          todo.push_back({g.image({i, x}, 4, v), 0, false});
      };
      submit(zero);
      int m = kind == 1 ? 1 : kind == 2 ? 2 : 3;
      for (int j = 1; j <= m; j++)
        for (int k = 0; k <= j; k++)
          for (int r = 0; r <= j - k; r++) {
            V z = zero;
            z[(i + 1) % 4] += k;
            z[(i + 2) % 4] += r;
            z[(i + 3) % 4] += j - k - r;
            submit(z);
          }
    }
  }
  bool run(int kind) {
    seed(.125, kind);
    if (kind >= 2) {
      seed(.05, kind);
      seed(.2, kind);
    }
    while (!todo.empty() && seen.size() < 10000) {
      auto q = todo.front();
      todo.pop_front();
      if (!examine(q))
        return true;
    }
    return false;
  }
};
