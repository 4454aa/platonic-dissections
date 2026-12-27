// Pointwise probes at first order in the diameter deficit.
// A numerical candidate is used only to choose a finite derivation.
// The returned contradiction is valid on its entire list of conditions.
#pragma once
#include "simplex.hpp"
using Perm = array<int, 4>;
using Pack = array<Perm, 5>;
using Quad = array<Form, 4>;
using Cell = array<Z, 4>;
using Clause = vector<Cond>;
using Key = pair<int, Cell>;
const Perm I{0, 1, 2, 3};
Perm inv(Perm p) {
  Perm q{};
  for (int i : I)
    q[p[i]] = i;
  return q;
}
Perm compose(Perm p, Perm q) {
  for (int &i : q)
    i = p[i];
  return q;
}
Quad sub(Quad x, const Quad &y) {
  for (int i : I)
    x[i] = x[i] - y[i];
  return x;
}
Quad add(Quad x, const Quad &y) {
  for (int i : I)
    x[i] = x[i] + y[i];
  return x;
}
Quad perm(Perm p, const Quad &x) { return {x[p[0]], x[p[1]], x[p[2]], x[p[3]]}; }
Form sum(const Quad &x) { return x[0] + x[1] + x[2] + x[3]; }
Cell value(const Quad &p, const Vec &x) {
  Cell t;
  for (int i : I)
    t[i] = eval(p[i], x);
  return t;
}
void append(Clause &c, const Clause &w) { c.insert(c.end(), w.begin(), w.end()); }
void clean(Clause &c) {
  for (auto &q : c)
    q.reduce();
  sort(c.begin(), c.end());
  c.erase(unique(c.begin(), c.end()), c.end());
  c.erase(remove_if(c.begin(), c.end(),
                    [](const Cond &e) {
                      if (e.f != e.f[11] * M)
                        return false;
                      return (e.kind == 2 && e.f[11] == 0) || (e.kind != 2 && e.f[11] >= e.kind);
                    }),
          c.end());
}
struct Point {
  int i;
  Quad x;
};
struct Model {
  Pack p, r;
  int mode;
  Quad alpha{zero, 2 * M - A, F, 2 * A - 2 * M - F};
  Quad beta{2 * M - B, zero, G, 2 * B - 2 * M - G};
  Quad u{zero, H, J, V - H - J};
  Quad v{2 * M - V - W - H, zero, L, W - (2 * M - V - W - H) - L};
  Quad shift[3][4]{};
  int family[5]{};
  vector<Form> allowed[4], cap[4];
  vector<Cond> base;
  bool paired() const { return family[r[4][0]] == family[r[4][1]]; }
  // Membership of an actual point, without an occupancy assumption.
  void valid_point(const Point &z) {
    int j = z.i;
    Quad x = z.x, y = add(x, shift[1][j]), h = add(x, shift[2][j]);
    for (const auto &p0 : {x, y, h})
      for (Form f : p0)
        base.push_back({f, 0});
    if (j != 0)
      base.push_back({sum(x) + x[0] - 2 * M, 0});
    if (j != 1)
      base.push_back({sum(y) + y[1] - 2 * M, 0});
    for (auto f : allowed[j])
      base.push_back({cost(h, f) - 2 * M, 0});
  }
  void transfer(int a) {
    int i = r[4][a];
    Point z = image(4, {a, a ? beta : Quad{}});
    for (int j : I)
      if (i != j && family[i] == family[j]) {
        Perm s = compose(r[j], p[i]);
        valid_point(source(4, {j, perm(inv(s), z.x)}));
      }
  }
  void equation(Form f) {
    if (f == zero)
      return;
    base.push_back({f, 0});
    base.push_back({-f, 0});
  }
  Model(const Pack &pack, int k, int branch = -1) : p(pack), mode(k) {
    assert(k == 2 || k == 3);
    for (int i = 0; i < 5; i++) {
      r[i] = inv(p[i]);
      family[i] = i == 4 ? 2 : i < k ? 0 : 1;
      if (i < 4)
        assert(family[i] == p[i][i]);
    }
    shift[1][0] = alpha;
    shift[1][1] = sub({}, beta);
    shift[2][0] = u;
    shift[2][1] = sub(v, beta);
    for (int i : {2, 3}) {
      auto &a = shift[1][i];
      auto &b = shift[2][i];
      Form t = i == 2 ? U : A - B - U, l = i == 2 ? R : V + W - B - R;
      a[0] = t - A - alpha[i];
      a[1] = t + B + beta[i];
      a[5 - i] = -t - a[0] - a[1];
      b[0] = l - V - u[i];
      b[1] = l + B - W + beta[i] - v[i];
      b[5 - i] = -l - b[0] - b[1];
    }
    base = {{M, 1}, {A - M, 0}, {B - M, 0}, {2 * M - A, 0}, {2 * M - B, 0}, {2 * M - V - W, 0}};
    for (Quad w : {alpha, beta, u, v})
      for (Form f : w)
        if (f != zero)
          base.push_back({f, 0});
    for (int i : I)
      for (int j : I)
        if (i != j && family[i] == family[j]) {
          Perm s = compose(r[j], p[i]);
          Form mask{};
          mask[p[i][j]]++;
          mask[p[j][i]]++;
          cap[family[i]].push_back(mask);
          mask = {};
          mask[p[4][j]]++;
          mask[p[4][inv(s)[i]]]++;
          allowed[p[4][i]].push_back(mask);
        }
    for (int j : {0, 1}) {
      Quad d = j ? beta : Quad{};
      Quad w = add(d, shift[2][j]);
      for (Form f : allowed[j])
        base.push_back({cost(w, f) - 2 * M, 0});
    }
    if (paired()) {
      equation(V - W);
      if (branch == 0)
        equation(V - M);
      if (branch >= 10) {
        equation(V - M);
        equation(J - ((branch - 10) & 1) * M);
        equation(L - (((branch - 10) >> 1) & 1) * M);
      }
      if (branch == 1) {
        int i = r[4][0], j = r[4][1];
        Perm s = compose(p[4], compose(r[j], compose(p[i], r[4])));
        assert(s[0] == 1);
        for (int t : I)
          for (int f : I)
            if (t != f) {
              equation(shift[1][s[t]][s[f]] - shift[2][s[t]][s[f]] + shift[2][t][f]);
            }
        transfer(0);
        transfer(1);
      }
    } else if (mode == 2)
      base.push_back({2 * V + 2 * W - 3 * M, 0});
    else if (r[4][0] == 3)
      base.push_back({V + 3 * W - 3 * M, 0});
    else
      base.push_back({3 * V + W - 3 * M, 0});
    if (!paired() && branch >= 2) {
      int mask = branch - 2;
      for (int a : {0, 1})
        if (mode == 2 || r[4][a] != 3) {
          Form h = a ? W : V;
          if (mask & (1 << a)) {
            base.push_back({M - h, 1});
            transfer(a);
          } else
            base.push_back({h - M, 0});
        }
    }
    clean(base);
  }
  static Form cost(const Quad &x, const Form &mask) {
    Form t = 2 * sum(x);
    for (int i : I)
      if (mask[i])
        t = t + mask[i] * x[i];
    return t;
  }
  Point image(int k, const Point &t) const {
    return {r[k][t.i], perm(p[k], add(t.x, shift[family[k]][t.i]))};
  }
  Point source(int k, const Point &t) const {
    int j = p[k][t.i];
    return {j, sub(perm(r[k], t.x), shift[family[k]][j])};
  }
  Dict start() const {
    Dict d;
    d.add(M, true);
    for (auto h : base)
      d.add(h.f, h.kind);
    return d;
  }
};

struct Fact {
  int z = -1; // -1 unknown, 0,1,2 for occupancy 0, 1/2, 1
  Clause c;
  bool intrinsic = false;
};
struct Record {
  Point t;
  Fact h;
};
struct Query {
  Point t;
  int depth;
  bool again;
};
struct Board {
  const Model &m;
  Vec theta;
  int limit;
  map<Key, Record> facts;
  set<Key> seen;
  map<Key, vector<Query>> watched;
  deque<Query> todo;
  Clause conflict;
  explicit Board(const Model &m, Vec x, int limit = 4) : m(m), theta(x), limit(limit) {}
  Z dot(const Form &f) const { return eval(f, theta); }
  Key key(const Point &t) const { return {t.i, value(t.x, theta)}; }
  Fact known(const Point &t, const Key &k) const {
    auto it = facts.find(k);
    if (it == facts.end())
      return {};
    Fact h = it->second.h;
    // Same numeric point reached by a different expression. Only use the
    // saved value under the equalities that identify the expressions.
    for (int i : I) {
      Form f = t.x[i] - it->second.t.x[i];
      if (f != zero)
        h.c.push_back({f, 2});
    }
    return h;
  }
  bool clash(const Fact &a, const Fact &b) {
    conflict = a.c;
    append(conflict, b.c);
    return false;
  }
  bool put(const Point &t, Fact h, int depth) {
    Key k = key(t);
    Fact old = known(t, k);
    if (old.z >= 0 && h.z != old.z)
      return clash(old, h);
    if (old.z >= 0 && old.c.size() <= h.c.size())
      return true;
    facts[k] = {t, h};
    if (old.z >= 0)
      return true;
    if (depth < limit)
      for (int i = 0; i < 5; i++)
        todo.push_back({m.image(i, t), depth + 1, false});
    auto it = watched.find(k);
    if (it != watched.end())
      for (auto &q : it->second)
        todo.push_back(q);
    return true;
  }
  Fact intrinsic(const Point &t) const {
    int j = t.i;
    const Quad &x = t.x;
    Quad y = add(x, m.shift[1][j]), h = add(x, m.shift[2][j]);
    Form best{};
    Z least = 0;
    int score = INT_MAX;
    auto test = [&](Form f) {
      Z w = dot(f);
      if (w >= 0)
        return;
      int r = 0;
      for (int a : f)
        r += a != 0;
      if (r < score || (r == score && w < least)) {
        best = -f;
        least = w;
        score = r;
      }
    };
    for (int i : I) {
      test(x[i]);
      test(y[i]);
      test(h[i]);
    }
    if (j != 0)
      test(sum(x) + x[0] - 2 * M);
    if (j != 1)
      test(sum(y) + y[1] - 2 * M);
    for (Form mask : m.allowed[j])
      test(Model::cost(h, mask) - 2 * M);
    if (least < 0)
      return {0, {{best, 1}}, true};
    if (j < 2)
      for (Form mask : m.cap[j]) {
        const Quad &v = j == 0 ? x : y;
        Form f = 2 * M - Model::cost(v, mask);
        if (dot(f) > 0) {
          Fact g{2, {{f, 1}}, true};
          for (auto e : v)
            if (e != zero)
              g.c.push_back({e, 0});
          return g;
        }
      }
    return {};
  }
  bool examine(const Query &q) {
    Key k = key(q.t);
    for (Z x : k.second)
      if (x < 0)
        return true;
    if (!q.again && !seen.insert(k).second)
      return true;
    Point pts[5];
    Fact fs[5];
    int amount = 0, left = 0, last = -1, other = -1;
    for (int i = 0; i < 5; i++) {
      pts[i] = m.source(i, q.t);
      Fact g = intrinsic(pts[i]);
      Fact f = known(pts[i], key(pts[i]));
      if (g.z >= 0 && f.z >= 0 && f.z != g.z)
        return clash(f, g);
      fs[i] = (f.z < 0 || (g.z >= 0 && g.c.size() <= f.c.size())) ? g : f;
      if (fs[i].z < 0) {
        ++left;
        other = last;
        last = i;
      } else
        amount += fs[i].z;
    }
    if (amount >= 2) {
      // The sum is always at most one, including outside the mother.
      Clause positive;
      for (const Fact &h : fs)
        if (h.z > 0)
          append(positive, h.c);
      if (amount > 2) {
        conflict = std::move(positive);
        return false;
      }
      for (int i = 0; i < 5; i++)
        if (fs[i].z <= 0 && !fs[i].intrinsic)
          if (!put(pts[i], Fact{0, positive}, q.depth))
            return false;
    } else if (left <= 1 || (left == 2 && amount == 0 && key(pts[last]) == key(pts[other]))) {
      // On the nonnegative octant the sum is exactly one. With two
      // identical unknown terms and the rest zero their value is 1/2.
      Clause c;
      for (Form f : q.t.x)
        if (f != zero)
          c.push_back({f, 0});
      for (const auto &f : fs)
        append(c, f.c);
      if (left == 2)
        for (int i : I)
          c.push_back({pts[last].x[i] - pts[other].x[i], 2});
      clean(c);
      if (!left) {
        conflict = std::move(c);
        return false;
      }
      if (!put(pts[last], Fact{left == 2 ? 1 : 2 - amount, std::move(c)}, q.depth))
        return false;
    } else if (!q.again) {
      for (int i = 0; i < 5; i++)
        if (fs[i].z < 0)
          watched[key(pts[i])].push_back({q.t, q.depth, true});
    }
    return true;
  }
  void seed_more(int k) {
    vector<Form> vals{A, B, V, W, M, A - M, B - M, M - V, M - W, 2 * M - V - W, H, J, L};
    if (k >= 2) {
      for (int j : I)
        for (int t : I)
          if (j != t)
            for (int a = 1; a <= 2; a++) {
              Form f = m.shift[a][t][j];
              vals.push_back(dot(f) > 0 ? f : -f);
            }
    }
    set<Z> used;
    for (Form v : vals)
      if (dot(v) > 0 && used.insert(dot(v)).second) {
        for (int i : I)
          for (int j : I)
            if (i != j) {
              Quad w{};
              w[j] = v;
              todo.push_back({{i, w}, 0, false});
              if (k >= 2)
                for (int t : I)
                  if (t != i) {
                    Quad z = w;
                    z[t] = z[t] + M;
                    todo.push_back({{i, z}, 0, false});
                  }
            }
      }
    for (int i : I) {
      Quad xmin{};
      for (int j : I)
        if (j != i)
          for (int t : {1, 2}) {
            Form f = -m.shift[t][i][j];
            if (dot(f) > dot(xmin[j]))
              xmin[j] = f;
          }
      for (int t = 0; t < 5; t++)
        todo.push_back({m.image(t, {i, xmin}), 0, false});
    }
  }
  bool run(int stage = 2) {
    put({0, {}}, {2, {}}, 0);
    if (m.mode == 2)
      put({1, m.beta}, {2, {}}, 0);
    for (int i : I) {
      todo.push_back({{i, {}}, 0, false});
      if (stage)
        for (int j : I)
          if (j != i) {
            Quad w{};
            w[j] = M;
            todo.push_back({{i, w}, 0, false});
            if (stage >= 2)
              for (int k : I)
                if (k != i && k >= j) {
                  Quad t = w;
                  t[k] = t[k] + M;
                  todo.push_back({{i, t}, 0, false});
                }
          }
    }
    int extra = 0;
    while (seen.size() < 15000) {
      if (todo.empty()) {
        if (extra >= 2)
          break;
        seed_more(++extra);
        if (todo.empty())
          break;
      }
      Query q = todo.front();
      todo.pop_front();
      if (!examine(q)) {
        clean(conflict);
        for (auto [f, k] : conflict)
          assert(k == 2 ? dot(f) == 0 : dot(f) >= k);
        return true;
      }
    }
    return false;
  }
};
