// A clause is a finite disjunction of conjunctions of linear weak inequalities.
// Splitting into alternatives is used only with exhaustive recursive checks.
#pragma once
#include "rotation.hpp"
using List = vector<Form>;
using Clause = vector<List>;
using Clauses = vector<Clause>;
using Perm = array<int, 4>;

struct Search {
  static constexpr int budget = 600;
  const Clauses &clauses;
  int calls = 0;
  vector<int> used;
  explicit Search(const Clauses &c) : clauses(c), used(c.size()) {}
  struct Try {
    int choice = -1;
    double score = 0;
  };
  bool prove(const Relax &lp) {
    if (++calls > budget)
      return false;
    Relax work = lp;
    if (work.impossible())
      return true;
    // Real arithmetic here merely chooses which disjunction to use next.
    array<double, n + 1> x{};
    x[n] = 1;
    for (auto &r : work.rows)
      if (r.id < n)
        x[r.id] = r.a[n];
    Try best;
    for (int c = 0; c < int(clauses.size()); ++c) {
      if (used[c])
        continue;
      auto &clause = clauses[c];
      double gap = 1e20;
      for (auto &list : clause) {
        double least = 0;
        for (auto &f : list) {
          double e = 0;
          for (int j = 0; j <= n; ++j)
            e += x[j] * double(f[j].hi) / double(scale);
          least = min(least, e);
        }
        gap = min(gap, -least);
        if (gap == 0)
          break;
      }
      if (gap > 1e-10 && gap / clause.size() > best.score)
        best = {c, gap / clause.size()};
    }
    if (best.choice < 0)
      return false;
    used[best.choice] = 1;
    for (const auto &v : clauses.at(best.choice)) {
      Relax child = lp;
      for (auto &f : v)
        child.add(f);
      if (!prove(child))
        return false;
    }
    used[best.choice] = 0;
    return true;
  }
};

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
Point perm(Perm p, const Point &x) { return {x[p[0]], x[p[1]], x[p[2]], x[p[3]]}; }

struct Marked {
  array<Perm, 4> p, r, move;
  Perm label, mate, other;
  explicit Marked(array<Perm, 4> pack) : p(pack) {
    for (int i : I) {
      auto q = p[i];
      sort(q.begin(), q.end());
      assert(q == I);
      r[i] = inv(p[i]);
      label[i] = p[i][i];
      assert(0 <= label[i] && label[i] < 2);
      other[i] = r[i][1 - label[i]];
    }
    for (int i : I) {
      int k = -1;
      for (int j : I)
        if (j != i && label[j] == label[i]) {
          assert(k < 0);
          k = j;
        }
      assert(k >= 0);
      mate[i] = k;
      move[i] = compose(r[k], p[i]);
    }
  }
};
struct Cover {
  const Marked &q;
  Tube d;
  Clauses clauses;
  Cover(const Marked &q, const Chart &g, Band lo, Band hi) : q(q), d(g, lo, hi) {}
  void actual(const Point &y, const Form &err, int a, Band w, bool transfer = true) {
    for (int i : I) {
      int j = q.mate[i], k = inv(q.move[i])[i];
      d.lp.add(2 * A - 2 * y[i] + y[j] + y[k] + 4 * err);
      clauses.push_back({{T - y[i] + err}, {A - d.half * T - y[q.other[i]] + err}});
      if (transfer) {
        // If all low coordinates are below t, the repeated anchor carries
        // this D point to another D point.
        Clause c;
        for (int u : I)
          if (u != i)
            c.push_back({y[u] - T + err});
        Point z = perm(inv(q.move[i]), y);
        Point x = e(0, A) + d.g.s * (z - W);
        Form delta = 2 * err + 2 * d.u * d.g.radius * A;
        List inside;
        for (auto &f : x)
          inside.push_back(f + delta);
        if (d.g.depth >= 6) {
          auto v = d.g.lower;
          Perm s = inv(q.move[i]);
          for (int j : I)
            v[j] = d.g.lower[s[j]] + d.g.r[s[j]][a] - d.g.r[s[j]][0] - d.g.lower[j];
          Point xlin = x + d.g.linear(d.g.ds, v);
          Form elin = 2 * err + d.g.radius * (14 * d.u * d.g.radius * A + (3 + 2 * d.u * w) * T);
          for (auto &f : xlin)
            inside.push_back(f + elin);
        }
        c.push_back(inside);
        clauses.push_back(std::move(c));
      }
    }
  }
  void cap(int a, int j, Band w, bool transfer = true) {
    auto [y, err] = d.image(a, j, w);
    d.inside(y, err);
    actual(y, err, a, w, transfer);
  }
};
