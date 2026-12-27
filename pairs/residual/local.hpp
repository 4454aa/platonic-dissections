#pragma once
#include "rebuild.hpp"
struct Solve {
  const Setup &g;
  Relax base;
  Clauses all;
  int calls = 0;
  static constexpr int maxdepth = 120, budget = 400000;

  const Form E = Band::ratio(1, 8192) * A;
  const Form delta = 64 * E;

  Solve(const Setup &s) : g(s) {
    for (int j = 0; j < 7; j++)
      base.add(2 * A - axis(j));
    auto &v = g.lin;
    Form sum{};
    for (int i : I)
      if (g.active(i)) {
        for (int j : I)
          if (j != i)
            base.add(v.v[i][j] + 12 * E);
        sum = sum + sum4(v.v[i]);
        Form cost = 2 * sum4(v.v[i]) - 2 * A;
        int t = i ^ 1, k = compose(g.r[i], g.p[t])[i];
        base.add(cost + v.v[i][t] + v.v[i][k] + 36 * E);
        Clause c;
        for (int j : I)
          if (j != i)
            c.push_back({v.v[i][j] - A + 12 * E});
        auto need = [&](Perm p) {
          List l;
          for (int j : I)
            if (j != i)
              l.push_back(v.v[i][j] - v.v[p[i]][p[j]] + delta);
          return l;
        };
        c.push_back(need(compose(g.r[t], g.p[i])));
        all.push_back(c);
        c.clear();
        for (auto p : g.neg)
          c.push_back(need(p));
        all.push_back(c);
        for (int j : I)
          if (g.other[j] == i) {
            if (g.neg.size() == 2) {
              int key = g.label[0] == i ? 0 : 2;
              int dest = g.r[key][j];
              // For the first or last anchor pair it suffices to use 2/3
              // toward the index mapped by that pair to 2 or 3, respectively.
              bool whole = (dest != (key == 0 ? 2 : 3));
              auto S = g.source(g.image(SiteF{i, {}}, 4, v), j, v);
              S.x[g.p[j][j]] = Form{};
              List no;
              if (whole) {
                no = {14 * E - v.v[i][j], v.v[i][j] - g.u[j] + 24 * E};
              } else
                no = {Band::ratio(1, 3) * A + 14 * E - v.v[i][j]};
              all.push_back({{v.v[i][j] - A + 12 * E}, no, {g.cap(S) - 2 * A + 84 * E}});
            }
            for (int d : {0, 1, 2, 3, 4}) {
              Band z = Band::ratio(d, 8);
              auto S = g.source(g.image(SiteF{i, {}}, 4, v), j, v);
              S.x[g.p[j][j]] = S.x[g.p[j][j]] + z * A;
              all.push_back({{A - v.v[i][j] - z * A + 14 * E}, {g.cap(S) - 2 * A + 42 * E}});
            }
          }
      }
    base.add(2 * A + 32 * E - sum);
    Clause anchored;
    if (g.neg.size() == 4) {
      int a = g.label[0], b = g.label[2], c = -1, d = -1;
      for (int i : I)
        if (!g.active(i)) {
          if (c < 0)
            c = i;
          else
            d = i;
        }
      anchored.push_back({g.u[a] - g.u[b], g.u[b] - g.u[a], g.u[c] - g.u[d], g.u[d] - g.u[c]});
      vector<Perm> group = g.neg;
      for (auto p : g.neg)
        group.push_back(compose(p, g.neg[0]));
      sort(group.begin(), group.end());
      assert(group.size() == 8 && adjacent_find(group.begin(), group.end()) == group.end());
      for (int i : {a, b}) {
        for (auto r : group)
          if (!g.active(r[i])) {
            List l;
            for (int j : I)
              if (i != j)
                l.push_back(v.v[i][j] - v.v[r[i]][r[j]] + delta);
            anchored.push_back(l);
          }
      }
      all.push_back(anchored);
    }
    Clause outside;
    for (int i : I)
      if (!g.active(i))
        for (int j : I)
          if (j != i)
            outside.push_back({12 * E - v.v[i][j]});
    all.push_back(outside);
    if (g.neg.size() == 2) {
      int a = g.label[0], b = g.label[2];
      Clause choices;
      for (auto p : g.neg) {
        auto q = inv(p);
        if (g.active(p[a]) || g.active(q[b]))
          continue;
        List req;
        Clause use{{}};
        for (int i : {a, b}) {
          auto u = i == a ? p : q;
          for (int j : I)
            if (j != i)
              req.push_back(v.v[i][j] - v.v[u[i]][u[j]] + delta);
          if (u != compose(g.r[i ^ 1], g.p[i])) {
            Clause more;
            for (int j : I)
              if (j != i)
                for (auto l : use) {
                  l.push_back(v.v[i][j] - A + 12 * E);
                  more.push_back(l);
                }
            use = more;
          }
        }
        for (auto l : use) {
          l.insert(l.end(), req.begin(), req.end());
          choices.push_back(l);
        }
      }
      all.push_back(choices);
    }
  }
  int choose(const Theta &t) const {
    double score = 0;
    int best = -1;
    for (int i = 0; i < int(all.size()); i++) {
      auto &c = all[i];
      double gap = 1e10;
      for (auto &l : c) {
        double worst = 0;
        for (auto &f : l)
          worst = max(worst, -val(f, t));
        gap = min(gap, worst);
        if (gap < score * c.size())
          break;
      }
      if (gap > 1e-6 && gap > score * c.size()) {
        score = gap / c.size();
        best = i;
      }
    }
    return best;
  }
  static Theta extract(const Relax &lp) {
    Theta t{};
    t[n] = 1;
    for (auto &r : lp.rows)
      if (r.id < n)
        t[r.id] = r.a[n];
    return t;
  }
  bool prove(const Relax &lp, int d = 0) {
    if (++calls > budget || d > maxdepth)
      return false;
    Relax r = lp;
    if (r.impossible())
      return true;
    Theta t = extract(r);
    for (double a : t)
      if (!(a >= -.001 && a <= 2.001))
        return false;
    int found = choose(t);
    if (found < 0) {
      for (int kind : {1, 2, 3}) {
        Board b(g, t, 3 * kind, .018);
        if (!b.run(kind))
          continue;
        Rebuild proof(g, t);
        if (proof.conflict(b)) {
          // Keep only exact rows. A row may be dropped when it follows
          // from the base and the other retained rows.
          List fresh;
          for (auto &f : proof.rows) {
            Relax q = base;
            q.add(-f);
            if (q.impossible())
              continue;
            bool seen = false;
            for (auto &h : fresh) {
              bool same = true;
              for (int j = 0; j < 8; j++)
                same &= f[j].lo == h[j].lo;
              seen |= same;
            }
            if (!seen)
              fresh.push_back(f);
          }
          sort(fresh.begin(), fresh.end(), [&](auto &f, auto &h) { return val(f, t) < val(h, t); });
          for (int i = int(fresh.size()) - 1; i >= 0; i--) {
            Relax q = base;
            for (int j = 0; j < int(fresh.size()); j++)
              q.add(j == i ? -fresh[j] : fresh[j]);
            if (q.impossible())
              fresh.erase(fresh.begin() + i);
          }
          Clause c;
          for (auto &f : fresh)
            c.push_back({-f});
          found = all.size();
          all.push_back(c);
          break;
        }
      }
      if (found < 0)
        return false;
    }
    Clause c = all[found];
    Relax q = lp;
    for (auto &l : c) {
      Relax branch = q;
      for (auto &f : l)
        branch.add(f);
      if (!prove(branch, d + 1))
        return false;
      if (l.size() == 1)
        q.add(-l[0]);
    }
    return true;
  }
};
