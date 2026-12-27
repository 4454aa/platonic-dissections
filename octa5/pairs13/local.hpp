#pragma once
#include "group.hpp"
struct Constraint {
  int n = 0, v[13];
  void add(int x) {
    assert(n < 13);
    v[n++] = x;
  }
};
// Each constraint asks that exactly one variable be true. Each variable can
// occur in at most thirteen constraints, once for each placement. A search that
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
    int best = 33, h = -1;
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

// For the edge direction, compute the 48 one-hot constraints at each
// tested lattice site. If clipped, displace the corner perturbation
// slightly through just the (+++) facet.
struct Local {
  struct Site {
    int x[48], y[48];
  };
  vector<Site> sites;
  Exact sat;
  int budget;
  Local(int depth, int limit, bool clipped = false) : budget(limit) {
    map<Vec, int> index;
    auto inside = [&](Vec p) {
      return cone(p) && (!clipped || p[0] + p[1] + p[2] < 0);
    };
    auto number = [&](Vec p, int h) {
      return 48 * index.emplace(p, int(index.size())).first->second + h;
    };
    for (int d = 0; d <= depth; d++)
      for (int i = -d; i <= d; i++)
        for (int j = -d; j <= d; j++) {
          Vec p{-d, i, j};
          if ((d + i + j) % 2 || !inside(p))
            continue;
          Site w;
          for (int h = 0; h < 48; h++) {
            Vec q = add(p, dir[h], -1);
            w.x[h] = inside(add(p, dir[h])) ? number(p, h) : -1;
            w.y[h] = inside(q) ? number(q, h) : -1;
          }
          sites.push_back(w);
        }
    sat.resize(48 * sites.size(), 48 * index.size());
  }
  bool test(U A, U B, U X = 0, U Y = 0) {
    sat.reset();
    sat.cap = budget;
    if (X || Y)
      for (int h = 0; h < 48; h++) {
        int v = sites[0].x[h], w = sites[0].y[h];
        if (v >= 0 && !sat.put(v, (X >> h) & 1))
          return false;
        if (w >= 0 && !sat.put(w, (Y >> h) & 1))
          return false;
      }
    for (auto &w : sites)
      for (int h = 0; h < 48; h++) {
        int n = sat.len++;
        auto &q = sat.rows[n];
        q.n = 0;
        auto use = [&](U moves, int *vars) {
          for (U p = moves; p; p &= p - 1) {
            int v = vars[compose[inverse[bfirst(p)]][h]];
            if (v >= 0) {
              q.add(v);
              sat.occ[v].add(n);
            }
          }
        };
        use(A, w.x);
        use(B, w.y);
        if (!sat.one(n))
          return false;
      }
    return sat.dfs(0);
  }
};
