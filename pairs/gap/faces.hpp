#pragma once
#include "corners.hpp"

// At the barycentre of each face the inward normal offsets are 0,t^1_j,t^2_j.
// At a vanishingly small positive depth only their common minimum can occur.
struct Faces {
  using Matrix = array<Perm, 4>;
  const Model &m;
  map<Matrix, bool> cache;
  explicit Faces(const Model &m) : m(m) {}
  static bool impossible(const Matrix &c) {
    // Solve C f=1, f>=0 with existing nonnegative variables after homogenizing.
    const Quad vars{A, B, V, W};
    Dict d;
    d.add(M, true);
    for (int i : I) {
      Form v = -M;
      for (int j : I)
        v = v + c[i][j] * vars[j];
      d.add(v);
      d.add(-v);
    }
    return !d.feasible();
  }
  bool run(const Vec &x, Clause &out) {
    const Quad t[3] = {{}, {-A, B, U, A - B - U}, {-V, B - W, R, V + W - B - R}};
    Matrix c{};
    Clause conditions;
    for (int j : I) {
      Form lo{};
      for (auto &a : t)
        if (eval(a[j], x) < eval(lo, x))
          lo = a[j];
      for (int f = 0; f < 3; f++) {
        Form d = t[f][j] - lo;
        bool hit = eval(d, x) == 0;
        if (d != zero)
          conditions.push_back({d, hit ? 2 : 1});
        if (hit)
          for (int k = 0; k < 5; k++)
            if (m.family[k] == f)
              c[m.r[k][j]][j]++;
      }
    }
    if (!cache.count(c))
      cache.emplace(c, impossible(c));
    if (!cache.at(c))
      return false;
    clean(conditions);
    out = std::move(conditions);
    return true;
  }

  // Finite normal offsets beyond the first layer. The earliest offsets are
  // always tried first. Only a strict contradiction supplies a new clause.
  bool later(const Vec &x, Clause &out) const {
    using Wide = __int128;
    using Four = array<Wide, 4>;
    struct Delay {
      Form f;
      int row, col;
    };
    struct Event {
      Form f;
      Four rhs;
    };
    const Quad t[3] = {{}, {-A, B, U, A - B - U}, {-V, B - W, R, V + W - B - R}};
    Matrix c{}, adj{};
    vector<Delay> delays;
    Clause conditions;
    for (int j : I) {
      Form lo{};
      for (auto &a : t)
        if (eval(a[j], x) < eval(lo, x))
          lo = a[j];
      for (int k = 0; k < 5; k++) {
        Form d = t[m.family[k]][j] - lo;
        bool hit = eval(d, x) == 0;
        if (d != zero)
          conditions.push_back({d, hit ? 2 : 1});
        if (hit)
          c[m.r[k][j]][j]++;
        else
          delays.push_back({d, m.r[k][j], j});
      }
    }
    int det = 0;
    Perm p = I;
    do {
      int s = 1;
      for (int i : I)
        for (int j : I)
          if (i < j && p[i] > p[j])
            s = -s;
      int d = s;
      for (int i : I)
        d *= c[i][p[i]];
      det += d;
      for (int i : I) {
        int u = s;
        for (int j : I)
          if (j != i)
            u *= c[j][p[j]];
        adj[p[i]][i] += u;
      }
    } while (next_permutation(p.begin(), p.end()));
    if (!det)
      return false;
    if (det < 0) {
      det = -det;
      for (auto &row : adj)
        for (auto &a : row)
          a = -a;
    }
    assert(det <= 625);
    for (int i : I)
      for (int j : I) {
        assert(abs(adj[i][j]) <= 125);
        int s = 0;
        for (int k : I)
          s += adj[i][k] * c[k][j];
        assert(s == (i == j ? det : 0));
      }
    map<Z, Event> future;
    future[0] = {{}, {1, 1, 1, 1}};
    Wide scale = 1;
    Four total{};
    Form previous{};
    for (int n = 0; n < 8 && !future.empty(); n++) {
      auto it = future.begin();
      auto [f, rhs] = it->second;
      future.erase(it);
      if (n)
        conditions.push_back({f - previous, 1});
      previous = f;
      Four jump{};
      scale *= det;
      bool bad = false;
      for (int i : I) {
        for (int j : I)
          jump[i] += Wide(adj[i][j]) * rhs[j];
        total[i] = det * total[i] + jump[i];
        bad |= total[i] < 0 || total[i] > scale;
      }
      if (bad) {
        for (auto &[s, e] : future)
          conditions.push_back({e.f - f, 1});
        clean(conditions);
        out = std::move(conditions);
        return true;
      }
      for (auto &[s, e] : future)
        for (auto &u : e.rhs)
          u *= det;
      for (const Delay &d : delays)
        if (jump[d.col]) {
          Form v = f + d.f;
          auto [a, first] = future.emplace(eval(v, x), Event{v, {}});
          if (!first && a->second.f != v)
            conditions.push_back({a->second.f - v, 2});
          a->second.rhs[d.row] -= jump[d.col];
        }
    }
    return false;
  }
};
