#pragma once
#include "../../hinge/rotation.hpp"
#include <iomanip>
#include <map>
using Block = vector<A>;
V inv(V x) {
  V y;
  for (int i : all)
    y[x[i]] = i;
  return y;
}
V comp(V x, V y) {
  for (int &i : y)
    i = x[i];
  return y;
}
struct Pairing {
  int index;
  V pull[4], sig[4], shift[4];
  int other[4], mate[4], back[4];
  Z arm[2][4]{};
  int u[2], v[2];
  vector<V> neg;
  void load(int k) {
    assert(k == 17 || k == 29 || k == 41);
    index = k;
    string s = k == 17   ? "0123 2031 0213 2301"
               : k == 29 ? "0123 1032 0213 3021"
                         : "0123 2031 0312 3201";
    for (int i : all) {
      for (int j : all)
        pull[i][j] = s[5 * i + j] - '0';
      V copy = pull[i];
      sort(copy.begin(), copy.end());
      assert(copy == all);
      sig[i] = inv(pull[i]);
      other[i] = sig[i][1 - i / 2];
      mate[i] = i ^ 1;
      assert(pull[i][i] == i / 2);
    }
    for (int i : all) {
      shift[i] = comp(sig[i ^ 1], pull[i]);
      back[i] = inv(shift[i])[i];
    }
    for (int i : {0, 1}) {
      u[i] = pull[2 * i][2 * i + 1];
      v[i] = pull[2 * i + 1][2 * i];
      for (int j : all)
        if (j != i) {
          int d = 2 + (j == u[i]) + (j == v[i]);
          if (index == 41 || (index == 17 && sig[2 * i][j] != i + 2))
            d = 2;
          arm[i][j] = (2 * scale) / d;
        }
    }
    vector<V> grp{all};
    map<V, int> sign{{all, 1}};
    neg.clear();
    for (unsigned i = 0; i < grp.size(); i++)
      for (int j : {0, 2}) {
        V p = comp(shift[j], grp[i]);
        int c = -sign.at(grp[i]);
        if (!sign.count(p)) {
          sign[p] = c;
          grp.push_back(p);
          if (c < 0)
            neg.push_back(p);
        } else
          assert(sign[p] == c);
      }
    assert(int(neg.size()) == (index == 29 ? 4 : 2));
  }
};
struct Stats {
  Z boxes{}, basic{}, split{}, probe{}, leaves{}, local{}, open{}, branches{}, visits{}, cuts{},
      timeout{}, early{};
};
Stats stats[32];
constexpr int mode = 4, maxdepth = 24, budget0 = 250;
struct Problem : Rotation, Pairing, LP {
  static constexpr double pathgap = 1.e-10;
  struct Clause {
    vector<Block> b;
    bool chosen = false;
  };
  Clause row[500];
  int nr, budget, why;
  Basis result;
  Ball Y[4];
  Stats *st;
#include "../../braid/robust.hpp"
#include "../../hinge/tight.hpp"
#include "path.hpp"
  Clause &clause() {
    assert(nr < 500);
    auto &c = row[nr++];
    c.chosen = false;
    c.b.clear();
    return c;
  }
  void put(const Block &b) {
    for (auto &f : b)
      add(f);
  }
  void positive(Block &b, const Ball &y) {
    for (auto &f : y.x)
      b.push_back(f + y.tol);
  }
  void cap(Block &b, const Ball &y) {
    for (int i : all)
      b.push_back(2 * one - 2 * y.x[i] + y.x[mate[i]] + y.x[back[i]] + 4 * y.tol);
  }
  A clear(const Ball &y, int i) {
    int a = 1 - i / 2;
    P x = act(y.x - position(i, eta), pull[i]);
    return 2 * one - 2 * eta - 2 * x[a] + x[u[a]] + x[v[a]] + 4 * y.tol;
  }
  V nearest{};
  bool local(Z rho) {
    if (dr + 4 >= rho)
      return false;
    Wide rem = 2 * Wide(rho - dr - 4) * (rho - dr - 4);
    V used{};
    for (int i : all) {
      int k = max_element(R[i].begin(), R[i].end()) - R[i].begin();
      if (used[k]++)
        return false;
      nearest[k] = i;
      for (int j : all) {
        Z v = R[i][j] - (j == k ? scale : 0);
        rem -= Wide(v) * v;
      }
    }
    return rem >= 0;
  }
  // Nonzero vector shared by the two vertex cones. These auxiliary
  // nonnegative weights are independent of the seven main parameters.
  bool cone(V p) {
    int mark = n;
    A s{};
    for (int i : {0, 2, 3})
      s = s + var(1 + i);
    add(s - one);
    add(one - s);
    for (int j : {1, 2, 3}) {
      A f{};
      for (int i : {0, 2, 3}) {
        Wide d = 0;
        for (int k : all)
          d += Wide(R[k][j]) * (R[p[k]][i] - R[p[k]][1]);
        f[i + 1] = 3 * dr + rounding - Z(d / scale);
      }
      add(f);
    }
    Basis a;
    bool ok = LP::possible(a, mark);
    n = mark;
    return ok;
  }
  void test(const Ball &y, bool endpoint = false) {
    vector<Block> moves;
    for (auto p : neg) {
      Ball z{act(y.x, p), y.tol};
      Block b;
      positive(b, h(z, true));
      cap(b, z);
      moves.push_back(b);
    }
    if (!endpoint || index == 29)
      clause().b = moves;
    for (int i : all) {
      clause().b = {{eta - y.x[i] + y.tol}, {clear(y, i)}};
      Clause &c = clause();
      for (int j : all)
        if (j != i)
          c.b.push_back({y.x[j] + y.tol - eta});
      int p = find(neg.begin(), neg.end(), shift[i]) - neg.begin();
      c.b.push_back(moves.at(p));
    }
  }
  void crossing(int a, int j, const Ball &y) {
    for (int i : all) {
      Z lower = R[i][j] - R[i][a] - coarse;
      if (lower < scale / 2)
        continue;
      int t = 1 - i / 2, f = other[i], r = sig[i][u[t]], s = sig[i][v[t]];
      Z cc = -2 * (R[f][j] - R[f][a]) + (R[r][j] - R[r][a]) + (R[s][j] - R[s][a]) + 4 * coarse;
      Z beta = max<Z>(0, (cc * 128 + lower - 1) / lower);
      auto z = Y[a];
      A cost = clear(z, i);
      Block weak{eta - y.x[i] + y.tol};
      if (arm[a][j] == scale) {
        Ball d = turn(position(j) - position(a));
        weak.push_back(one - d.x[i] + d.tol);
      }
      clause().b = {
          {z.x[i] + z.tol - eta, cost}, weak, {128 * cost + beta * (eta - z.x[i] + z.tol)}};
    }
  }
  void opposite(int group) {
    for (int a : {0, 1})
      for (int i : all) {
        Clause &c = clause();
        for (int j : all)
          if (j != i)
            c.b.push_back({Y[a].x[j] + Y[a].tol - eta});
        V p = a == 0 ? shift[i] : inv(shift[i]);
        int idx = find(neg.begin(), neg.end(), p) - neg.begin();
        assert(idx < int(neg.size()));
        if ((group >> idx) & 1) {
          Block b;
          auto z = Y[1 - a];
          Ball t{act(z.x, inv(shift[i])), z.tol};
          positive(b, h(t, true));
          cap(b, t);
          c.b.push_back(b);
        }
      }
    for (int i : all)
      for (int j : all)
        if (shift[i] == shift[j]) {
          Clause &c = clause();
          for (int k : all)
            if (k != i)
              c.b.push_back({Y[0].x[k] - eta});
          for (int k : all)
            if (k != j)
              c.b.push_back({Y[1].x[k] + Y[1].tol - eta});
        }
  }
  void doublecheck() {
    for (int i : all)
      for (int a : {0, 1}) {
        int j = i ^ 1, b = 1 - a;
        bool best = true;
        for (int k : all)
          if (k != a && R[i][k] + coarse >= R[i][a])
            best = false;
        for (int k : all)
          if (k != b && R[j][k] + coarse >= R[j][b])
            best = false;
        if (!best)
          continue;
        Clause &c = clause();
        for (int k : all) {
          if (k != i)
            c.b.push_back({Y[a].x[k] + Y[a].tol - eta});
          if (k != j)
            c.b.push_back({Y[b].x[k] + Y[b].tol - eta});
        }
        if (shift[i] == shift[j]) {
          Block q;
          for (int l : {0, 2})
            for (int k : all) {
              A cost = Y[l].x[k] - Y[l + 1].x[shift[i][k]], err = Y[l].tol + Y[l + 1].tol;
              q.push_back(err - cost);
              q.push_back(err + cost);
            }
          c.b.push_back(q);
        }
      }
  }
  void shared(const Ball &y) {
    Clause &c = clause();
    for (int i : all) {
      Ball x{act(y.x - position(i, eta), pull[i]), y.tol};
      Ball z = h(x);
      Block b{y.x[i] + y.tol - eta};
      positive(b, z);
      cap(b, z);
      c.b.push_back(b);
    }
  }
  // The two cumulative volume identities are in orbit.md (section 4).
  void third() {
    auto &c = clause();
    if (index == 29)
      c.b.push_back({64 * eta - one});
    int s = index == 29 ? 64 : 2;
    int t = index == 29 ? 64 : 3;
    for (int j : {2, 3}) {
      Block b;
      for (int i : all) {
        Z top = *max_element(R[i].begin(), R[i].end());
        A w = mul(eta, top - R[i][j] + coarse);
        b.push_back(Y[j].x[i] + Y[j].tol + s * w);
      }
      c.b.push_back(b);
    }
    for (int skip : all) {
      Block b;
      for (int j : all)
        if (j != skip) {
          Ball u = h({position(j, one + eta), {}}, true);
          for (int i : all) {
            Z top = R[j][i];
            for (int k : all)
              top = max(top, R[k][i]);
            A w = mul(eta, top - R[j][i] + coarse);
            b.push_back(u.x[i] + u.tol + t * w);
          }
        }
      c.b.push_back(b);
    }
  }
  bool start(int depth) {
    st = &stats[depth];
    nr = 0;
    reset();
    precise = true;
    if (local(scale / 8192)) {
      st->local++;
      return false;
    }
    int group = 0;
    if (index != 29) {
      for (int k = 0; k < 2; k++)
        if (cone(neg[k]))
          group |= 1 << k;
      if (!group) {
        st->early++;
        return false;
      }
    }
    for (int j : {5, 6, 7})
      add(2 * one - var(j));
    add(eta);
    add(cn(scale / 2) - eta);
    Y[0] = {Wvar, {}};
    for (int j : {1, 2, 3})
      Y[j] = h({position(j), {}});
    Block b;
    for (int i : all) {
      Z top = *max_element(R[i].begin(), R[i].end());
      add(14 * (Wvar[i] + cn(top - R[i][0] + coarse)) - one - eta);
      A a = eta - Wvar[i], z = eta - Y[1].x[i] + Y[1].tol;
      if (R[i][1] - R[i][0] > coarse)
        add(a);
      else if (R[i][0] - R[i][1] > coarse)
        add(z);
      else
        clause().b = {{a}, {z}};
    }
    positive(b, Y[1]);
    cap(b, Y[0]);
    cap(b, Y[1]);
    Ball arms[2][4];
    for (int a : {0, 1})
      for (int j : all)
        if (a != j) {
          A d = mul(eta, arm[a][j]);
          Ball y = h({position(a, one - d) + position(j, d), {}});
          arms[a][j] = y;
          positive(b, y);
          cap(b, y);
        }
    put(b);
    // The geometric estimate in near.md (section 2) uses the larger
    // neighborhood. Narrower boxes are handled by the separate local check.
    if (local(scale / 4096))
      for (int k : all) {
        Ball c = turn(position(k));
        for (int i : all) {
          A d = c.x[i] - (nearest[k] == i ? one : A{});
          add(24 * eta + d + c.tol);
          add(24 * eta - d + c.tol);
        }
      }
    Basis a;
    if (!possible(a)) {
      st->basic++;
      return false;
    }
    int mark = n;
    if (index != 29) {
      auto &c = clause();
      for (int k = 0; k < 2; k++)
        if ((group >> k) & 1) {
          V p = neg[k], q = inv(p);
          Block t;
          positive(t, h({act(Y[0].x, p), Y[0].tol}, true));
          positive(t, h({act(Y[1].x, q), Y[1].tol}, true));
          c.b.push_back(t);
        }
      if (c.b.size() == 1) {
        put(c.b[0]);
        nr--;
      }
    }
    auto &out = clause();
    for (int i : all)
      for (int j : {2, 3})
        out.b.push_back({Y[j].tol - Y[j].x[i]});
    third();
    Block mid;
    A rho = one - 3 * eta;
    for (int i : all) {
      P y{eta, eta, eta, eta};
      y[i] = y[i] + rho;
      positive(mid, h({y, {}}, true));
    }
    clause().b = {{rho}, mid};
    if (!possible(a, mark)) {
      st->basic++;
      return false;
    }
    st->probe++;
    if (index != 29)
      opposite(group);
    else
      doublecheck();
    for (int i : {0, 1}) {
      test(Y[i], true);
      shared(Y[i]);
      for (int j : all)
        if (i != j) {
          crossing(i, j, arms[i][j]);
          test(arms[i][j]);
          A step = mul(eta, scale / 4);
          test(h({position(i, one - step) + position(j, step), {}}));
        }
    }
    budget = depth < 16 ? budget0 : 3 * budget0;
    return walk(a, 0);
  }
  bool walk(Basis a, int depth) {
    st->branches++;
    if (--budget < 0 || n > 1500 || depth > 64) {
      result = a;
      why = 1;
      return true;
    }
    int choice = -1;
    double best = 1.e-10;
    for (int t = 0; t < nr; t++)
      if (!row[t].chosen) {
        auto &c = row[t].b;
        double score = 1e30;
        for (auto &b : c) {
          double gap = 0;
          for (auto &f : b)
            gap = max(gap, -value(f, a));
          score = min(score, gap);
          if (score <= best * c.size())
            break;
        }
        if (score > best * c.size()) {
          best = score / c.size();
          choice = t;
        }
      }
    int mark = n;
    if (choice >= 0) {
      row[choice].chosen = true;
      for (auto &b : row[choice].b) {
        put(b);
        Basis c = a;
        if (possible(c, mark) && walk(c, depth + 1))
          return true;
        n = mark;
      }
      row[choice].chosen = false;
      return false;
    }
    if (mode) {
      st->visits++;
      frame.choose(a, *this);
      Cut c;
      if (try_conflict(a, c, mode)) {
        st->cuts++;
        for (int i = 0; i < c.used; i++) {
          add(c.acts[i]);
          Basis v = a;
          if (possible(v, mark) && walk(v, depth + 1))
            return true;
          n = mark;
        }
        return false;
      }
    }
    result = a;
    why = 0;
    return true;
  }
};
