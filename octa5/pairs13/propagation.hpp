// Arc consistency. x,y are allowed outgoing and incoming labels.
// a,b are required labels. A site outside the octahedron can use the empty
// state.
#pragma once
#include "group.hpp"
struct Point {
  Trio z{};
  bool operator<(const Point &p) const { return z < p.z; }
  Point shift(const Point &a, int n = 1) const {
    Point p;
    for (int i = 0; i < 3; i++)
      p.z[i] = add(z[i], a.z[i], n);
    return p;
  }
};
struct Domain {
  bool forced = false;
  U x = 0, y = 0, a = 0, b = 0;
};
struct Node {
  int out[48], in[48], depth = 0;
  Domain base;
};
struct Geometry {
  Point v, t[48];
  vector<Node> nodes;
  vector<Point> list;
  bool possible(const Point &p) const {
    for (int a : {-1, 1})
      for (int b : {-1, 1}) {
        bool neg = false, pos = false;
        for (Vec x : p.z) {
          int k = x[0] + a * x[1] + b * x[2];
          neg |= k < 0;
          pos |= k > 0;
        }
        if (!neg && pos)
          return false;
      }
    return true;
  }
  bool forced(const Point &p) const {
    for (int i = 0; i < 3; i++) {
      Vec q = p.z[i], s = v.z[i];
      int r = abs(q[1]) + abs(q[2]);
      if (q[0] + r > 0 || -q[0] + r > s[0] + s[1] + s[2])
        return false;
    }
    return true;
  }
  Geometry(Point V, int depth, int lim = 0) : v(V) {
    for (int j = 0; j < 48; j++)
      for (int i = 0; i < 3; i++)
        t[j].z[i] = action(inverse[j], v.z[i]);
    map<Point, int> M;
    auto push = [&](Point p, int d) {
      if (M.count(p) || !possible(p))
        return;
      if (lim > 0) {
        int a = 0, b = 0;
        for (int i = 0; i < 3; i++) {
          a += -p.z[i][0];
          b += v.z[i][0];
        }
        if (100 * a > lim * b)
          return;
      }

      M[p] = list.size();
      list.push_back(p);
      nodes.emplace_back();
      Node &n = nodes.back();
      n.depth = d;
      n.base.forced = forced(p);
    };
    push(Point(), 0);
    for (int j = 0; j < int(list.size()); j++) {
      Point p = list[j];
      int d = nodes[j].depth;
      if (d == depth)
        break;
      for (auto &u : t)
        push(p.shift(u), d + 1);
    }

    for (int j = 0; j < int(list.size()); j++) {
      Node &n = nodes[j];
      Point p = list[j];
      for (int i = 0; i < 48; i++) {
        Point a = p.shift(t[i]), b = p.shift(t[i], -1);
        if (possible(a))
          n.base.x |= b1(i);
        if (possible(b))
          n.base.y |= b1(i);
        auto ia = M.find(a), ib = M.find(b);
        n.out[i] = (ia == M.end() ? -1 : ia->second);
        n.in[i] = (ib == M.end() ? -1 : ib->second);
      }
    }
  }
};
template <class Rules> bool test(const Geometry &g, Rules &rules) {
  int n = g.list.size();
  vector<Domain> d(n);
  vector<int> Q;
  vector<bool> todo(n, false);
  auto push = [&](int i) {
    if (i >= 0 && !todo[i]) {
      Q.push_back(i);
      todo[i] = true;
    }
  };
  for (int i = n - 1; i >= 0; i--) {
    d[i] = g.nodes[i].base;
    push(i);
  }
  while (!Q.empty()) {
    int i = Q.back();
    Q.pop_back();
    todo[i] = false;
    auto &w = d[i];
    auto before = w;
    if (!rules.apply(w))
      return false;
    auto &e = g.nodes[i];
    for (U p = w.x ^ before.x; p; p &= p - 1) {
      int h = bfirst(p), j = e.out[h];
      if (j < 0)
        continue;
      d[j].y &= ~b1(h);
      push(j);
    }
    for (U p = w.y ^ before.y; p; p &= p - 1) {
      int h = bfirst(p), j = e.in[h];
      if (j < 0)
        continue;
      d[j].x &= ~b1(h);
      push(j);
    }
    for (U p = w.a ^ before.a; p; p &= p - 1) {
      int h = bfirst(p), j = e.out[h];
      if (j < 0)
        continue;
      d[j].b |= b1(h);
      push(j);
    }
    for (U p = w.b ^ before.b; p; p &= p - 1) {
      int h = bfirst(p), j = e.in[h];
      if (j < 0)
        continue;
      d[j].a |= b1(h);
      push(j);
    }
  }
  return true;
}

// Local states for 7 + 6
struct Pattern76 {
  U A, B, s[48], r[48], sa[48] = {}, sb[48] = {}, same[48] = {};
  vector<U> act[48];
  vector<U> Ytypes;
  unordered_map<U, pair<U, U>> cache;
  Pattern76(U a, U b) : A(a), B(b) {
    for (int h = 0; h < 48; h++) {
      s[h] = right(A, h);
      r[h] = right(B, h);
      for (U p = s[h]; p; p &= p - 1)
        sa[bfirst(p)] |= b1(h);
      for (U p = r[h]; p; p &= p - 1)
        sb[bfirst(p)] |= b1(h);
    }
    for (int h = 0; h < 48; h++)
      for (int j = 0; j < 48; j++)
        if (r[h] == r[j])
          same[h] |= b1(j);
    auto rec = [&](auto self, U rem, U X) -> void {
      if (!rem) {
        for (int i = 0; i < 48; i++)
          act[i].push_back(right(X, i));
        return;
      }
      for (U p = sa[bfirst(rem)]; p; p &= p - 1) {
        int i = bfirst(p);
        if (!(s[i] & ~rem))
          self(self, rem ^ s[i], X | b1(i));
      }
    };
    rec(rec, ALL ^ B, 0);
    auto yrec = [&](auto self, U rem, U Y) -> void {
      if (!rem) {
        Ytypes.push_back(Y);
        return;
      }
      for (U p = sb[bfirst(rem)]; p;) {
        int i = bfirst(p);
        p &= ~same[i];
        if (!(r[i] & ~rem))
          self(self, rem ^ r[i], Y | b1(i));
      }
    };
    yrec(yrec, ALL, 0);
  }
  pair<U, U> sink(U y, U b) {
    if (pop(y) < 8 || pop(b) > 8)
      return {0, 0};
    if (!b) {
      auto it = cache.find(y);
      if (it != cache.end())
        return it->second;
    }
    U can = 0, must = ALL;
    for (U Y : Ytypes) {
      U c = 0, m = 0;
      bool any = true;
      for (U p = Y; p; p &= p - 1) {
        U z = same[bfirst(p)] & y;
        if (z & b)
          z &= b;
        if (!z || pop(z & b) > 1) {
          any = false;
          break;
        }
        c |= z;
        if (!(z & (z - 1)))
          m |= z;
      }
      if (any && !(b & ~c)) {
        can |= c;
        must &= m;
      }
      if (can == y && must == b)
        break;
    }
    if (!b)
      cache[y] = {can, must};
    return {can, must};
  }
  bool apply(Domain &w) {
    if ((w.a & ~w.x) || (w.b & ~w.y))
      return false;
    bool forced = w.forced || w.a || w.b;
    U x = 0, y = 0, a = forced ? ALL : 0, b = a;
    if (!w.a) {
      auto [s, t] = sink(w.y, w.b);
      if (s) {
        a = 0;
        b &= t;
        y = s;
      }
    }
    if (pop(w.a) <= 6 && pop(w.b) < 2) {
      for (U p = w.b ? w.b : w.y; p; p &= p - 1) {
        int h = bfirst(p);
        for (U q : act[h]) {
          if ((q & ~w.x) || (w.a & ~q))
            continue;
          x |= q;
          y |= b1(h);
          a &= q;
          b &= b1(h);
          if (x == w.x && y == w.y && a == w.a && b == w.b)
            return true;
        }
      }
    }
    if (!y) {
      if (forced)
        return false;
      a = b = 0;
    }
    w.x = x;
    w.y = y;
    w.a = a;
    w.b = b;
    return true;
  }
};

// Local states for 12 + 1
struct Pattern121 {
  U A, B, s[48], cover[48] = {}, adj[48] = {};

  Pattern121(U a, U b) : A(a), B(b) {
    for (int h = 0; h < 48; h++) {
      s[h] = right(A, h);
      for (U p = s[h]; p; p &= p - 1)
        cover[bfirst(p)] |= b1(h);
    }
    U R = 0;
    for (int i = 0; i < 48; i++)
      if (!(A & s[i]))
        R |= b1(i);
    for (int i = 0; i < 48; i++)
      adj[i] = right(R, i);
  }
  bool apply(Domain &w) {
    if ((w.a & ~w.x) || (w.b & ~w.y))
      return false;
    bool forced = w.forced || w.a || w.b;
    U x = 0, y = 0, a = forced ? ALL : 0, b = a;
    U cand = w.x, mask = 0;
    bool ok = false;
    for (U t = w.b; t; t &= t - 1)
      cand &= ~cover[bfirst(t)];
    for (U t = w.a; t; t &= t - 1) {
      int h = bfirst(t);
      if (!(cand & b1(h)))
        return false;
      cand &= adj[h];
      mask |= s[h];
    }
    auto rec = [&](auto self, U X, U occupied, U more) -> void {
      U miss = ALL & ~(w.y | occupied);
      if (!miss) {
        ok = true;
        x |= X | more;
        y |= ALL ^ occupied;
        if (forced) {
          a &= X;
          b &= ~occupied;
          for (U z = more; z; z &= z - 1)
            b &= ~s[bfirst(z)];
        }
        return;
      }
      if (!more)
        return;
      int best = 49, j = -1;
      for (U t = miss; t; t &= t - 1) {
        int i = bfirst(t);
        int n = pop(cover[i] & more);
        if (!n)
          return;
        if (n < best) {
          best = n;
          j = i;
          if (n == 1)
            break;
        }
      }
      for (U t = more & cover[j]; t; t &= t - 1) {
        int h = bfirst(t);
        self(self, X | b1(h), occupied | s[h], more & adj[h]);
        if (x == w.x && y == w.y && a == w.a && b == w.b)
          break;
      }
    };
    rec(rec, w.a, mask, cand);
    if (!ok) {
      if (forced)
        return false;
      a = b = 0;
    }
    w.x = x;
    w.y = y;
    w.a = a;
    w.b = b;
    return true;
  }
};

// Local states for 11 + 2
struct Pattern112 {
  U A, B;
  int r, order;

  struct State {
    U X, T, W;
  };
  vector<State> states;
  U rotate(U p) { return left(r, p); }
  Pattern112(U a, U b) : A(a), B(b) {
    r = bfirst(B & ~1);
    order = 1;
    for (int q = r; q; q = compose[r][q])
      order++;
    U s[48], ad[48], R = 0;
    for (int i = 0; i < 48; i++) {
      s[i] = right(A, i);
      if (!(s[i] & A))
        R |= b1(i);
    }
    for (int i = 0; i < 48; i++)
      ad[i] = right(R, i);
    if (order % 2 == 0)
      states.push_back({0, ALL, 0});
    auto add = [&](U X, U occ) {
      U Y = ALL ^ occ, U0 = Y;
      for (int i = 1; i < order; i++)
        U0 &= rotate(U0);
      if (U0 && order % 2)
        return;
      U p = Y ^ U0, W = 0;
      while (p) {
        U a = p & ~rotate(p);
        if (!a || (rotate(a) & ~p))
          return;
        W |= a;
        p ^= a | rotate(a);
      }
      for (U q = X; q; q &= q - 1)
        if (right(X, inverse[bfirst(q)]) < X)
          return;
      for (int j = 0; j < 48; j++)
        states.push_back({right(X, j), right(U0, j), right(W, j)});
    };
    for (U p = R; p; p &= p - 1) {
      int i = bfirst(p);
      add(1 | b1(i), A | s[i]);
      for (U q = (p & (p - 1)) & ad[i]; q; q &= q - 1) {
        int j = bfirst(q);
        for (U t = (q & (q - 1)) & ad[j]; t; t &= t - 1) {
          int k = bfirst(t);
          add(1 | b1(i) | b1(j) | b1(k), A | s[i] | s[j] | s[k]);
        }
      }
    }
  }
  bool apply(Domain &w) {
    if ((w.a & ~w.x) || (w.b & ~w.y))
      return false;
    bool forced = w.forced || w.a || w.b;
    U x = 0, y = 0, a = forced ? ALL : 0, b = a;
    U ys = w.y & ~rotate(w.b);
    for (int i = 2; i < order; i += 2)
      ys &= rotate(rotate(ys));
    U cover = ys | rotate(ys), sure = ys & ~rotate(ys);
    bool ok = false;
    for (auto [X, T, W] : states) {
      if ((X & ~w.x) || (w.a & ~X))
        continue;
      if ((T & ~cover) || (W & ~w.y) || (w.b & ~(W | (ys & T))))
        continue;
      ok = true;
      x |= X;
      y |= W | (ys & T);
      if (forced) {
        a &= X;
        b &= W | (sure & T);
      }
      if (x == w.x && y == w.y && a == w.a && b == w.b)
        break;
    }
    if (!ok) {
      if (forced)
        return false;
      a = b = 0;
    }
    w.x = x;
    w.y = y;
    w.a = a;
    w.b = b;
    return true;
  }
};
Point face(int mask) {
  Point v;
  for (int i = 0; i < 3; i++)
    if (mask & (1 << i))
      v.z[i] = RAYS[i];
  return v;
}

void anchor(Geometry &g, U X, U Y) {
  auto &z = g.nodes[0];
  z.base = {true, X, Y, X, Y};
  for (int h = 0; h < 48; h++) {
    int j = z.out[h];
    if (j >= 0) {
      auto &w = g.nodes[j].base;
      if (X & b1(h))
        w.b |= b1(h);
      else
        w.y &= ~b1(h);
    }
    int k = z.in[h];
    if (k >= 0) {
      auto &w = g.nodes[k].base;
      if (Y & b1(h))
        w.a |= b1(h);
      else
        w.x &= ~b1(h);
    }
  }
}
