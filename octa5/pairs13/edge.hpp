// Maps and finite-cover helpers for v=(1,1,0).
#pragma once
#include "group.hpp"
#include "join.hpp"
#include "local.hpp"
#include "propagation.hpp"

bool normal(U X) {
  for (int g : stab)
    for (U q = K; q; q &= q - 1)
      if (right(left(g, X), bfirst(q)) < X)
        return false;
  return true;
}

// Left multiplication of X. Group equal sets g X together in one row.
// keys[i] contains all g yielding that row.
struct Cover {
  vector<U> rows, keys;
  vector<int> occ[48];
  int mult = 0;
  unordered_map<U, bool> memo;
  Cover(U X) {
    map<U, U> classes;
    for (int i = 0; i < 48; i++)
      classes[left(i, X)] |= b1(i);
    for (auto [w, z] : classes) {
      for (U q = w; q; q &= q - 1)
        occ[bfirst(q)].push_back(rows.size());
      rows.push_back(w);
      keys.push_back(z);
      assert(!mult || mult == pop(z));
      mult = pop(z);
    }
  }
  bool can(U rem) {
    if (!rem)
      return true;
    auto it = memo.find(rem);
    if (it != memo.end())
      return it->second;
    int best = 49, k = -1;
    for (U p = rem; p; p &= p - 1) {
      int j = bfirst(p), n = 0;
      for (int i : occ[j])
        if (!(rows[i] & ~rem))
          n++;
      if (!n)
        return false;
      if (n < best) {
        k = j;
        best = n;
        if (n == 1)
          break;
      }
    }
    for (int i : occ[k])
      if (!(rows[i] & ~rem) && can(rem ^ rows[i]))
        return memo[rem] = true;
    return memo[rem] = false;
  }
  template <class F> void enumerate(U rem, F &accept) {
    if (!can(rem))
      return;
    vector<U> choices;
    auto rec = [&](auto self, U rest) -> void {
      if (!rest) {
        accept(choices);
        return;
      }
      for (int i : occ[bfirst(rest)])
        if (!(rows[i] & ~rest)) {
          choices.push_back(keys[i]);
          self(self, rest ^ rows[i]);
          choices.pop_back();
        }
    };
    rec(rec, rem);
  }
};

// Can the right translates B h, h in pool, tile rem?
bool tiles(U B, U rem = ALL, U pool = ALL) {
  if (!rem)
    return true;
  int i = bfirst(rem);
  for (U q = B; q; q &= q - 1) {
    int h = compose[inverse[bfirst(q)]][i];
    if (!(pool & b1(h)))
      continue;
    U m = right(B, h);
    if (!(m & ~rem) && tiles(B, rem ^ m, pool))
      return true;
  }
  return false;
}

struct Neighbor {
  U fx, fy, s, h;
  Neighbor(Vec p, U X, U Y) {
    U cx = cap(add(Vec{}, p, -1)), cy = cap(p);
    fx = Y & cx;
    fy = X & cy;
    s = h = 0;
    for (int i = 0; i < 48; i++) {
      if (cone(add(p, dir[i])))
        s |= b1(i);
      if (cone(add(p, dir[i], -1)))
        h |= b1(i);
    }
    s &= ~cx;
    h &= ~cy;
  }
  // Only a search-order heuristic. True means we would prefer another
  // neighbor (or plain expansion). Neither return value rejects a case.
  bool easy(U X, U Y, U B) const {
    U pre = prod(B, fy);
    if (pop(pre) != pop(B) * pop(fy))
      return false;
    if (!fx && tiles(B, ALL ^ pre, h))
      return true;
    for (int i = 0; i < 48; i++) {
      U T = right(X, i);
      if ((fx & ~T) || (T & ~(s | fx)))
        continue;
      U rem = right(prod(B, Y), i);
      if (!(pre & ~rem) && tiles(B, rem ^ pre, h))
        return true;
    }
    return false;
  }
  template <class F> void join(const vector<U> &choices, U B, F &accept) const {
    vector<vector<U>> slots;
    for (U set : choices) {
      vector<U> opts;
      for (U q = set; q; q &= q - 1)
        opts.push_back(low(q));
      slots.push_back(opts);
    }
    Joint solver;
    solver.explore(slots, B, fx, s, fy, h);
    for (U A : solver.found)
      accept(A);
  }
};
vector<Neighbor> neighbors(U X, U Y) {
  vector<Neighbor> n;
  for (Vec p : {Vec{-1, -1, 0}, Vec{-1, 0, -1}, Vec{-1, 0, 1}, Vec{-1, 1, 0}})
    n.emplace_back(p, X, Y);
  stable_sort(n.begin(), n.end(), [](const auto &a, const auto &b) {
    return 100 * pop(a.fx) + pop(a.fy) > 100 * pop(b.fx) + pop(b.fy);
  });
  return n;
}
