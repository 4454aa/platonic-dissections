// The non-edge cases. Compile as a single C++17 translation unit.
#include "group.hpp"
#include "join.hpp"
#include "propagation.hpp"

using Cases = set<Pair>;
map<int, U> axes;
U S, H;

// Is every active ray allowed by all four inequalities, or does some
// inequality exclude every strictly positive combination of the rays?
bool uniform(int f, int h, int sign) {
  bool all = true, exclude = false;
  for (int i : {-1, 1})
    for (int j : {-1, 1}) {
      bool pos = false, neg = false;
      for (int k = 0; k < 3; k++)
        if (f & (1 << k)) {
          Vec r = RAYS[k], q = add(r, action(inverse[h], r), sign);
          int a = q[0] + i * q[1] + j * q[2];
          pos |= a > 0;
          neg |= a < 0;
        }
      all &= !neg;
      exclude |= neg && !pos;
    }
  assert(all != exclude);
  return all;
}

void setup(int f) {
  set_direction(f);
  assert(in == right(K, opposite) && out == K);
  S = H = 0;
  for (int h = 0; h < 48; h++) {
    if (uniform(f, h, -1))
      S |= b1(h);
    if (uniform(f, h, +1))
      H |= b1(h);
  }
  assert((S & St) == St && H == right(S, opposite));
}

// For each axis s (possibly skipping -e1), choose a pair z subset of
// {g:g e1=s} with z X equal to {g:g e1=sign*s}.
using Slots = vector<vector<U>>;
Slots pairs_for(U X, int sign, bool skip = false) {
  Slots result;
  for (auto [s, set] : axes) {
    if (skip && s == -1)
      continue;
    U target = axes.at(sign * s);
    vector<U> pairs;
    auto add = [&](U z) {
      if (prod(z, X) == target)
        pairs.push_back(z);
    };
    choose(set, 2, 0, add);
    if (pairs.empty())
      return {};
    result.push_back(pairs);
  }
  return result;
}

// Five + eight. Necessarily St is trivial, B=K, I in A.
// Test all 8^4 choices of the transverse images for A.
void run58(int f) {
  if (pop(St) > 1)
    return;
  assert(f == 6 || f == 7);
  U gap = ALL ^ in;
  vector<U> choices;
  for (auto [s, set] : axes)
    if (abs(s) != 1)
      choices.push_back(set);
  int total = 0, passed = 0;
  auto check = [&](U A) {
    total++;
    U occ[48] = {}, col[48];
    for (U p = S; p; p &= p - 1) {
      int i = bfirst(p);
      col[i] = right(A, i);
      for (U q = col[i]; q; q &= q - 1)
        occ[bfirst(q)] |= b1(i);
    }
    auto cover = [&](auto self, U rem) -> bool {
      if (!rem)
        return true;
      for (U p = occ[bfirst(rem)]; p; p &= p - 1) {
        U z = col[bfirst(p)];
        if (!(z & ~rem) && self(self, rem ^ z))
          return true;
      }
      return false;
    };
    if (cover(cover, gap ^ A))
      passed++;
  };
  expand(choices, 0, 1, check);
  cerr << "dom " << f << " 5+8 scanned " << total << ", passed " << passed
       << "\n";
  assert(!passed && total == 4096);
}

Cases build76() {
  Cases cases;
  if (pop(St) > 6)
    return cases;
  auto accept = [&](U X) {
    U col[48], allowed[48] = {};
    for (int i = 0; i < 48; i++) {
      col[i] = left(i, X);
      for (int j = 0; j < i; j++)
        if (!(col[j] & col[i]))
          allowed[j] |= b1(i);
    }
    auto rec = [&](auto self, U A, U rem, U opts, int n) -> void {
      if (n) {
        while (pop(opts) >= n) {
          int i = bfirst(opts);
          opts &= opts - 1;
          self(self, A | b1(i), rem ^ col[i], opts & allowed[i], n - 1);
        }
        return;
      }
      if (canonL(A) != A)
        return;
      for (U p = H; p; p &= p - 1) {
        U B = right(rem, inverse[bfirst(p)]);
        if (prod(B, K) == ALL)
          cases.emplace(A, B);
      }
    };
    rec(rec, 1, ALL ^ X, allowed[0], 6);
  };
  choose(S ^ St, 6 - pop(St), St, accept);
  return cases;
}

Cases build121() {
  Cases cases;
  Joint solver;
  auto accept = [&](U U0) {
    Slots pairs = pairs_for(U0, +1);
    if (pairs.empty())
      return;
    U required = right(U0 & St, opposite);
    solver.explore(pairs, 1, 0, S, required, H & ~right(St, opposite));
  };
  choose(K ^ 1, 3, 1, accept);
  for (U A : solver.found)
    cases.emplace(A, 1);
  return cases;
}

Cases build112() {
  Cases cases;
  U StJ = right(St, opposite);
  for (U bp = K ^ 1; bp; bp &= bp - 1) {
    int b = bfirst(bp);
    if (inverse[b] < b)
      continue;
    U B = 1 | b1(b);
    Joint solver;
    for (U p = K ^ 1; p; p &= p - 1) {
      U Y = 1 | low(p), BY = prod(B, Y);
      if (pop(BY) != 4)
        continue;
      for (U s = in; s; s &= s - 1) {
        U X = left(inverse[bfirst(s)], K ^ BY);
        Slots pairs = pairs_for(X, -1, true);
        if (pairs.empty())
          continue;
        pairs.push_back({low(s)});
        solver.explore(pairs, B, Y & St, S & ~St, X & StJ, H & ~StJ);
      }
    }
    for (U A : solver.found)
      cases.emplace(A, B);
  }
  return cases;
}

// A 12+1 axial site sends three or four arrows. For every neighboring
// direction record the pair (#sent,#received). The neighboring site has
// to support the reversed pair.
int dindex[48];
struct Profile {
  array<int, 6> word{};
  bool alive = true, apex = false;
};
bool axis_viable(U A) {
  U dis = ALL;
  for (U p = A; p; p &= p - 1)
    dis &= ~left(inverse[bfirst(p)], A);
  if (!(dis & ~K))
    return false;
  U col[48], adj[48];
  for (U p = dis; p; p &= p - 1) {
    int i = bfirst(p);
    col[i] = right(A, i);
    adj[i] = right(dis, i);
  }
  vector<Profile> profiles;
  auto add = [&](U X, U Y) {
    if (canonR(X) != X)
      return;
    int x[6] = {}, y[6] = {};
    for (U p = X; p; p &= p - 1)
      x[dindex[bfirst(p)]]++;
    for (U p = Y; p; p &= p - 1)
      y[dindex[bfirst(p)] ^ 1]++;
    Profile t;
    for (int i = 0; i < 6; i++) {
      if (y[i] > 4)
        return;
      t.apex |= x[i] == 4;
      t.word[i] = 5 * x[i] + y[i];
    }
    profiles.push_back(t);
  };
  for (U p = dis; p; p &= p - 1) {
    int i = bfirst(p);
    for (U q = adj[i] & (p & (p - 1)); q; q &= q - 1) {
      int j = bfirst(q);
      U X = 1 | b1(i) | b1(j);
      add(X, ALL ^ (A | col[i] | col[j]));
      for (U z = adj[j] & (q & (q - 1)); z; z &= z - 1)
        add(X | low(z), 0);
    }
  }
  int count[25] = {};
  for (auto &t : profiles)
    for (int c : t.word)
      count[c]++;
  bool changed = true, valid = false;
  while (changed) {
    changed = false;
    valid = false;
    for (auto &t : profiles)
      if (t.alive) {
        bool ok = true;
        for (int c : t.word)
          if (c && !count[5 * (c % 5) + c / 5]) {
            ok = false;
            break;
          }
        if (ok) {
          valid |= t.apex;
          continue;
        }
        t.alive = false;
        changed = true;
        for (int c : t.word)
          count[c]--;
      }
    if (!valid)
      break;
  }
  return valid;
}
void axis121() {
  assert(St == K);
  for (int h = 0; h < 48; h++) {
    int j = 0;
    while (!dir[h][j])
      j++;
    dindex[h] = 2 * j + (dir[h][j] < 0);
  }
  int64_t scanned = 0, passed = 0;
  auto accept = [&](U U0) {
    vector<int> fixes;
    for (int i : stab) {
      U Q = left(i, U0);
      bool fixed = false;
      for (int j : stab) {
        U T = right(Q, j);
        if ((T & 1) && T < U0)
          return;
        fixed |= T == U0;
      }
      if (fixed)
        fixes.push_back(i);
    }
    Slots pairs = pairs_for(U0, +1);
    if (pairs.empty())
      return;
    auto rec = [&](auto self, int i, U A) -> void {
      if (i < 6) {
        for (U z : pairs[i])
          self(self, i + 1, A | z);
        return;
      }
      for (int j : fixes)
        if (j && right(left(j, A), inverse[j]) < A)
          return;
      scanned++;
      if (axis_viable(A))
        passed++;
    };
    rec(rec, 0, 0);
  };
  choose(K ^ 1, 3, 1, accept);
  cerr << "dom 1 12+1 scanned " << scanned << ", passed " << passed << "\n";
  assert(!passed);
}

template <class Pattern>
void verify(int f, int a, Cases cases, vector<pair<int, int>> probes) {
  cerr << "dom " << f << " " << a << "+" << 13 - a << " candidates "
       << cases.size();
  for (auto [depth, lim] : probes) {
    if (cases.empty())
      break;
    Geometry g(face(f), depth, lim);
    Cases next;
    for (auto [A, B] : cases) {
      Pattern p(A, B);
      if (test(g, p))
        next.emplace(A, B);
    }
    cases.swap(next);
    cerr << ", d" << depth;
    if (lim)
      cerr << "/" << lim;
    cerr << " " << cases.size();
  }
  if (f == 7 && a == 7 && !cases.empty()) {
    Cases next;
    for (int mask = 0; mask < 7; mask++) {
      Point v = face(mask);
      *find(v.z.begin(), v.z.end(), Vec{}) = representative(7);
      Geometry g(v, 4, 180);
      for (auto [A, B] : cases) {
        Pattern p(A, B);
        if (test(g, p))
          next.emplace(A, B);
      }
    }
    cases.swap(next);
    cerr << ", subdivision " << cases.size();
  }
  cerr << "\n";
  for (auto [A, B] : cases)
    save(f, A, B);
}

int main() {
  init();
  for (int h = 0; h < 48; h++)
    axes[group[h][0]] |= b1(h);
  setup(1);
  axis121();
  for (int f : {3, 4, 5, 6, 7}) {
    setup(f);
    run58(f);
    vector<pair<int, int>> plan = {{2, 0}, {3, f >= 6 ? 160 : 0}};
    if (f != 4)
      plan.emplace_back(4, f >= 6 ? 160 : 0);
    if (f == 5)
      plan.emplace_back(5, 0);
    verify<Pattern76>(f, 7, build76(), plan);
    verify<Pattern121>(f, 12, build121(), {{2, 0}, {3, 0}});
    verify<Pattern112>(f, 11, build112(), {{2, 0}, {3, 0}});
  }
  cerr << "dom residual " << residual.size() << "\n";
  output();
}
