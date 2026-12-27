// Signed permutation matrices are stored by their three columns, numbered
// +/-1,2,3. Group elements are numbered by lexicographic order of the unsigned
// permutation, then by the three sign bits, least significant bit on the first
// column.
#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>
using namespace std;
using U = uint64_t;
using Vec = array<int, 3>;
using Trio = array<Vec, 3>;
using Pair = pair<U, U>;
constexpr U ALL = (U{1} << 48) - 1;
constexpr int opposite = 7;
U b1(int i) {
  assert(0 <= i && i < 64);
  return U{1} << i;
}
int bfirst(U p) {
  assert(p);
  return __builtin_ctzll(p);
}
int pop(U p) { return __builtin_popcountll(p); }
U low(U p) { return p & -p; }
Vec group[48], dir[48], unit;
int compose[48][48], inverse[48];
U in, out, K, St;
vector<int> stab;

Vec action(int g, Vec v) {
  Vec x{};
  for (int j = 0; j < 3; j++) {
    int a = group[g][j];
    x[abs(a) - 1] = a > 0 ? v[j] : -v[j];
  }
  return x;
}
Vec add(Vec x, Vec y, int s = 1) {
  for (int i = 0; i < 3; i++)
    x[i] += s * y[i];
  return x;
}
bool cone(Vec x) { return x[0] + abs(x[1]) + abs(x[2]) <= 0; }
bool pos(Vec x) { return x[0] >= abs(x[1]) + abs(x[2]); }
U left(int g, U X) {
  U r = 0;
  for (; X; X &= X - 1)
    r |= b1(compose[g][bfirst(X)]);
  return r;
}
U right(U X, int g) {
  U r = 0;
  for (; X; X &= X - 1)
    r |= b1(compose[bfirst(X)][g]);
  return r;
}
U prod(U A, U X) {
  U r = 0;
  for (; A; A &= A - 1)
    r |= left(bfirst(A), X);
  return r;
}
U canonL(U X) {
  U z = ALL;
  for (U q = X; q; q &= q - 1)
    z = min(z, left(inverse[bfirst(q)], X));
  return z;
}
U canonR(U X) {
  U z = ALL;
  for (U q = X; q; q &= q - 1)
    z = min(z, right(X, inverse[bfirst(q)]));
  return z;
}
void init() {
  int n = 0;
  Vec v{1, 2, 3};
  do {
    for (int i = 0; i < 8; i++) {
      Vec w = v;
      for (int j = 0; j < 3; j++)
        if ((i >> j) & 1)
          w[j] = -w[j];
      group[n++] = w;
    }
  } while (next_permutation(v.begin(), v.end()));
  assert(n == 48);
  for (int i = 0; i < 48; i++)
    for (int j = 0; j < 48; j++) {
      Vec w;
      for (int k = 0; k < 3; k++) {
        int a = group[j][k];
        w[k] = group[i][abs(a) - 1] * (a > 0 ? 1 : -1);
      }
      int l = find(begin(group), end(group), w) - begin(group);
      assert(l < 48);
      compose[i][j] = l;
      if (!l)
        inverse[i] = j;
    }
  assert((group[opposite] == Vec{-1, -2, -3}));
}
// The three extremal directions of u >= w+t, w >= t >= 0.
constexpr Trio RAYS = {Vec{1, 0, 0}, Vec{1, 1, 0}, Vec{2, 1, 1}};
Vec representative(int face) {
  Vec v{};
  for (int j = 0; j < 3; j++)
    if ((face >> j) & 1)
      v = add(v, RAYS[j]);
  return v;
}
void set_direction(int face) {
  unit = representative(face);
  in = out = K = St = 0;
  stab.clear();
  for (int h = 0; h < 48; h++) {
    dir[h] = action(inverse[h], unit);
    if (group[h][0] == 1)
      K |= b1(h);
    if (dir[h] == unit) {
      St |= b1(h);
      stab.push_back(h);
    }
    if (cone(dir[h]))
      in |= b1(h);
    if (pos(dir[h]))
      out |= b1(h);
  }
}
U cap(Vec d) {
  U z = 0;
  for (int h = 0; h < 48; h++)
    if (dir[h] == d)
      z |= b1(h);
  return z;
}
template <class F> void choose(U P, int k, U X, F &f) {
  if (!k) {
    f(X);
    return;
  }
  while (pop(P) >= k) {
    U e = low(P);
    P ^= e;
    choose(P, k - 1, X | e, f);
  }
}
template <class F> void expand(const vector<U> &options, int i, U A, F &f) {
  if (i == int(options.size())) {
    f(A);
    return;
  }
  for (U p = options[i]; p; p &= p - 1)
    expand(options, i + 1, A | low(p), f);
}
// Face number and the two sets of isometries to verify by exact cover.
set<tuple<int, U, U>> residual;
void save(int face, U A, U B) {
  assert(unit == representative(face) && pop(A) + pop(B) == 13);
  Pair best{ALL, ALL};
  for (int h : stab)
    for (U p = B; p; p &= p - 1) {
      int g = compose[inverse[h]][inverse[bfirst(p)]];
      best = min(best, Pair{left(g, right(A, h)), left(g, right(B, h))});
    }
  residual.emplace(face, best.first, best.second);
}
void output() {
  for (auto [f, A, B] : residual)
    cout << f << " " << A << " " << B << "\n";
}
