// Homogeneous real linear constraints. Decision uses only integer dictionary
// pivots. A negative row with no positive coefficient proves infeasibility.
#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <climits>
#include <cstdint>
#include <cstdlib>
#include <deque>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <string>
#include <tuple>
#include <vector>
#ifdef NDEBUG
#error Assertions must be enabled.
#endif
using namespace std;
using Z = long long;
static_assert(sizeof(int) >= 4 && sizeof(Z) >= 8);
constexpr int N = 12, cols = 14;
using Vec = array<Z, N>;
using Form = array<int, N>;
constexpr int maxform = 32768;
int small(int x) {
  assert(-maxform <= x && x <= maxform);
  return x;
}
Form axis(int j) {
  Form f{};
  f[j] = 1;
  return f;
}
Form operator+(Form x, const Form &y) {
  for (int i = 0; i < N; i++)
    x[i] = small(x[i] + y[i]);
  return x;
}
Form operator-(Form x, const Form &y) {
  for (int i = 0; i < N; i++)
    x[i] = small(x[i] - y[i]);
  return x;
}
Form operator-(Form x) {
  for (auto &v : x)
    v = -v;
  return x;
}
Form operator*(int n, Form x) {
  small(n);
  for (auto &v : x)
    v = small(v * n);
  return x;
}
Z eval(const Form &f, const Vec &x) {
  Z t = 0;
  for (int i = 0; i < N; i++)
    t += x[i] * f[i];
  return t;
}
ostream &operator<<(ostream &o, const Vec &f) {
  for (Z x : f)
    o << x << ",";
  return o;
}
struct Cond {
  Form f;
  int kind; // 0: nonnegative  1: positive  2: zero
  bool operator<(const Cond &c) const { return tie(f, kind) < tie(c.f, c.kind); }
  bool operator==(const Cond &c) const { return f == c.f && kind == c.kind; }
  void reduce() {
    int h = 0;
    for (int x : f)
      h = gcd(h, x);
    if (!h)
      return;
    if (kind == 2 && *find_if(f.begin(), f.end(), [](int i) { return i; }) < 0)
      h = -h;
    if (h != 1)
      for (int &x : f)
        x /= h;
  }
  int cost() const {
    int n = 0;
    for (int x : f)
      n += x != 0;
    return n;
  }
};
const Form A = axis(0), B = axis(1), U = axis(2), V = axis(3), W = axis(4), R = axis(5),
           F = axis(6), G = axis(7), H = axis(8), J = axis(9), L = axis(10), M = axis(11), zero{};
// All parameters except U and R are nonnegative. Represent U, R as
// differences of nonnegative variables numbered (2,12) and (5,13).
struct Dict {
  struct Row {
    // Den*zid = a[cols] + sum_j a[j]*z_nonbasic[j].
    array<Z, cols + 1> a{};
    int id;
    // These stay attached to the original row slot, even after basis changes.
    Form input{};
    bool strict = false;
  };
  vector<Row> y;
  array<int, cols> nonbasic{};
  int ids = cols, conflict = -1;
  Z den = 1;
  static inline long long pivots = 0, calls = 0, maxden = 0;
  Dict() { iota(nonbasic.begin(), nonbasic.end(), 0); }
  static Z narrow(Z x) {
    if (x >= (Z(1) << 30) || x <= -(Z(1) << 30)) {
      cerr << "overflow" << endl;
      abort();
    }
    return Z(x);
  }
  static Z exact(Z x, Z d) {
    if (d == 1)
      return narrow(x);
    Z t = x / d;
    assert(d > 0 && t * d == x);
    return narrow(t);
  }
  void pivot(int i, int j) {
    ++pivots;
    auto &p = y[i];
    Z d = p.a[j];
    assert(d > 0);
    for (auto &r : y)
      if (&r != &p) {
        Z q = r.a[j];
        if (!q && d == den)
          continue;
        for (int k = 0; k <= cols; k++)
          if (j != k && (r.a[k] || (q && p.a[k])))
            r.a[k] = exact(d * r.a[k] - q * p.a[k], den);
      }
    for (Z &t : p.a)
      t = -t;
    p.a[j] = den;
    swap(nonbasic[j], p.id);
    den = d;
    maxden = max(maxden, d);
  }
  static int coeff(const Form &f, int i) {
    return i < N ? f[i] : i == 12 ? -f[2] : i == 13 ? -f[5] : 0;
  }
  void check_certificate(const Row &r) const {
    // Weighted sum of input nonnegative variables and input slacks.
    // Reconstruct this sum without any substitution from the dictionary.
    array<Z, cols + 1> result{};
    auto append = [&](int id, Z weight) {
      assert(0 <= weight && weight < (Z(1) << 30));
      if (!weight)
        return;
      assert(0 <= id && id < ids);
      if (id < cols) {
        result[id] += weight;
        return;
      }
      auto &original = y.at(id - cols);
      for (int i = 0; i < cols; i++)
        result[i] += weight * coeff(original.input, i);
      if (original.strict)
        result[cols] -= weight;
    };
    append(r.id, den);
    for (int j = 0; j < cols; j++)
      append(nonbasic[j], -r.a[j]);
    for (int i = 0; i < cols; i++)
      assert(result[i] == 0);
    assert(result[cols] == r.a[cols] && result[cols] < 0);
  }
  bool feasible() {
    ++calls;
    for (int it = 0;; it++) {
      assert(it < 5000);
      int i = -1;
      for (int r = 0; r < int(y.size()); ++r)
        if (y[r].a[cols] < 0 && (i < 0 || y[r].id < y[i].id))
          i = r;
      if (i == -1)
        return true;
      int j = -1;
      for (int c = 0; c < cols; c++)
        if (y[i].a[c] > 0 && (j < 0 || nonbasic[c] < nonbasic[j]))
          j = c;
      if (j == -1) {
        conflict = i;
        check_certificate(y[i]);
        return false;
      }
      pivot(i, j);
    }
  }
  // Substitute the current basic variables into a new inequality.
  Row project(const Form &f, bool strict) const {
    Row p{};
    p.id = -1;
    p.a[cols] = strict ? -den : 0;
    for (int k = 0; k < cols; k++)
      p.a[k] = den * coeff(f, nonbasic[k]);
    for (const auto &r : y) {
      int q = coeff(f, r.id);
      if (q)
        for (int k = 0; k <= cols; k++)
          p.a[k] += q * r.a[k];
    }
    return p;
  }
  // A finite homogeneous system permits replacement of all strict
  // inequalities h>0 by h>=1, by common rescaling.
  void add(const Form &f, bool strict = false) {
    Row p = project(f, false);
    if (*min_element(p.a.begin(), p.a.end()) >= 0 && (!strict || p.a[cols] > 0))
      return;
    if (strict)
      p.a[cols] -= den;
    for (auto t : p.a)
      narrow(t);
    assert(ids < 1000000);
    p.input = f;
    p.strict = strict;
    p.id = ids++;
    y.push_back(p);
  }
  bool impossible(const Form &f, bool strict = false) const {
    Row p = project(f, strict);
    return p.a[cols] < 0 && *max_element(p.a.begin(), p.a.end()) <= 0;
  }
  Vec sample() const {
    Vec x{};
    for (const Row &r : y)
      if (r.id < N)
        x[r.id] = r.a[cols];
    for (const Row &r : y)
      if (r.id == 12)
        x[2] -= r.a[cols];
      else if (r.id == 13)
        x[5] -= r.a[cols];
    assert(x[11] > 0);
    for (const Row &r : y)
      assert(eval(r.input, x) >= (r.strict ? den : 0));
    return x;
  }
};
