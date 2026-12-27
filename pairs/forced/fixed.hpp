// Rigorous enclosures on a dyadic grid. All sign decisions and all final
// infeasibility checks below are integer calculations.
#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>
#ifdef NDEBUG
#error Assertions must be enabled.
#endif
using namespace std;
using Z = int64_t;
using Wide = __int128;
constexpr int precision = 47;
constexpr Z scale = Z(1) << precision;
Z narrow(Wide a) {
  assert(-(Wide(1) << 62) < a && a < (Wide(1) << 62));
  return Z(a);
}
Z floorq(Wide i, Wide d) {
  assert(d > 0);
  return narrow(i / d - (i < 0 && i % d != 0));
}
struct Band {
  Z lo, hi;
  Band() : lo(0), hi(0) {}
  Band(int v) : lo(narrow(Wide(v) * scale)), hi(lo) {}
  static Band bounds(Z x, Z y) {
    assert(x <= y);
    Band p;
    p.lo = narrow(x);
    p.hi = narrow(y);
    return p;
  }
  static Band ratio(Wide x, Wide y) {
    assert(-(Wide(1) << 77) < x && x < (Wide(1) << 77) && y > 0);
    return bounds(floorq(x * scale, y), -floorq(-x * scale, y));
  }
  bool null() const { return !lo && !hi; }
};
Band operator-(Band a) { return Band::bounds(-a.hi, -a.lo); }
Band operator+(Band a, Band b) { return Band::bounds(a.lo + b.lo, a.hi + b.hi); }
Band operator-(Band a, Band b) { return a + (-b); }
Band operator*(Band a, Band b) {
  if (a.null() || b.null())
    return {};
  Wide v[4] = {Wide(a.lo) * b.lo, Wide(a.lo) * b.hi, Wide(a.hi) * b.lo, Wide(a.hi) * b.hi};
  return Band::bounds(floorq(*min_element(v, v + 4), scale),
                      -floorq(-*max_element(v, v + 4), scale));
}
Band maximum(Band a, Band b) { return Band::bounds(max(a.lo, b.lo), max(a.hi, b.hi)); }
Band minimum(Band a, Band b) { return -maximum(-a, -b); }

constexpr int n = 7;
constexpr array<int, 4> I{0, 1, 2, 3};
using Pos = array<Band, 4>;
using Mat = array<Pos, 4>;
using Form = array<Band, n + 1>;
using Point = array<Form, 4>;
Form axis(int k) {
  Form f{};
  f[k] = 1;
  return f;
}
Form operator+(Form a, const Form &b) {
  for (int j = 0; j <= n; ++j)
    a[j] = a[j] + b[j];
  return a;
}
Form operator-(Form a, const Form &b) {
  for (int j = 0; j <= n; ++j)
    a[j] = a[j] - b[j];
  return a;
}
Form operator-(Form a) {
  for (auto &v : a)
    v = -v;
  return a;
}
Form operator*(Band s, Form a) {
  for (auto &v : a)
    v = s * v;
  return a;
}
Point operator+(Point a, const Point &b) {
  for (int i : I)
    a[i] = a[i] + b[i];
  return a;
}
Point operator-(Point a, const Point &b) {
  for (int i : I)
    a[i] = a[i] - b[i];
  return a;
}
Point operator*(const Mat &r, const Point &v) {
  Point w{};
  for (int i : I)
    for (int j : I)
      w[i] = w[i] + r[i][j] * v[j];
  return w;
}
Mat transpose(Mat a) {
  for (int i : I)
    for (int j : I)
      if (i < j)
        swap(a[i][j], a[j][i]);
  return a;
}
Point e(int i, const Form &f) {
  Point w{};
  w[i] = f;
  return w;
}
const Form T = axis(3), A = axis(n);
const Point W{axis(0), axis(1), axis(2), A + T - axis(0) - axis(1) - axis(2)};

// Given f[7]+sum_j f[j] x[j] >= 0 with 0 <= x[j] <= 2, the upper
// endpoints relax the conditions. A floating-point dictionary merely
// suggests a Farkas multiplier. No failed or unstable numerical calculation
// can declare infeasibility: the weighted sum has to pass an integer test.
struct Relax {
  using Vec = array<double, n + 1>;
  using Inputs = array<Z, n + 1>;
  struct Row {
    Vec a;
    int id;
    Inputs original;
  };
  vector<Row> rows;
  array<int, n> non{};
  Relax() { iota(non.begin(), non.end(), 0); }
  void add(const Form &f) {
    Row r{};
    r.id = int(rows.size()) + n;
    bool keep = false;
    for (int i = 0; i <= n; ++i) {
      r.original[i] = f[i].hi;
      r.a[i] = double(f[i].hi) / double(scale);
      keep |= f[i].hi < 0;
    }
    if (keep)
      rows.push_back(r);
  }
  void pivot(int r, int c) {
    auto &row = rows[r];
    double w = row.a[c];
    row.a[c] = -1;
    for (auto &x : row.a)
      x /= -w;
    for (auto &z : rows)
      if (&z != &row) {
        double t = z.a[c];
        z.a[c] = 0;
        if (t)
          for (int j = 0; j <= n; ++j)
            z.a[j] += t * row.a[j];
      }
    swap(non[c], row.id);
  }
  bool certificate(const Row &bad) const {
    double maximum = 1;
    for (int j = 0; j < n; ++j)
      maximum = max(maximum, -bad.a[j]);
    if (!isfinite(maximum))
      return false;
    array<Wide, n + 1> sum{};
    auto add = [&](int id, double coeff) {
      if (id < n || !(coeff > 0))
        return;
      double h = coeff / maximum;
      if (!(h <= 1))
        return;
      Z k = Z(h * double(scale) + .5);
      assert(0 <= k && k <= scale);
      const Inputs &x = rows.at(id - n).original;
      for (int i = 0; i <= n; ++i)
        sum[i] += Wide(k) * x[i];
    };
    add(bad.id, 1);
    for (int j = 0; j < n; ++j)
      add(non[j], -bad.a[j]);
    Wide bound = sum[n];
    for (int i = 0; i < n; ++i)
      if (sum[i] > 0)
        bound += 2 * sum[i];
    return bound < 0;
  }
  bool impossible() {
    constexpr double eps = 1e-10;
    for (int it = 0; it < 500; ++it) {
      const bool bland = it >= 48;
      int r = -1, c = -1;
      for (int j = 0; j < int(rows.size()); ++j)
        if (rows[j].a[n] < -eps &&
            (r < 0 || (bland ? rows[j].id < rows[r].id : rows[j].a[n] < rows[r].a[n])))
          r = j;
      if (r < 0)
        return false;
      for (int j = 0; j < n; ++j)
        if (rows[r].a[j] > eps &&
            (c < 0 || (bland ? non[j] < non[c] : rows[r].a[j] > rows[r].a[c])))
          c = j;
      if (c < 0)
        return certificate(rows[r]);
      pivot(r, c);
    }
    return false;
  }
};
