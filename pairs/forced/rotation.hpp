// Rotation charts and rigorous first-order enclosures in a closed cube.
#pragma once
#include "fixed.hpp"

using Quad = array<Z, 4>;
using Raw = array<Quad, 4>;
using Deriv = array<Mat, 3>;

Raw numerator(Quad q) {
  auto [a, b, c, d] = q;
  Z v[3][3] = {{a * a + b * b - c * c - d * d, 2 * (b * c - a * d), 2 * (b * d + a * c)},
               {2 * (b * c + a * d), a * a - b * b + c * c - d * d, 2 * (c * d - a * b)},
               {2 * (b * d - a * c), 2 * (c * d + a * b), a * a - b * b - c * c + d * d}};
  int h[4][3] = {{1, 1, 1}, {1, -1, -1}, {-1, 1, -1}, {-1, -1, 1}};
  Raw r{};
  for (int i : I)
    for (int j : I)
      for (int s = 0; s < 3; ++s)
        for (int u = 0; u < 3; ++u)
          r[i][j] += h[i][s] * v[s][u] * h[j][u];
  return r;
}

struct Chart {
  static constexpr int maxdepth = 20;
  Quad q;
  int chart, depth, sign;
  Band width, radius;
  Mat r, s;
  Pos lower{};
  Deriv dr, ds;
  array<Form, 3> shifts;
  Chart(Quad qq, int chart, int depth, int sign) : q(qq), chart(chart), depth(depth), sign(sign) {
    assert(0 <= depth && depth <= maxdepth && (sign == 1 || sign == -1));
    const Z a = Z(1) << depth;
    assert(q[chart] == a);
    for (Z t : q)
      assert(-a <= t && t <= a);
    const Z D = inner_product(q.begin(), q.end(), q.begin(), Z(0));
    width = Band::ratio(1, a);
    // Outward round sqrt(3 / D) to the nearest dyadic upper bound.
    Z hi = 2 * (scale / a), lo = 0;
    while (hi - lo > 1) {
      Z m = (hi + lo) / 2;
      if (Wide(m) * m * D >= Wide(3) * scale * scale)
        hi = m;
      else
        lo = m;
    }
    assert(Wide(hi) * hi * D >= Wide(3) * scale * scale);
    radius = Band::bounds(hi, hi);
    auto b = numerator(q);
    for (int i : I) {
      for (int j : I)
        r[i][j] = Band::ratio(D + sign * b[i][j], 4 * D);
      lower[i] = maximum(0, r[i][0] - r[i][1]);
    }
    s = transpose(r);
    for (int k : I)
      if (k != chart) {
        int z = k - (k > chart);
        Quad x = q, y = q;
        ++x[k];
        --y[k];
        auto u = numerator(x), v = numerator(y);
        shifts[z] = axis(4 + z) - width * A;
        for (int i : I)
          for (int j : I)
            dr[z][i][j] = Band::ratio(Wide(sign) * a * (u[i][j] - v[i][j]), 8 * D) -
                          Band::ratio(2 * a * q[k], D) * (r[i][j] - Band::ratio(1, 4));
        ds[z] = transpose(dr[z]);
      }
  }
  // A successful test gives ||R-P||_op <= threshold on the entire cube.
  bool close(Band threshold) const {
    Band margin = threshold - 2 * radius;
    if (margin.lo <= 0)
      return false;
    int mask = 0, rows = 0;
    Band square;
    for (int i : I)
      for (int j : I) {
        bool high = r[i][j].lo > scale / 2;
        if (high) {
          if ((mask & (1 << j)) || (rows & (1 << i)))
            return false;
          mask |= 1 << j;
          rows |= 1 << i;
        }
        Band a = r[i][j] - int(high);
        square = square + a * a;
      }
    return mask == 15 && rows == 15 && square.hi <= (margin * margin).lo;
  }
  Point linear(const Deriv &d, const Pos &v) const {
    Point w{};
    for (int i : I)
      for (int k = 0; k < 3; ++k) {
        Band a;
        for (int j : I)
          a = a + d[k][i][j] * v[j];
        w[i] = w[i] + a * shifts[k];
      }
    return w;
  }
  // The source coordinates 0 and 1 are the two marked apices. If a
  // coordinate belongs to an exceptional mother face, then one of 2 or 3
  // must attain a row minimum. No roundoff assumption in this comparison.
  bool exceptional(int i) const {
    Band gap = minimum(r[i][2], r[i][3]) - minimum(r[i][0], r[i][1]);
    return gap.lo <= (Band::ratio(49, 20) * radius).hi;
  }
};

struct Tube {
  static const inline Band u = Band::ratio(49, 40), half = Band::ratio(1, 2);
  const Chart &g;
  Band c, h, low, high;
  Relax lp;
  Tube(const Chart &g, Band left, Band right)
      : g(g), c(half * (left + right)), h(half * (right - left)), low(left), high(right) {
    lp.add(right * A - T);
    lp.add(T - left * A);
    for (int i = 0; i < 3; ++i)
      lp.add(2 * g.width * A - axis(4 + i));
    lp.add(W[3]);
  }
  void inside(const Point &y, const Form &err) {
    for (auto &f : y)
      lp.add(f + err);
  }
  void bounds() {
    for (int i : I) {
      Band mx = g.r[i][0], mn = mx;
      for (int j : I) {
        mx = maximum(mx, g.r[i][j]);
        mn = minimum(mn, g.r[i][j]);
      }
      lp.add(14 * W[i] + (13 * mx + mn - 14 * g.r[i][0] + 28 * u * g.radius) * A);
    }
  }
  void exceptional(int i) {
    int k = g.r[i][2].lo < g.r[i][3].lo ? 2 : 3;
    int l = 5 - k;
    if ((g.r[i][l] - g.r[i][k]).lo <= (2 * u * g.radius).hi)
      return;
    for (int a : {0, 1}) {
      Form w = (g.r[i][a] - g.r[i][k]) * A;
      for (int j = 0; j < 3; ++j)
        w = w + (g.dr[j][i][a] - g.dr[j][i][k]) * g.shifts[j];
      lp.add(w + 2 * u * g.radius * g.radius * A);
    }
  }
  // Image of e_a + t w(e_j-e_a), t=1/lambda.
  pair<Point, Form> image(int a, int j, Band w) const {
    Pos v{};
    v[a] = v[a] + 1 - c * w;
    v[0] = v[0] - 1;
    v[j] = v[j] + c * w;
    Point y = W + g.r * (e(a, A - w * T) + e(j, w * T) - e(0, A)) + g.linear(g.dr, v);
    Form err = 2 * u * g.radius * (g.radius * (a == 0 ? w * T : A) + w * h * A);
    return {y, err};
  }
  // Inverse of a point y known to be in hQ, whose normal form is
  // y=e_i+t z. norm is an upper bound on ||proj(z)|| / (sqrt(3)/2).
  pair<Point, Form> source(int i, Pos z, int norm) const {
    Point y = e(i, A);
    Pos v{};
    for (int j : I) {
      y[j] = y[j] + z[j] * T;
      v[j] = int(i == j) + c * z[j] - g.lower[j];
    }
    Point x = e(0, A) + g.s * (y - W) + g.linear(g.ds, v);
    Form err = g.radius * (6 * u * g.radius * A + Band::ratio(3, 2) * (T + norm * h * A));
    return {x, err};
  }
  void cap(int a, int j, Band w) {
    auto [y, err] = image(a, j, w);
    inside(y, err);
    for (auto &f : y)
      lp.add(A + half * T - f + err);
  }
  void center() {
    for (int i : I) {
      Pos z{1, 1, 1, 1};
      z[i] = -2;
      auto [x, err] = source(i, z, 3);
      inside(x, err);
    }
  }
  void forced(int i, int j) {
    Pos z{};
    z[j] = 1;
    auto [x, err] = source(i, z, 1);
    inside(x, err);
  }
};
