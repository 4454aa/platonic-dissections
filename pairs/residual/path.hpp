// Candidate rejection by a second point with only one possible covering tile.
// Adapted to the two-pair layouts from ../../hinge/path.hpp.
struct Cut {
  array<A, 40> acts;
  int used = 0;
  void push(A a) {
    if (find(acts.begin(), acts.begin() + used, a) == acts.begin() + used) {
      assert(used < int(acts.size()));
      acts[used++] = a;
    }
  }
};
Ball send(Ball q, int i, bool inverse = false) {
  if (i == 4)
    return narrow(q, inverse);
  assert(i >= 0 && i < 4);
  P z = inverse ? act(q.x - position(i, eta), pull[i]) : act(q.x, sig[i]) + position(i, eta);
  return {z, q.tol};
}
struct Witness {
  int i = -1, j = -1, k = -1;
  int why = -1;
  int rule[5]{};
};
struct Sample {
  int tip = 0;
  V low{};
  int den = 4;
  int apex = -1;
  int axis = -1;
  Z arm = scale;
  int choices(int *opt) const {
    if (apex >= 0) {
      opt[0] = -1;
      return 1;
    }
    int n = 0;
    for (int j : all)
      if (j == tip || low[j] >= den)
        opt[n++] = j;
    opt[n++] = 4;
    return n;
  }
  P point() const {
    if (axis >= 0) {
      assert((apex == 0 || apex == 1) && axis >= 0 && axis <= 3 && axis != apex);
      A d = mul(eta, arm);
      return position(apex, one - d) + position(axis, d);
    }
    if (apex >= 0) {
      assert(apex <= 1);
      return position(apex);
    }
    assert(den >= 2 && den <= 8 && tip >= 0 && tip < 4);
    int sum = 0;
    for (int j : all)
      if (j != tip) {
        assert(low[j] >= 0);
        sum += low[j];
      }
    assert(sum <= 3 * den);
    P z{};
    for (int i : all)
      if (i != tip)
        z[i] = mul(eta, (scale * low[i]) / den);
    z[tip] = one + eta;
    for (int i : all)
      if (i != tip)
        z[tip] = z[tip] - z[i];
    return z;
  }
};
struct Trail {
  Sample s;
  Witness w[5];
};
void deny(const Ball &q, int rule, Cut &c) {
  assert(rule >= 0 && rule < 12);
  if (rule >= 8) {
    c.push(one + mul(eta, scale / 3) + cn(32) + q.tol - q.x[rule - 8]);
    return;
  }
  Ball t = rule < 4 ? q : send(q, 4);
  c.push(t.x[rule % 4] + t.tol);
}
Cut clause(const Trail &t) {
  Cut c;
  if (t.s.axis >= 0) {
    assert(0 <= t.s.apex && t.s.apex <= 1 && t.s.axis < 4);
    assert(t.s.arm == arm[t.s.apex][t.s.axis]);
  }
  Ball y{t.s.point(), {}};
  int opt[5];
  int len = t.s.choices(opt);
  for (int part = 0; part < len; part++) {
    const Witness &w = t.w[part];
    Ball x = opt[part] < 0 ? y : send(y, opt[part], true);
    if (w.why >= 0) {
      deny(x, w.why, c);
      continue;
    }
    assert(w.i != w.j && w.k != w.j);
    Ball p = send(x, w.i), q = send(p, w.j, true);
    Ball m = send(q, w.k);
    for (A a : m.x)
      c.push(-a + m.tol);
    for (int j = 0; j < 5; j++)
      if (j != w.k) {
        Ball z = send(m, j, true);
        deny(z, w.rule[j], c);
      }
  }
  return c;
}
// Everything below suggests samples and paths only.
using D4 = array<double, 4>;
struct P4 {
  D4 x;
  double rad;
};

double Delta, Tol, alpha;
D4 high, L[4];
void at_point(const Basis &a) {
  alpha = value(eta, a);
  for (int k : all) {
    high[k] = a.t[0][k + 1];
    for (int j : all) {
      L[k][j] = double(R[k][j]) / scale;
      for (int l = 0; l < 3; l++)
        L[k][j] += (a.t[0][5 + l] - 1) * double(G[l][k][j]) / scale;
    }
  }
  Delta = Tol = double(kappa) / scale;
}
P4 map_pt(P4 u, int i, bool inverse, bool external = false) {
  if (i != 4) {
    V order = inverse ? pull[i] : sig[i];
    if (inverse)
      u.x[i] -= alpha;
    D4 x = u.x;
    for (int k : all)
      u.x[order[k]] = x[k];
    if (!inverse)
      u.x[i] += alpha;
    return u;
  }
  P4 v{};
  v.rad = u.rad + (external ? Tol : Delta);
  if (inverse) {
    v.x[0] = 1;
    for (int a : all)
      for (int b : all)
        v.x[a] += L[b][a] * (u.x[b] - high[b]);
  } else {
    v.x = high;
    u.x[0] -= 1;
    for (int a : all)
      for (int b : all)
        v.x[a] += L[a][b] * u.x[b];
  }
  return v;
}
double outside(P4 q, int &why, bool inD = false) {
  double z = -1.e5;
  for (int k : all) {
    double t = -q.x[k] - q.rad;
    if (t > z)
      z = t, why = k;
    if (inD && k) {
      double v = q.x[k] - 1 - alpha / 3 - q.rad;
      if (v > z)
        z = v, why = k + 8;
    }
  }
  if (z > 0 || inD)
    return z;
  P4 p = map_pt(q, 4, false);
  for (int k : all) {
    double t = -p.x[k] - p.rad;
    if (t > z)
      z = t, why = 4 + k;
  }
  return z;
}
bool forced(const P4 &x, int j, int k, double &gap, Witness &best) {
  P4 z = map_pt(x, k, false, true);
  double m = *min_element(z.x.begin(), z.x.end()) - z.rad;
  if (m <= gap)
    return false;
  int a[5]{};
  for (int h = 0; h < 5; h++)
    if (h != k) {
      m = min(m, outside(map_pt(z, h, true), a[h], h == 4));
      if (m <= gap)
        return false;
    }
  gap = m;
  best.k = k;
  best.j = j;
  best.why = -1;
  for (int h = 0; h < 5; h++)
    best.rule[h] = a[h];
  return true;
}
double no_choice(P4 x, Witness &best, double floor, int source, int budget) {
  int why = -1;
  double h = outside(x, why, source == 4);
  if (h > floor) {
    best.why = why;
    return h;
  }
  double z = floor;
  for (int i = 0; i < 5; i++) {
    if (i == source)
      continue;
    P4 y = map_pt(x, i, false);
    for (int j = 0; j < 5; j++)
      if (i != j) {
        if (budget == 1 && i != 4 && j != 4)
          continue;
        P4 t = map_pt(y, j, true, true);
        if (*min_element(t.x.begin(), t.x.end()) < t.rad + z)
          continue;
        for (int k = 0; k < 5; k++)
          if (k != j) {
            if (budget == 1 && k == 4)
              continue;
            if (forced(t, j, k, z, best))
              best.i = i;
          }
      }
  }
  return z;
}
bool witness(const Sample &s, Trail &ans, double &gap, int budget) {
  if (s.axis >= 0) {
    assert(0 <= s.apex && s.apex <= 1 && s.axis < 4);
    assert(s.arm == arm[s.apex][s.axis]);
  }
  P p = s.point();
  P4 y{};
  for (int i : all)
    y.x[i] = double(p[i][0]) / scale + double(p[i][1]) / scale * (1 + alpha);
  Trail t;
  t.s = s;
  double g = 1.e5;
  int opt[5];
  int len = s.choices(opt);
  for (int k = 0; k < len; k++) {
    int j = opt[k];
    P4 x = j < 0 ? y : map_pt(y, j, true);
    double h = no_choice(x, t.w[k], gap, j, budget);
    if (h <= gap)
      return false;
    g = min(g, h);
  }
  ans = t;
  gap = g;
  return true;
}
bool try_conflict(const Basis &a, Cut &c, int budget) {
  at_point(a);
  Trail best;
  double gap = pathgap;
  for (int tip : {0, 1}) {
    Sample s{};
    s.apex = tip;
    witness(s, best, gap, budget);
  }
  for (int i : {0, 1})
    for (int j : all)
      if (j != i) {
        Sample s{};
        s.apex = i;
        s.axis = j;
        s.arm = arm[i][j];
        witness(s, best, gap, budget);
      }
  for (Sample s : vector<Sample>{{2, {3, 5, 0, 1}}, {0, {0, 1, 5, 1}}, {0, {0, 3, 3, 1}}})
    witness(s, best, gap, budget);
  for (int j : all)
    for (int u : {1, 2})
      for (int v : {1, 2})
        for (int w : {1, 2}) {
          Sample s{};
          s.tip = j;
          s.den = 3;
          for (int l = 0; l < 3; l++)
            s.low[(j + l + 1) % 4] = l == 0 ? u : l == 1 ? v : w;
          witness(s, best, gap, budget);
        }
  if (gap < max(pathgap, .07 * alpha) && budget >= 3) {
    for (int j : all)
      for (int u : {1, 2, 3})
        for (int v : {1, 2, 3})
          for (int w : {1, 2, 3}) {
            Sample s{};
            s.tip = j;
            for (int l = 0; l < 3; l++)
              s.low[(j + l + 1) % 4] = l == 0 ? u : l == 1 ? v : w;
            witness(s, best, gap, budget);
          }
  }
  if (gap < max(pathgap, .04 * alpha) && budget >= 4) {
    for (int j : all)
      for (int u : {1, 3, 5, 7, 9})
        for (int v : {1, 3, 5, 7, 9})
          for (int w : {1, 3, 5, 7, 9})
            if (u + v + w <= 11 && max({u, v, w}) >= 5) {
              Sample s{};
              s.tip = j;
              for (int l = 0; l < 3; l++)
                s.low[(j + l + 1) % 4] = l == 0 ? u : l == 1 ? v : w;
              witness(s, best, gap, budget);
            }
  }
  if (gap < max(pathgap, .04 * alpha) && budget >= 4) {
    for (int j : all)
      for (int u = 1; u < 5; u++)
        for (int v = 1; v < 5; v++)
          for (int w = 1; w < 5; w++) {
            Sample s{};
            s.tip = j;
            s.den = 5;
            for (int l = 0; l < 3; l++)
              s.low[(j + l + 1) % 4] = l == 0 ? u : l == 1 ? v : w;
            witness(s, best, gap, budget);
          }
  }
  if (gap < max(pathgap, .03 * alpha) && budget >= 4) {
    for (int j : all)
      for (int u = 1; u < 6; u++)
        for (int v = 1; v < 6; v++)
          for (int w = 1; w < 6; w++) {
            Sample s{};
            s.tip = j;
            s.den = 6;
            for (int l = 0; l < 3; l++)
              s.low[(j + l + 1) % 4] = l == 0 ? u : l == 1 ? v : w;
            witness(s, best, gap, budget);
          }
  }
  if (gap <= pathgap)
    return false;
  c = clause(best);
  assert(c.used > 0);
  for (int k = 0; k < c.used; k++)
    if (value(c.acts[k], a) >= -pathgap / 10)
      return false;
  return true;
}
