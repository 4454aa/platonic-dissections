// Exhaustive verifier for oriented.md. C++17, no external inputs.
// Examine all even coordinate permutations and arbitrary real translations.
// An assertion or exception aborts the run. Accept only a normal PASS exit.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
using namespace std;
using V = array<int, 4>;
constexpr int prime = 30011;
int inv[prime];
int power(int x, int n) {
  int s = 1;
  for (; n; n /= 2, x = x * x % prime)
    if (n & 1)
      s = s * x % prime;
  return s;
}
vector<V> perm;
int mul[24][24], invp[24];
int no(const V &p) {
  int i = lower_bound(perm.begin(), perm.end(), p) - perm.begin();
  assert(i < 24 && perm[i] == p);
  return i;
}
V act(int p, V x) {
  V y;
  for (int i = 0; i < 4; i++)
    y[perm[p][i]] = x[i];
  return y;
}
void prepare() {
  for (int i = 1; i < prime; i++) {
    inv[i] = power(i, prime - 2);
    if (i * inv[i] % prime != 1)
      abort();
  }
  V p = {0, 1, 2, 3};
  do {
    perm.push_back(p);
  } while (next_permutation(p.begin(), p.end()));
  for (int i = 0; i < 24; i++)
    for (int j = 0; j < 24; j++) {
      for (int a = 0; a < 4; a++)
        p[a] = perm[i][perm[j][a]];
      mul[i][j] = no(p);
      if (mul[i][j] == 0)
        invp[i] = j;
    }
}
struct Test {
  int n, col[24][24];
  V d[24];
  Test(V labels) {
    n = 0;
    sort(labels.begin(), labels.end());
    do {
      d[n++] = labels;
    } while (next_permutation(labels.begin(), labels.end()));
    for (int i = 0; i < n; i++)
      for (int p = 0; p < 24; p++) {
        V r;
        for (int k = 0; k < 4; k++)
          r[k] = d[i][perm[p][k]];
        col[i][p] = find(d, d + n, r) - d;
        assert(col[i][p] < n);
      }
  }
};
int det4(int a[][4]) {
  int x0 = a[0][0] * a[1][1] - a[0][1] * a[1][0],
      x1 = a[0][0] * a[1][2] - a[0][2] * a[1][0],
      x2 = a[0][0] * a[1][3] - a[0][3] * a[1][0],
      x3 = a[0][1] * a[1][2] - a[0][2] * a[1][1],
      x4 = a[0][1] * a[1][3] - a[0][3] * a[1][1],
      x5 = a[0][2] * a[1][3] - a[0][3] * a[1][2];
  return x0 * (a[2][2] * a[3][3] - a[2][3] * a[3][2]) -
         x1 * (a[2][1] * a[3][3] - a[2][3] * a[3][1]) +
         x2 * (a[2][1] * a[3][2] - a[2][2] * a[3][1]) +
         x3 * (a[2][0] * a[3][3] - a[2][3] * a[3][0]) -
         x4 * (a[2][0] * a[3][2] - a[2][2] * a[3][0]) +
         x5 * (a[2][0] * a[3][1] - a[2][1] * a[3][0]);
}

int pc(int n) {
  int c = 0;
  for (; n; n &= n - 1)
    c++;
  return c;
}
int lowbit(int n) {
  if (n <= 0)
    abort();
  int i = 0;
  while (!(n & 1)) {
    i++;
    n >>= 1;
  }
  return i;
}

using Z = int64_t;
using Key = uint64_t;
using Ray = array<Z, 13>;
using Domain = vector<Ray>;
using Sig = vector<Z>;
using Poly = vector<pair<Key, int>>;
using System = vector<Poly>;
const int RADIX = 4;
struct Move {
  int p, m;
  V id;
};
Move a[7];
int nvars, ne;
long long countx[20];
void require(bool b) {
  if (!b)
    throw runtime_error("audit failed");
}
Ray primitive(Ray r) {
  Z g = 0;
  for (Z x : r)
    g = gcd(g, x);
  require(g);
  for (Z &x : r)
    x /= g;
  require(r[0] > 0 && r[0] < 100000000);
  for (Z x : r)
    require(0 <= x && x <= r[0]);
  return r;
}
// Each ray is (d, active entries of the non-vertex translations).
// Start with a direct product of simplices at d=1.
Domain initial(int j = 0) {
  if (j == 7) {
    Ray r{};
    r[0] = 1;
    return {r};
  }
  auto V = initial(j + 1);
  if (pc(a[j].m) == 1)
    return V;
  Domain W;
  for (auto r : V)
    for (int h : a[j].id)
      if (h > 0) {
        r[h] = 1;
        W.push_back(r);
        r[h] = 0;
      }
  sort(W.begin(), W.end());
  return W;
}
// Cut by the hyperplane whose values on the rays are s. In equality-only
// domains keep minimal supports, which include all extreme rays.
Domain section(const Domain &W, const Sig &s, bool extreme = true) {
  Domain V;
  for (int i = 0; i < W.size(); i++) {
    if (!s[i])
      V.push_back(W[i]);
    if (s[i] <= 0)
      continue;
    for (int j = 0; j < W.size(); j++)
      if (s[j] < 0) {
        Ray r{};
        for (int k = 0; k <= nvars; k++)
          r[k] = s[i] * W[j][k] - s[j] * W[i][k];
        V.push_back(primitive(r));
      }
  }
  sort(V.begin(), V.end());
  V.erase(unique(V.begin(), V.end()), V.end());
  if (!extreme)
    return V;
  vector<pair<int, Ray>> bymask;
  for (auto r : V) {
    int b = 0;
    for (int k = 1; k <= nvars; k++)
      if (r[k])
        b |= 1 << k;
    bymask.push_back({b, r});
  }
  sort(bymask.begin(), bymask.end());
  vector<int> kept;
  Domain result;
  for (auto [b, r] : bymask) {
    bool needed = true;
    for (int c : kept)
      if ((b & c) == c) {
        needed = false;
        break;
      }
    if (needed) {
      kept.push_back(b);
      result.push_back(r);
    }
  }
  sort(result.begin(), result.end());
  return result;
}
// Expand a determinant over formal exponent vectors packed into 4-bit fields.
// h>=0 replaces column h by ones. There are at most six rows.
struct Matrix {
  int n, col[12][7];
  Key val[12][7];
  int omit;
  Poly raw;
  Matrix(Test &t) {
    n = t.n;
    require(n <= 12);
    for (int i = 0; i < n; i++)
      for (int j = 0; j < 7; j++) {
        col[i][j] = t.col[i][a[j].p];
        val[i][j] = 0;
        for (int u = 0; u < 4; u++) {
          int h = a[j].id[u];
          if (h >= 0)
            val[i][j] += Key(t.d[i][u]) << (RADIX * h);
        }
      }
  }
  void expand(int i, int used, Key v, int sign) {
    if (i == n) {
      raw.emplace_back(v, sign);
      return;
    }
    for (int j = 0; j < 7; j++) {
      int c = col[i][j];
      if (c == omit || (used & (1 << c)))
        continue;
      expand(i + 1, used | (1 << c), v + val[i][j],
             pc(unsigned(used) >> (c + 1)) % 2 ? -sign : sign);
    }
    if (omit >= 0 && !(used & (1 << omit))) {
      expand(i + 1, used | (1 << omit), v,
             pc(unsigned(used) >> (omit + 1)) % 2 ? -sign : sign);
    }
  }
  Poly det(int h = -1) {
    omit = h;
    raw.clear();
    expand(0, 0, 0, 1);
    sort(raw.begin(), raw.end());
    Poly ans;
    for (size_t i = 0; i < raw.size();) {
      auto [z, k] = raw[i++];
      while (i < raw.size() && raw[i].first == z)
        k += raw[i++].second;
      if (k)
        ans.emplace_back(z, k);
    }
    return ans;
  }
};
Sig evaluate(Key z, const Domain &W) {
  Sig r(W.size());
  for (int j = 0; z; j++, z >>= RADIX) {
    int k = z & 15;
    if (k)
      for (int i = 0; i < W.size(); i++)
        r[i] += k * W[i][j];
  }
  return r;
}
Sig diff(const Sig &u, const Sig &v) {
  Sig d(u);
  for (int i = 0; i < d.size(); i++)
    d[i] -= v[i];
  return d;
}
bool crosses(const Sig &s) {
  bool pos = false, neg = false;
  for (Z x : s) {
    pos |= x > 0;
    neg |= x < 0;
  }
  return pos && neg;
}
Sig normalize(Sig s) {
  Z g = 0;
  for (Z x : s)
    g = gcd(g, x);
  for (Z x : s)
    if (x) {
      if (x < 0)
        g = -g;
      break;
    }
  for (Z &x : s)
    x /= g;
  return s;
}
// Each uncancelled exponential must coincide with one of the opposite sign.
// Pick a term with the fewest possible equality sections and branch on all.
void refine(const System &R, const Domain &W, set<Domain> &out,
            set<Domain> &seen) {
  if (!seen.insert(W).second)
    return;
  countx[7]++;
  bool fail = false;
  set<Sig> best;
  for (auto &T : R) {
    map<Sig, int> coeff;
    for (auto [z, m] : T)
      coeff[evaluate(z, W)] += m;
    vector<Sig> pos, neg;
    for (auto &[key, v] : coeff) {
      if (v > 0)
        pos.push_back(key);
      if (v < 0)
        neg.push_back(key);
    }
    if (pos.empty() && neg.empty())
      continue;
    for (int dir = 0; dir < 2; dir++) {
      for (auto &x : pos) {
        set<Sig> now;
        for (auto &y : neg) {
          auto s = diff(x, y);
          if (crosses(s))
            now.insert(normalize(s));
          if (fail && now.size() >= best.size())
            break;
        }
        if (now.empty())
          return;
        if (!fail || now.size() < best.size()) {
          fail = true;
          best = std::move(now);
        }
      }
      swap(pos, neg);
    }
  }
  if (!fail) {
    out.insert(W);
    return;
  }
  for (auto &s : best)
    refine(R, section(W, s), out, seen);
}
set<Domain> restrict_all(const System &R, const set<Domain> &choices) {
  set<Domain> out, seen;
  for (auto &W : choices)
    refine(R, W, out, seen);
  return out;
}
Test *d4, *d6;
void dump(const Domain &W) {
  cout << W.size() << ' ';
  for (auto &r : W)
    cout << r[0] << ' ';
  for (auto x : a) {
    cout << x.p << ' ';
    for (int h : x.id)
      for (auto &r : W)
        cout << (h < 0 ? Z(0) : r[h]) << ' ';
  }
  cout << '\n';
}
vector<int> evenp;
int evenidx[24], pback[24][7];
void eveninit() {
  for (int i = 0; i < 24; i++) {
    int k = 0;
    for (int j = 0; j < 4; j++)
      for (int m = 0; m < j; m++)
        k += perm[i][j] < perm[i][m];
    if (k % 2 == 0) {
      evenidx[i] = evenp.size();
      evenp.push_back(i);
    }
  }
}
// Three small coordinates near one vertex, plus the 12 even labels.
// Each row is a positive exact-one constraint. Propagate forced assignments.
bool localfast(const Domain &W, int stage) {
  vector<Sig> alpha;
  int w[7][4];
  Sig d;
  for (auto &r : W)
    d.push_back(r[0]);
  auto id = [](vector<Sig> &S, const Sig &v) {
    auto it = find(S.begin(), S.end(), v);
    if (it != S.end())
      return int(it - S.begin());
    int c = S.size();
    S.push_back(v);
    return c;
  };
  id(alpha, Sig(W.size()));
  id(alpha, d);
  for (int j = 0; j < 7; j++) {
    for (int k = 0; k < 4; k++) {
      Sig v;
      int h = a[j].id[k];
      for (auto &r : W)
        v.push_back(h < 0 ? 0 : r[h]);
      w[j][k] = id(alpha, v);
    }
    for (int g : evenp)
      pback[g][j] = evenidx[mul[invp[a[j].p]][g]];
  }
  int num = alpha.size();
  if (stage >= 3)
    for (int i = 0; i < num; i++)
      id(alpha, diff(d, alpha[i]));
  vector<Sig> Y;
  vector<vector<int>> sub(alpha.size(), vector<int>(num, -1));
  for (int i = 0; i < alpha.size(); i++)
    for (int j = 0; j < num; j++) {
      auto s = diff(alpha[i], alpha[j]);
      bool possible = *max_element(s.begin(), s.end()) > 0 ||
                      *min_element(s.begin(), s.end()) == 0;
      if (possible)
        sub[i][j] = id(Y, s);
    }
  int radix = Y.size();
  unordered_map<int64_t, int> labels;
  vector<array<int, 8>> eq;
  for (int x = 0; x < alpha.size(); x++)
    for (int y = 0; y < alpha.size(); y++)
      for (int z = 0; z < alpha.size(); z++) {
        if (stage < 2 && int(x > 0) + int(y > 0) + int(z > 0) > stage + 1)
          continue;
        bool ok = true;
        for (int k = 0; k < W.size(); k++)
          if (alpha[x][k] + alpha[y][k] + alpha[z][k] > 2 * d[k]) {
            ok = false;
            break;
          }
        if (!ok)
          continue;
        for (int g : evenp) {
          array<int, 8> r{};
          for (int j = 0; j < 7; j++) {
            int u = sub[x][w[j][perm[g][1]]];
            if (u < 0)
              continue;
            int v = sub[y][w[j][perm[g][2]]];
            if (v < 0)
              continue;
            int l = sub[z][w[j][perm[g][3]]];
            if (l < 0)
              continue;
            Z key = ((Z(u) * radix + v) * radix + l) * 12 + pback[g][j];
            r[++r[0]] = labels.emplace(key, labels.size()).first->second;
          }
          eq.push_back(r);
        }
      }
  vector<signed char> state(labels.size(), -1);
  bool moved = true;
  while (moved) {
    moved = false;
    for (auto &r : eq) {
      int ones = 0, free = 0;
      for (int k = 1; k <= r[0]; k++) {
        ones += state[r[k]] == 1;
        free += state[r[k]] < 0;
      }
      if (ones > 1 || (!ones && !free))
        return false;
      if (free && (ones || free == 1)) {
        moved = true;
        for (int k = 1; k <= r[0]; k++)
          if (state[r[k]] < 0)
            state[r[k]] = 1 - ones;
      }
    }
  }
  return true;
}

bool filter(const Domain &W, int last) {
  for (int i = 0; i <= last; i++) {
    countx[8 + i]++;
    if (!localfast(W, i))
      return false;
  }
  return true;
}
// Check the hypothesis of twogroups.md without presuming the actual centres.
// Map i to j by R x + b. If the permutation relation holds, the displacement
// b is fixed. Its entries are linear forms on the current parameter domain.
bool related(const Domain &W, int rot, int i, int j, int k, int l) {
  if (mul[rot][a[i].p] != a[j].p || mul[rot][a[k].p] != a[l].p)
    return false;
  for (auto &r : W) {
    auto value = [&](int t, int m) {
      int h = a[t].id[m];
      return h < 0 ? Z(0) : r[h];
    };
    for (int m = 0; m < 4; m++) {
      int g = perm[rot][m];
      if (value(j, g) - value(i, m) != value(l, g) - value(k, m))
        return false;
    }
  }
  return true;
}
bool covered_by_twogroups(const Domain &W) {
  for (int h : evenp)
    if (h != 0 && mul[mul[h][h]][h] == 0)
      for (int i = 0; i < 7; i++)
        for (int j = 0; j < 7; j++)
          if (i != j)
            for (int k = 0; k < 7; k++)
              if (k != i && k != j) {
                if (!related(W, h, i, j, j, k) || !related(W, h, i, j, k, i))
                  continue;
                V rest{};
                int m = 0;
                for (int b = 0; b < 7; b++)
                  if (b != i && b != j && b != k)
                    rest[m++] = b;
                for (int r : evenp)
                  if (r && mul[r][r] == 0) {
                    for (int t = 1; t <= 3; t++) {
                      V q = rest;
                      swap(q[1], q[t]);
                      if (related(W, r, q[0], q[1], q[1], q[0]) &&
                          related(W, r, q[0], q[1], q[2], q[3]) &&
                          related(W, r, q[0], q[1], q[3], q[2]))
                        return true;
                    }
                  }
              }
  return false;
}

// If necessary, also divide the domain by order comparisons of two components.
void finalcheck(const Domain &W, int depth = 0) {
  if (!filter(W, 3))
    return;
  if (covered_by_twogroups(W)) {
    countx[12]++;
    return;
  }
  if (depth < 6 && W.size() <= 8)
    for (int i = 1; i <= nvars; i++)
      for (int j = 1; j < i; j++) {
        Sig vals;
        for (auto &r : W)
          vals.push_back(r[i] - r[j]);
        if (!crosses(vals))
          continue;
        auto V = section(W, vals, false);
        if (V.size() > 16)
          continue;
        countx[14]++;
        finalcheck(V, depth + 1);
        for (int side : {-1, 1}) {
          auto U = V;
          for (int k = 0; k < W.size(); k++)
            if (vals[k] * side > 0)
              U.push_back(W[k]);
          finalcheck(U, depth + 1);
        }
        return;
      }
  countx[13]++;
  dump(W);
}
void trial() {
  nvars = 0;
  ne = 0;
  for (auto &x : a) {
    bool single = pc(x.m) == 1;
    ne += !single;
    for (int i = 0; i < 4; i++)
      x.id[i] = !(x.m >> i & 1) ? -1 : single ? 0 : ++nvars;
  }
  require(nvars <= 12 && ne > 0 && ne <= 3);
  countx[0]++;
  Matrix m(*d4);
  System R;
  for (int j = 0; j < 4; j++)
    R.push_back(m.det(j));
  auto W = restrict_all(R, {initial()});
  if (W.empty())
    return;
  countx[1]++;
  countx[2] += W.size();
  set<Domain> left;
  for (auto &V : W) {
    if (!filter(V, 3))
      continue;
    if (covered_by_twogroups(V)) {
      countx[12]++;
      continue;
    }
    left.insert(V);
  }
  if (left.empty())
    return;
  countx[5]++;
  countx[6] += left.size();
  Matrix u(*d6);
  W = restrict_all({u.det()}, left);
  if (W.empty())
    return;
  countx[3]++;
  countx[4] += W.size();
  for (auto &V : W)
    finalcheck(V);
}

struct Act {
  int p, m;
  bool operator<(const Act &b) const { return p != b.p ? p < b.p : m < b.m; }
};

int dest[24][16];
vector<int> ev;
vector<Act> extras;
// Support limits of the slice matrices, tested over the field with 30011
// elements.
struct Sub {
  int n, s[24], f[24][24];
  Sub(V t, int k) {
    n = 0;
    vector<V> orb;
    do {
      orb.push_back(t);
    } while (next_permutation(t.begin(), t.end()));
    n = orb.size();
    for (int i = 0; i < n; i++) {
      int mask = 0;
      for (int j = 0; j < 4; j++)
        if (orb[i][j] == k)
          mask |= 1 << j;
      s[i] = mask;
      for (int g = 0; g < 24; g++) {
        V a = act(invp[g], orb[i]);
        f[i][g] = find(orb.begin(), orb.end(), a) - orb.begin();
      }
    }
  }
  bool valid(const Act *A, int len, bool compatible) const {
    int b[24][25] = {};
    for (int i = 0; i < n; i++) {
      for (int j = 0; j < len; j++)
        if (!(A[j].m & ~s[i]))
          b[i][f[i][A[j].p]]++;
      b[i][n] = 1;
    }
    int rank = 0;
    for (int c = 0; c < n; c++) {
      int h = rank;
      while (h < n && !b[h][c])
        h++;
      if (h == n)
        continue;
      if (h != rank)
        swap(b[h], b[rank]);
      for (int i = rank + 1; i < n; i++)
        if (b[i][c]) {
          int r = prime - b[i][c] * inv[b[rank][c]] % prime;
          for (int k = c + 1; k <= n; k++)
            b[i][k] = (b[i][k] + r * b[rank][k]) % prime;
        }
      rank++;
    }
    if (rank == n)
      return false;
    if (compatible)
      for (int j = rank; j < n; j++)
        if (b[j][n])
          return false;
    return true;
  }
};
Sub *f6, *f12, *f12a;
Act A[7];
int len;
long long basket[25];
bool canonical() {
  for (int h = 1; h < 24; h++) {
    Act B[7];
    for (int i = 0; i < len; i++)
      B[i] = {A[i].p, dest[h][A[i].m]};
    int i = 0;
    while (i < len && B[i].m != 1)
      i++;
    int u = invp[mul[h][B[i].p]];
    for (int j = 0; j < len; j++)
      B[j].p = mul[h][mul[B[j].p][u]];
    sort(B, B + len,
         [](Act a, Act b) { return a.m != b.m ? a.m < b.m : a.p < b.p; });
    bool ok = true;
    for (int j = 0; j < len; j++)
      if (B[j].m != A[j].m)
        ok = false;
    if (ok && lexicographical_compare(B, B + len, A, A + len))
      return false;
  }
  return true;
}
bool corner() {
  int b[4][4] = {}, req[4] = {};
  for (int j = 0; j < len; j++) {
    int z = lowbit(A[j].m);
    int v = perm[invp[A[j].p]][z];
    b[z][v]++;
    if ((!j || A[j - 1].m != A[j].m) && (j == len - 1 || A[j + 1].m != A[j].m))
      req[v] = 1;
  }
  if (det4(b))
    return false;
  for (int i = 0; i < 4; i++) {
    int c = 0;
    for (int h = 0; h < 4; h++)
      c += req[h] * b[i][h];
    if (c > 1)
      return false;
  }
  return true;
}
bool sample() {
  basket[1]++;
  int e[4][4] = {}, s[4][4] = {};
  for (Act a : A)
    for (int i = 0; i < 4; i++)
      s[perm[a.p][i]][i]++;
  if (det4(s))
    return false;
  basket[2]++;
  for (Act a : A)
    for (int i = 0; i < 4; i++)
      if (!(a.m >> i & 1))
        e[i][perm[invp[a.p]][i]]++;
  if (det4(e))
    return false;
  basket[3]++;
  // rank([e 1])<4
  for (int j = 0; j < 4; j++) {
    int w[4];
    for (int i = 0; i < 4; i++) {
      w[i] = e[i][j];
      e[i][j] = 1;
    }
    if (det4(e))
      return false;
    for (int i = 0; i < 4; i++)
      e[i][j] = w[i];
  }
  basket[4]++;
  if (!f6->valid(A, 7, false))
    return false;
  basket[5]++;
  if (!f6->valid(A, 7, true))
    return false;
  basket[6]++;
  if (!f12->valid(A, 7, false))
    return false;
  basket[7]++;
  if (!f12a->valid(A, 7, false))
    return false;
  basket[8]++;
  for (int i = 0; i < 7; i++)
    a[i] = {A[i].p, A[i].m, {}};
  trial();
  return true;
}
void more(int i, int from) {
  if (i == 7) {
    sample();
    return;
  }
  for (int j = from; j < (int)extras.size(); j++) {
    A[i] = extras[j];
    more(i + 1, j);
  }
}
void anchor(int i) {
  if (i == len) {
    if (!corner() || !canonical())
      return;
    basket[0]++;
    more(len, 0);
    return;
  }
  for (int h : ev)
    if (A[i].m != A[i - 1].m || h > A[i - 1].p) {
      A[i].p = h;
      anchor(i + 1);
    }
}
int main() {
  prepare();
  eveninit();
  d4 = new Test({0, 0, 0, 1});
  d6 = new Test({0, 0, 1, 1});
  f6 = new Sub({0, 0, 1, 1}, 0);
  f12 = new Sub({0, 0, 1, 2}, 0);
  f12a = new Sub({0, 0, 1, 2}, 2);
  ev = evenp;
  for (int g = 0; g < 24; g++)
    for (int i = 0; i < 16; i++)
      for (int j = 0; j < 4; j++)
        if ((i >> j) & 1)
          dest[g][i] |= 1 << perm[g][j];
  for (int h : ev)
    for (int i = 1; i <= 15; i++)
      if (pc(i) > 1)
        extras.push_back({h, i});
  for (V C :
       vector<V>{{1, 1, 1, 3}, {1, 1, 2, 2}, {1, 1, 1, 2}, {1, 1, 1, 1}}) {
    fill(basket, basket + 25, 0);
    fill(countx, countx + 20, 0);
    len = 0;
    for (int i = 0; i < 4; i++)
      for (int j = 0; j < C[i]; j++)
        A[len++] = {0, 1 << i};
    anchor(1);
    cout << "multiplicities ";
    for (int v : C)
      cout << v;
    cout << "\nsupport";
    for (int i = 0; i < 9; i++)
      cout << ' ' << basket[i];
    cout << "\nrefinement";
    for (int i = 0; i <= 14; i++)
      cout << ' ' << countx[i];
    cout << endl;
    require(countx[0] == basket[8] && !countx[13]);
  }
  cout << "PASS" << endl;
  return 0;
}
