// Exact three-variable interval check for inversion.md.
// Coefficients have scale N, squared distances and K have scale M = N*N.
// Every ratio test is performed by integer cross-multiplication.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
using namespace std;
using i64 = int64_t;
using i128 = __int128_t;
constexpr i64 N = 1 << 17, M = N * N;
// Enclosures with a common implicit denominator.
struct I {
  i64 a, b;
  I(i64 a = 0) : a(a), b(a) {}
  I(i64 a, i64 b) : a(a), b(b) {}
};
I operator+(I x, I y) { return I(x.a + y.a, x.b + y.b); }
I operator-(I x, I y) { return I(x.a - y.b, x.b - y.a); }
I operator*(i64 n, I x) {
  assert(n >= 0);
  return {n * x.a, n * x.b};
}
I sq(I x) {
  i64 p = x.a * x.a, q = x.b * x.b;
  return {x.a * x.b <= 0 ? 0 : min(p, q), max(p, q)};
}
i128 mul(i64 x, i64 y) { return i128(x) * y; }
i128 sq128(i64 x) { return mul(x, x); }
bool lessRatio(I a, I b, I c, int n) {
  return b.a > 0 && c.a > 0 && sq128(100 * a.b) < mul(b.a, c.a) * n * n;
}
bool moreRatio(I a, I b, I c, int n) {
  return a.a > 0 && sq128(100 * a.a) > mul(b.b, c.b) * n * n;
}
// Rule (4), using upper bounds for 1+a and 1+b on a 1/100 grid.
bool nearRay(I A, I B, I C, I u, I v, I r) {
  if (!lessRatio(A, u, v, 110) || !lessRatio(B, u, r, 110))
    return false;
  if (!lessRatio(C, v, r, 191) || !moreRatio(C, v, r, 151))
    return false;
  for (int a = 0; a <= 10; ++a)
    if (lessRatio(A, u, v, 100 + a) && lessRatio(B, u, r, 110 - a))
      return true;
  return false;
}
using P4 = array<int, 4>;
using I4 = array<I, 4>;
long long nodes = 0, hard = 0, angles = 0;
int dep = 0;
bool check(i64 b, i64 d, i64 f, i64 t, int depth) {
  ++nodes;
  dep = max(dep, depth);
  if (9 * b >= 4 * N || d > b + t)
    return true;
  // The parameters p,h,q of section 1.
  I p(b, b + t), h(d, d + t), q(f, f + t);
  I4 a = {2 * N + p - q, N - 3 * p + q, p + h, p - h};
  a[3].a = max(a[3].a, i64(0));
  if (3 * a[0].b <= 5 * N || a[1].b < a[2].a || a[0].b < a[1].a)
    return true;
  I k = 2 * sq(p) + sq(q - 2 * p) + sq(h) - N * q;
  if (2 * k.b < -M)
    return true;
  I4 z;
  for (int i = 0; i < 4; ++i)
    z[i] = M + k + N * (a[i] - p);
  if (z[0].a > 4 * M)
    return true;
  I L = M + 2 * k;
  for (int i = 0; i < 4; ++i) {
    if (z[i].b < 0)
      return true;
    z[i].a = max(z[i].a, i64(0));
  }
  if (L.b < 0 || sq128(L.b) < mul(z[2].a, z[3].a))
    return true;
  // Each s is pi^{-1}: Z_j = X_{s[j]}.
  P4 s = {0, 1, 2, 3};
  do {
    if (s[0] == 0 || (s[0] == 3 && s[3] == 0))
      continue;
    if (s[1] == 1 && 20 * (b + t) <= N)
      continue; // analytic section 4
    int i = 1;
    while (s[i])
      ++i;
    I r;
    for (int j = 0; j < 4; ++j)
      if (s[j] != j)
        r = r + sq(a[j] - a[s[j]]);
    r = {r.a / 2, min((r.b + 1) / 2, 4 * M)};
    if (r.a > r.b)
      continue;
    I B = r - N * (a[0] - a[i]); // left side in (2)
    if (B.b <= 0 || sq128(B.b) < mul(z[i].a, r.a))
      continue;
    ++hard;
    bool bad = false;
    for (int j = 1; j < 4; ++j)
      if (j != i) {
        I A = z[i] + z[j] - M, C = r + N * (a[j] - a[s[j]]);
        if (nearRay(A, B, C, z[i], z[j], r)) {
          bad = true;
          ++angles;
          break;
        }
      }
    if (bad)
      continue;
    // No contradiction for this s yet. All permutations are checked again
    // in each subbox.
    if (t <= 1) {
      cerr << "unresolved " << b << " " << d << " " << f << " / " << N
           << " permutation ";
      for (int j : s)
        cerr << j;
      cerr << '\n';
      return false;
    }
    t /= 2;
    for (int j = 0; j < 8; ++j)
      if (!check(b + t * (j & 1), d + t * ((j >> 1) & 1), f + t * (j >> 2), t,
                 depth + 1))
        return false;
    return true;
  } while (next_permutation(s.begin(), s.end()));
  return true;
}
int main() {
  bool pass = check(0, 0, -N, N, 0) && check(0, 0, 0, N, 0);
  if (!pass)
    return 1;
  cout << "denominator=" << N << " boxes=" << nodes << " depth=" << dep << '\n';
  cout << "angular exclusions=" << angles << " attempts=" << hard << '\n';
  cout << "PASS\n";
}
