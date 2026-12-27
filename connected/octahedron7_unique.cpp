// O7-mixed.md. Displacements with a unique largest absolute coordinate.
// Compile with any C++17 compiler.
// No external libraries, files, solver, or floating point operations.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using namespace std;
using V = array<int, 4>;
using Table = array<int, 7>;
using Tables = vector<Table>;

void require(bool ok, const char *message) {
  if (!ok)
    throw runtime_error(message);
}

// The first 24 elements are the maps x -> sign(p) * p(x).
// The remaining 24 maps are their negatives. ax gives the corresponding
// signed coordinate permutation in three-dimensional orthonormal axes.
vector<V> perm;
int sign_of[48], product[48][48], axes[48], ax[48][3];
void prepare() {
  perm.reserve(48);
  V p = {0, 1, 2, 3};
  do {
    int s = 1;
    for (int i = 0; i < 4; ++i)
      for (int j = 0; j < i; ++j)
        if (p[j] > p[i])
          s = -s;
    sign_of[perm.size()] = s;
    perm.push_back(p);
  } while (next_permutation(p.begin(), p.end()));
  for (int i = 0; i < 24; i++) {
    sign_of[24 + i] = -sign_of[i];
    perm.push_back(perm[i]);
  }
  for (int g = 0; g < 48; ++g)
    for (int h = 0; h < 48; ++h) {
      for (int j = 0; j < 4; ++j)
        p[j] = perm[g][perm[h][j]];
      int id = int(find(perm.begin(), perm.end(), p) - perm.begin());
      require(id < 24, "missing product");
      product[g][h] = id + ((g / 24) ^ (h / 24)) * 24;
    }
  for (int g = 0; g < 48; g++) {
    for (int j = 0; j < 3; j++) {
      V t = {};
      for (int i = 0; i < 4; i++)
        t[perm[g][i]] = sign_of[g] * (i == 0 || i == j + 1 ? 1 : -1);
      int q = 1;
      while (t[q] != t[0])
        q++;
      ax[g][j] = q * t[0];
    }
    axes[g] = ax[g][0];
  }
}

int det3(int t[3][3]) {
  return t[0][0] * (t[1][1] * t[2][2] - t[1][2] * t[2][1]) +
         t[0][1] * (t[1][2] * t[2][0] - t[1][0] * t[2][2]) +
         t[0][2] * (t[1][0] * t[2][1] - t[1][1] * t[2][0]);
}
bool axissingular(const Table &t) {
  int a[3][3] = {}, b[3][3] = {};
  for (int g : t)
    for (int j = 0; j < 3; j++) {
      int i = ax[g][j];
      a[abs(i) - 1][j]++;
      b[abs(i) - 1][j] += i > 0 ? 1 : -1;
    }
  return !det3(a) || !det3(b);
}
int determinant(const array<V, 4> &z) {
  int val = 0;
  for (int g = 0; g < 24; ++g) {
    int t = sign_of[g];
    for (int j = 0; j < 4; ++j)
      t *= z[perm[g][j]][j];
    val += t;
  }
  return val;
}

bool singular(const Table &table) {
  // The sum on eight signed directions at frequency zero splits
  // over the symmetric and antisymmetric subspaces.
  array<V, 4> even{}, odd{};
  for (int g : table)
    for (int j = 0; j < 4; ++j) {
      ++even[perm[g][j]][j];
      odd[perm[g][j]][j] += sign_of[g];
    }
  return determinant(even) == 0 || determinant(odd) == 0;
}

struct CandidateTables {
  int h;
  Table table{};
  Tables kept;
  int tested = 0, axis_count = 0;
  void generate(int pos) {
    if (pos == 7) {
      ++tested;
      if (axissingular(table)) {
        axis_count++;
        if (singular(table))
          kept.push_back(table);
      }
      return;
    }
    // For h=1 take +1,+2,+3,-3,-2,-1.
    // For h=2 take +1 twice in E and +1,+2,+3,-3,-2 in F.
    int desired = 0;
    if (h == 2 && pos == 1)
      desired = 1;
    else
      desired = pos - h < 3 ? pos - h + 1 : pos - h - 6;
    for (int g = 0; g < 48; ++g) {
      if (axes[g] != desired || (h == 2 && pos == 1 && g == 0))
        continue;
      table[pos] = g;
      generate(pos + 1);
    }
  }
  CandidateTables(int first_size) : h(first_size) {
    generate(1);
    cout << "unique h=" << h << " enumerated=" << tested
         << " axis=" << axis_count << " singular=" << kept.size() << endl;
  }
};

// Exact cover. Every equation asks for exactly one of its variables to be true.
// Return -1 if a node budget is exhausted. Such tables must survive this test.
struct ExactCover {
  struct List {
    int size = 0;
    int data[7];
    int *begin() { return data; }
    int *end() { return data + size; }
    void push_back(int x) {
      require(size < 7, "more than seven incidences");
      data[size++] = x;
    }
  };
  vector<List> rows, incidence;
  vector<int> value, trail;
  int budget;
  ExactCover(int columns, int equations, int limit)
      : rows(equations), incidence(columns), value(columns, -1), budget(limit) {
  }
  void add(int row, int x) {
    rows[row].push_back(x);
    incidence[x].push_back(row);
  }
  void assign(int x, int v) {
    require(value[x] == -1, "value assigned twice");
    value[x] = v;
    trail.push_back(x);
  }
  bool inspect(int i) {
    int ones = 0, free = 0, last = -1;
    for (int x : rows[i]) {
      if (value[x] == 1)
        ++ones;
      if (value[x] == -1) {
        ++free;
        last = x;
      }
    }
    if (ones > 1 || ones + free == 0)
      return false;
    if (ones == 1) {
      for (int x : rows[i])
        if (value[x] == -1)
          assign(x, 0);
    } else if (free == 1)
      assign(last, 1);
    return true;
  }
  bool propagate(size_t pos) {
    for (; pos < trail.size(); ++pos)
      for (int r : incidence[trail[pos]])
        if (!inspect(r))
          return false;
    return true;
  }
  int branch() {
    if (budget == 0)
      return -1;
    --budget;
    int best = -1, count = 100;
    for (int r = 0; r < int(rows.size()); ++r) {
      int free = 0;
      for (int x : rows[r])
        if (value[x] == -1)
          ++free;
      if (free && free < count) {
        count = free;
        best = r;
        if (count == 2)
          break;
      }
    }
    if (best == -1)
      return 1;
    size_t mark = trail.size();
    for (int x : rows[best])
      if (value[x] == -1) {
        assign(x, 1);
        if (propagate(mark)) {
          int answer = branch();
          if (answer)
            return answer;
        }
        while (trail.size() > mark) {
          value[trail.back()] = -1;
          trail.pop_back();
        }
      }
    return 0;
  }
  int solve() {
    for (int i = 0; i < int(rows.size()); ++i)
      if (!inspect(i))
        return 0;
    if (!propagate(0))
      return 0;
    return branch();
  }
};

// Parameters (a,c) represented by (a*d,c*d,d) with integer entries.
// A cell is the relative interior of a triangle, segment, or point.
// A position is an affine function, stored by its four tangent coordinates
// at each vertex, scaled by that vertex's denominator.
using Parameter = array<int, 3>;
using Region = vector<Parameter>;
using Position = array<int, 12>;

using Axis = std::array<int, 3>;
Axis turn(int q, Axis t) {
  Axis y = {};
  for (int i = 0; i < 3; i++) {
    int j = ax[q][i];
    y[abs(j) - 1] = j > 0 ? t[i] : -t[i];
  }
  return y;
}
int dot7(Axis a, Axis b) {
  return std::inner_product(a.begin(), a.end(), b.begin(), 0);
}
int ip(int x) { return x > 0 ? 1 : x < 0 ? -1 : 0; }
// One bit for each side of each of the nine reflection planes.
vector<Axis> normals;
void init_normals() {
  for (int a = -1; a <= 1; a++)
    for (int b = -1; b <= 1; b++)
      for (int c = -1; c <= 1; c++) {
        int v = abs(a) + abs(b) + abs(c);
        if (v == 1 || v == 2)
          normals.push_back({a, b, c});
      }
  require(normals.size() == 18, "normal count");
}
struct Walls {
  bool impossible = false;
  int E = 0, F = 0;
  Walls(const Table &t, int h, const Region &reg) {
    for (int i = 0; i < 7; i++)
      for (int j = 0; j < i; j++) {
        if ((i < h) != (j < h))
          continue;
        int g = 0;
        while (product[t[j]][g] != t[i])
          g++;
        if (g < 24 || product[g][g] != 0 || g == 24)
          continue;
        Axis w = {1, 2, 3}, n = turn(g, w);
        for (int k = 0; k < 3; k++)
          n[k] = ip(n[k] - w[k]);
        int s = n[0];
        if (i < h) {
          require(!s, "E mirror must fix axis");
          for (auto [a, c, d] : reg) {
            int b = ip(-dot7(n, {d, a - c, a + c - d}));
            if (s && b && s != b)
              throw logic_error("split region");
            if (b)
              s = b;
          }
          if (!s)
            impossible = true;
        } else
          require(s, "F mirror must move axis");
        for (int &v : n)
          v *= s;
        if (s) {
          int k = find(normals.begin(), normals.end(), n) - normals.begin();
          require(k < 18, "missing normal");
          (i < h ? E : F) |= 1 << k;
        }
      }
  }
  // Exclude a half-space sign only if it contradicts all N above the
  // lower bound, throughout the relative interior of the region.
  static int forbidden(const Region &reg, const Position &p, int g, int lower) {
    int mask = 0;
    for (int k = 0; k < 18; k++) {
      auto n = normals[k];
      int slope = dot7(n, turn(g, {-1, 0, 0}));
      if (slope > 0)
        continue;
      bool yes = false, strict = slope < 0;
      for (int j = 0; j < (int)reg.size(); j++) {
        int v = dot7(
            n, turn(g, {p[4 * j] + p[4 * j + 1] - lower * reg[j][2],
                        p[4 * j] - p[4 * j + 2], p[4 * j] - p[4 * j + 3]}));
        yes |= v > 0;
        strict |= v < 0;
      }
      if (!yes && (strict || dot7(n, turn(g, {7, 2, 1})) < 0))
        mask |= 1 << k;
    }
    return mask;
  }
};

Position step(Position x, const Position &v, int s) {
  for (int i = 0; i < 12; ++i)
    x[i] += s * v[i];
  return x;
}

struct Patch {
  Region region;
  Position shift[48]{};
  vector<Position> positions;
  map<Position, int> index;
  vector<array<int, 3>> edges;
  vector<array<int, 2>> forbidden;
  // Mark positions that stay in [0,2-2c) in each tangent coordinate.
  bool known(const Position &x) const {
    for (int r = 0; r < int(region.size()); ++r)
      for (int i = 0; i < 4; ++i)
        if (x[4 * r + i] < 0 ||
            x[4 * r + i] > 2 * (region[r][2] - region[r][1]))
          return false;
    for (int i = 0; i < 4; i++) {
      bool less = false;
      for (int r = 0; r < int(region.size()); r++)
        if (x[4 * r + i] < 2 * (region[r][2] - region[r][1]))
          less = true;
      if (!less)
        return false;
    }
    return true;
  }
  bool possible(const Position &x) const {
    // Exclude a point only if a coordinate is nonpositive at every
    // vertex and strictly negative at one. Then it is strictly negative
    // throughout the relative interior.
    for (int i = 0; i < 4; ++i) {
      bool negative = false, positive = false;
      for (int r = 0; r < int(region.size()); ++r) {
        if (x[4 * r + i] < 0)
          negative = true;
        if (x[4 * r + i] > 0)
          positive = true;
      }
      if (negative && !positive)
        return false;
    }
    return true;
  }
  void insert(const Position &x) {
    if (index.emplace(x, int(positions.size())).second)
      positions.push_back(x);
  }
  Patch(const Region &r, int depth, bool extra, bool grid) : region(r) {
    for (int q = 0; q < 48; ++q)
      for (int j = 0; j < int(region.size()); ++j) {
        auto [a, c, d] = region[j];
        V v = {a, d - a, -c, c - d};
        for (int i = 0; i < 4; ++i)
          shift[q][4 * j + i] = (i < 2 ? 1 : -1) * sign_of[q] * v[perm[q][i]];
      }
    if (grid) {
      // At C, the size in these doubled coordinates is at least 7.
      for (int d = 0; d <= depth; ++d)
        for (int a = 0; a <= d; ++a)
          for (int b = 0; b <= d; ++b)
            insert(Position{a, d - a, b, d - b});
    } else {
      insert(Position{});
      if (extra) {
        for (int i = 0; i < 2; ++i)
          for (int k = 2; k < 4; ++k)
            for (int col = 0; col < 10; col++) {
              Position x{};
              for (int j = 0; j < int(region.size()); ++j) {
                auto [a, c, d] = region[j];
                int f[] = {a,     c,         d,     a - c, d - a,
                           d - c, d - a - c, 2 * c, 2 * a, d - 2 * c};
                x[4 * j + i] = x[4 * j + k] = f[col];
              }
              insert(x);
            }
      }
      int start = 0;
      for (int layer = 0; layer < depth; ++layer) {
        int end = int(positions.size());
        for (int t = start; t < end; ++t)
          for (const auto &v : shift)
            for (int s : {1, -1}) {
              Position x = step(positions[t], v, s);
              if (known(x))
                insert(x);
            }
        start = end;
      }
    }
    for (int t = 0; t < int(positions.size()); ++t)
      for (int q = 0; q < 48; ++q) {
        Position x = step(positions[t], shift[q], 1);
        if (possible(x))
          edges.push_back({t, index.count(x) ? index.at(x) : -1, q});
        x = step(positions[t], shift[q], -1);
        if (possible(x) && !index.count(x))
          edges.push_back({-1, t, q});
      }
    for (auto [i, j, q] : edges) {
      Position u = i >= 0 ? positions[i] : step(positions[j], shift[q], -1);
      Position v = j >= 0 ? positions[j] : step(positions[i], shift[q], 1);
      int lower = region.size() == 1 ? 3 : 1;
      forbidden.push_back({Walls::forbidden(region, u, q, lower),
                           Walls::forbidden(region, v, q, lower)});
    }
  }
  int solve(const Table &table, int h) const {
    Walls walls(table, h, region);
    if (walls.impossible)
      return 0;
    ExactCover solver(int(edges.size()), 48 * int(positions.size()), 5000);
    for (int id = 0; id < int(edges.size()); ++id) {
      auto [i, j, q] = edges[id];
      if ((forbidden[id][0] & walls.E) || (forbidden[id][1] & walls.F))
        continue;
      if (i >= 0)
        for (int k = 0; k < h; ++k)
          solver.add(48 * i + product[table[k]][q], id);
      if (j >= 0)
        for (int k = h; k < 7; ++k)
          solver.add(48 * j + product[table[k]][q], id);
    }
    return solver.solve();
  }
};

void check(const CandidateTables &source, const string &tag,
           const Region &region) {
  if (source.kept.empty())
    return;
  bool grid = tag == "C";
  Tables pool = source.kept;
  cout << "  " << tag << " kept " << pool.size() << flush;
  for (int level = 1; level <= 5 && !pool.empty(); ++level) {
    int layer = level <= 2 ? level : level - 2;
    bool extra = level > 2 && !grid;
    if (grid)
      layer = level;
    Patch patch(region, layer, extra, grid);
    Tables next;
    for (const auto &table : pool) {
      int answer = patch.solve(table, source.h);
      if (answer)
        next.push_back(table);
    }
    pool.swap(next);
    cout << " " << pool.size() << "[" << patch.positions.size() << "]" << flush;
  }
  cout << endl;
  require(pool.empty(), "surviving table");
}
} // namespace

int main() {
  prepare();
  init_normals();
  Parameter A = {0, 0, 1}, B = {1, 0, 2}, C = {1, 1, 2};
  for (int h = 1; h <= 2; ++h) {
    CandidateTables other(h);
    check(other, "ABC", {A, B, C});
    check(other, "AB", {A, B});
    check(other, "BC", {B, C});
    check(other, "AC", {A, C});
    check(other, "B", {B});
    check(other, "C", {C});
  }

  cout << "PASS all unique-axis displacements excluded." << endl;
}
