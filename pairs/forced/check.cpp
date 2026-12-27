#include "cases.hpp"
#include <set>
using Pack = array<Perm, 4>;
using Edge = pair<int, int>;

struct Proof {
  static constexpr int stop = 20;
  Marked q;
  bool chain;
  int chart, sign;
  array<int, stop + 1> count{}, split{}, near{};

  int cap[2][4]{};
  vector<Edge> forced;
  explicit Proof(Pack pack, bool chain) : q(pack), chain(chain) {
    int hit[2][4]{};
    for (int i : I)
      for (int j : I)
        if (q.other[j] == i)
          hit[q.label[i]][q.p[i][j]] = 1;
    set<Edge> mandatory;
    for (int i : I)
      for (int j : I)
        if (i != j && q.other[j] != i && hit[q.label[i]][q.p[i][j]]) {
          forced.push_back({i, j});
          mandatory.insert(minmax(i, j));
        }
    assert(forced.size() == 2);
    for (auto [i, j] : forced)
      assert(q.mate[i] != j || inv(q.move[i])[i] != j);
    if (chain) {
      assert(forced[0] == Edge(2, 3) && forced[1] == Edge(3, 0));
      assert(q.mate[0] == 3 && q.mate[1] == 2);
      assert(q.other[2] < 2 && q.other[3] < 2);
    } else {
      assert(forced[0].first == forced[1].second && forced[0].second == forced[1].first);
    }
    for (int a : {0, 1})
      for (int h : I)
        if (h != a) {
          set<Edge> e = mandatory;
          int r = 2;
          for (int i : I)
            if (q.label[i] == a) {
              r += q.p[i][q.mate[i]] == h;
              e.insert(minmax(i, q.r[i][h]));
            }
          if (e.size() > 2)
            r = 2;
          else if (e.size() == 2) {
            auto u = e.begin(), v = e.end();
            --v;
            if (u->first != v->first && u->first != v->second && u->second != v->first &&
                u->second != v->second)
              r = 2;
          }
          cap[a][h] = r;
        }
  }
  bool required(int k) const {
    for (auto [i, j] : forced)
      if (i != k && j != k)
        return true;
    return false;
  }
  void local() {
    // x_i in [0,1] rescaled to [-16,16].
    Form a = 32 * axis(0) - 16 * A, b = 32 * axis(1) - 16 * A, c = 32 * axis(2) - 16 * A;
    Form x = 32 * axis(3) - 16 * A, y = 32 * axis(4) - 16 * A, z = 32 * axis(5) - 16 * A;
    Point u{a, b, c, A - a - b - c};
    array<Point, 4> K{};
    K[0] = {Form{}, x, y, -x - y};
    K[1] = {-x, Form{}, z, x - z};
    K[2] = {-y, -z, Form{}, y + z};
    K[3] = {x + y, -x + z, -y - z, Form{}};
    array<Point, 4> v{};
    for (int i : I)
      for (int j : I)
        v[i][j] = u[j] + K[j][i];
    Form d = Band::ratio(1, 128) * A;
    Relax lp;
    Clauses clauses;
    for (int i : {0, 1}) {
      Clause t;
      for (int j : I)
        if (j != i) {
          lp.add(v[i][j] + d);
          t.push_back({v[i][j] - A + d});
        }
      List alt;
      auto p = q.move[i];
      for (int j : I)
        if (j != i)
          alt.push_back(v[i][j] - v[p[i]][p[j]] + d);
      t.push_back(alt);
      clauses.push_back(std::move(t));
    }
    for (int i : {2, 3}) {
      int k = i == 2 ? 3 : 0;
      for (int j : I)
        if (j != i)
          lp.add(int(j == k) * A - v[i][j] + d);
      int s = q.other[i];
      assert(s < 2);
      clauses.push_back(
          {{Band::ratio(3, 4) * A - v[s][i] + d}, {-Band::ratio(1, 4) * A - u[s] + d}});
    }
    Search search(clauses);
    assert(search.prove(lp));
  }
  bool exclude(const Chart &g) {
    for (int i : I)
      if (required(i) && !g.exceptional(i))
        return true;
    const Band t[4] = {0, Band::ratio(3, 20), Band::ratio(1, 3), Band::ratio(1, 2)};
    for (int j = 0; j < 3; ++j) {
      Cover cover(q, g, t[j], t[j + 1]);
      auto &d = cover.d;
      for (int i : I)
        if (required(i))
          d.exceptional(i);
      d.bounds();
      for (int a : {0, 1})
        for (int k : I) {
          Band w = (a == k ? 0 : Band::ratio(2, cap[a][k]));
          cover.cap(a, k, w);
        }
      for (auto [i, l] : forced) {
        Pos z{};
        z[l] = 1;
        auto [x, err] = d.source(i, z, 1);
        d.inside(x, err);
        Band u = Band::ratio(max(cap[0][2], cap[1][2]), 2),
             v = Band::ratio(max(cap[0][3], cap[1][3]), 2);
        d.lp.add(u * x[2] + v * x[3] - T + (u + v) * err);
        for (int a : {0, 1}) {
          u = Band::ratio(cap[a][2], 2);
          v = Band::ratio(cap[a][3], 2);
          d.lp.add(u * x[2] + v * x[3] + t[j + 1] * x[1 - a] - T + (u + v + t[j + 1]) * err);
        }
      }
      if (j == 2)
        d.center();
      Relax lp = d.lp;
      if (lp.impossible())
        continue;
      for (int a : {0, 1})
        for (int k : I)
          if (a != k)
            cover.cap(a, k, Band::ratio(1, 4));
      Search search(cover.clauses);
      if (!search.prove(d.lp))
        return false;
    }
    return true;
  }
  void visit(Quad q, int depth) {
    ++count.at(depth);
    if (depth >= 3) {
      Chart g(q, chart, depth, sign);
      if (g.close(Band::ratio(1, 4096))) {
        ++near.at(depth);
        return;
      }
      if (exclude(g))
        return;
    }
    ++split.at(depth);
    if (depth == stop) {
      cerr << "unproved " << chart << " " << sign << " ";
      for (auto a : q)
        cerr << a << ",";
      cerr << endl;
      exit(1);
    }
    for (int b = 0; b < 8; ++b) {
      Quad r{};
      int k = 0;
      for (int i : I) {
        r[i] = 2 * q[i];
        if (i != chart)
          r[i] += (b >> k++) & 1 ? 1 : -1;
      }
      visit(r, depth + 1);
    }
  }
  void run() {
    if (chain)
      local();
    for (int i : I)
      for (int t : {-1, 1}) {
        chart = i;
        sign = t;
        Quad q{};
        q[i] = 1;
        visit(q, 0);
      }
    for (int i = 0; i <= stop; ++i)
      assert(count[i] == (i ? 8 * split[i - 1] : 8));
    assert(split[stop] == 0);
  }
};
int main() {
  string kind;
  while (cin >> kind) {
    assert(kind == "chain" || kind == "reverse");
    Pack p;
    for (auto &a : p) {
      string s;
      cin >> s;
      assert(s.size() == 4);
      for (int j : I)
        a[j] = s[j] - '0';
    }
    Proof t(p, kind == "chain");
    t.run();
    cout << kind;
    for (auto &a : p) {
      cout << " ";
      for (auto i : a)
        cout << i;
    }
    cout << endl;
  }
}
