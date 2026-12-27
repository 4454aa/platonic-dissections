// Exact finite proof of the first-order diameter gap.
// A clause means that the conjunction of its signed literals is impossible.
// Positive i means form[i]>=0. Negative -i means form[i]<0.
#include "faces.hpp"
using Lits = vector<int>;

struct Totals {
  long long branches = 0, cycles = 0, cuts = 0, faces = 0, lattice = 0, conflicts = 0;
  int depth = 0;
};

struct Task {
  Model m;
  int ix, pure, branch;
  Totals &stats;
  Faces face{m};
  Dict start, d;

  struct Var {
    Form f;
    int sign = 0, rank = -1, level = -1, reason = -1, cost = 0;
    Z activity = 0, frequency = 0;
  };
  struct Snapshot {
    Dict d;
    int rank;
  };
  vector<Snapshot> decisions;
  vector<Var> vars{Var{}};
  map<Form, int> index;
  vector<int> trail;
  // Maps each slack introduced after the base system to an assigned literal.
  vector<int> source;
  vector<Lits> clauses;
  vector<int> geometric;

  Task(Pack p, int k, int branch, int ix, int pure, Totals &stats)
      : m(p, k, branch), ix(ix), pure(pure), branch(branch), stats(stats) {
    d = start = m.start();
    source.assign(d.ids, 0);
  }

  bool lattice(const Vec &x, Clause &out) {
    // replay.py has already verified this pack's integer witness, if any.
    if (pure < 0)
      return false;
    assert(m.mode == 3 && pure < 4);
    int e = pure;
    Vec t{1, 1, 0, e != 0, e != 1, e == 2, 0, 0, e == 1, e == 2, e == 2, 1};
    for (int i = 0; i < N; i++)
      if (x[i] != t[i] * x[11])
        return false;
    for (int i = 0; i < 11; i++)
      out.push_back({axis(i) - int(t[i]) * M, 2});
    ++stats.lattice;
    return true;
  }
  void minimize(Clause &c) {
    // Drop only conditions implied by the base constraints and the rest.
    stable_sort(c.begin(), c.end(),
                [](const Cond &x, const Cond &y) { return x.cost() < y.cost(); });
    for (int i = int(c.size()) - 1; i >= 0; i--) {
      Dict d = start;
      for (int j = 0; j < int(c.size()); j++)
        if (i != j) {
          const auto &k = c[j];
          d.add(k.f, k.kind == 1);
          if (k.kind == 2)
            d.add(-k.f);
        }
      auto e = c[i];
      if (e.kind == 2) {
        Dict t = d;
        t.add(e.f, true);
        if (t.feasible())
          continue;
      }
      d.add(-e.f, e.kind != 1);
      if (!d.feasible())
        c.erase(c.begin() + i);
    }
  }
  int atom(Form f) {
    assert(vars.size() < 100000);
    auto [it, first] = index.emplace(f, int(vars.size()));
    if (first) {
      vars.push_back(Var{f});
      vars.back().cost = Cond{f, 0}.cost();
    }
    return it->second;
  }
  static void normalize(Lits &c) {
    sort(c.begin(), c.end());
    c.erase(unique(c.begin(), c.end()), c.end());
  }
  int add_clause(Lits c) {
    normalize(c);
    for (int l : c)
      vars.at(abs(l)).frequency++;
    int num = int(clauses.size());
    clauses.push_back(std::move(c));
    return num;
  }
  bool discover(const Vec &x) {
    Clause c;
    if (!lattice(x, c)) {
      if (face.run(x, c))
        ++stats.faces;
      else {
        Board board(m, x);
        if (!board.run()) {
          if (!face.later(x, c)) {
            Board deeper(m, x, 6);
            if (!deeper.run()) {
              cerr << "unproved case " << ix << " branch " << branch << " point " << x << endl;
              return false;
            }
            c = std::move(deeper.conflict);
          } else
            ++stats.faces;
        } else
          c = std::move(board.conflict);
      }
    }
    minimize(c);
    Lits cl;
    for (auto [f, k] : c) {
      assert(k == 2 ? eval(f, x) == 0 : eval(f, x) >= k);
      if (k == 1)
        cl.push_back(-atom(-f));
      else {
        cl.push_back(atom(f));
        if (k == 2)
          cl.push_back(atom(-f));
      }
    }
    geometric.push_back(add_clause(std::move(cl)));
    ++stats.cuts;
    return true;
  }

  void assign(int l, int reason) {
    auto &a = vars.at(abs(l));
    assert(a.sign == 0);
    if (reason >= 0) {
      // All the other literals in this forbidden conjunction already hold.
      bool found = false;
      for (int t : clauses.at(reason)) {
        if (t == -l)
          found = true;
        else
          assert(vars.at(abs(t)).sign == t);
      }
      assert(found);
    } else
      assert(!decisions.empty() && decisions.back().rank == int(trail.size()));
    a.rank = int(trail.size());
    a.level = int(decisions.size());
    a.reason = reason;
    a.sign = l;
    trail.push_back(l);
    int id = d.ids;
    d.add(l < 0 ? -a.f : a.f, l < 0);
    if (id < d.ids) {
      if (source.size() <= unsigned(id))
        source.resize(id + 1);
      source[id] = l;
    }
  }
  void back(int level) {
    assert(0 <= level && level < int(decisions.size()));
    d = std::move(decisions[level].d);
    while (int(trail.size()) > decisions[level].rank) {
      int l = trail.back();
      trail.pop_back();
      vars[abs(l)].sign = 0;
    }
    decisions.resize(level);
  }
  int propagate() {
    bool changed;
    do {
      changed = false;
      for (int i = 0; i < int(clauses.size()); i++) {
        int free = 0;
        for (int l : clauses[i]) {
          int s = vars[abs(l)].sign;
          if (s == -l || (!s && free)) {
            free = INT_MIN;
            break;
          }
          if (!s)
            free = l;
        }
        if (!free)
          return i;
        if (free != INT_MIN) {
          assign(-free, i);
          changed = true;
        }
      }
    } while (changed);
    return -1;
  }
  Lits core() {
    // Dict::check_certificate verified the weighted sum of original slacks.
    // Check that every non-base slack used there has precisely this origin.
    auto &r = d.y.at(d.conflict);
    Lits c;
    auto collect = [&](int id) {
      if (id < start.ids)
        return;
      int l = source.at(id);
      assert(l && vars.at(abs(l)).sign == l);
      Form f = vars[abs(l)].f;
      auto &input = d.y.at(id - cols);
      assert(input.input == (l < 0 ? -f : f) && input.strict == (l < 0));
      c.push_back(l);
    };
    collect(r.id);
    for (int j = 0; j < cols; j++)
      if (r.a[j])
        collect(d.nonbasic[j]);
    return c;
  }
  bool refute(Lits c) {
    // Resolve the forbidden conjunction with earlier implications. At level
    // zero all assignments have been forced, so a conflict proves the case.
    ++stats.conflicts;
    if ((stats.conflicts % 100) == 0)
      for (auto &a : vars)
        a.activity /= 2;
    normalize(c);
    for (;;) {
      int top = 0, prev = -1, l0 = 0, rank = -1;
      for (int l : c) {
        auto &a = vars.at(abs(l));
        assert(a.sign == l);
        if (a.level > top) {
          prev = top;
          top = a.level;
        } else
          prev = max(prev, a.level);
        if (a.rank > rank) {
          rank = a.rank;
          l0 = l;
        }
        ++a.activity;
      }
      if (top == 0)
        return true;
      auto &v = vars[abs(l0)];
      assert(v.level == top);
      if (prev < top) {
        int j = add_clause(std::move(c));
        back(prev);
        assign(-l0, j);
        return false;
      }
      assert(v.reason >= 0);
      auto &r = clauses.at(v.reason);
      assert(find(r.begin(), r.end(), -l0) != r.end());
      c.erase(find(c.begin(), c.end(), l0));
      for (int l : r)
        if (l != -l0)
          c.push_back(l);
      normalize(c);
    }
  }
  int pick(const Vec &x) {
    int lit = 0, bestlen = INT_MAX;
    for (int j : geometric) {
      int n = 0, best = 0;
      Z score = LLONG_MIN;
      for (int l : clauses[j]) {
        const auto &a = vars[abs(l)];
        if (a.sign == l)
          continue;
        if (a.sign || ((eval(a.f, x) >= 0) != (l > 0))) {
          best = 0;
          break;
        }
        ++n;
        if (n >= bestlen) {
          best = 0;
          break;
        }
        Z v = 10000 * a.activity + a.frequency - 2 * a.cost;
        if (v > score) {
          score = v;
          best = l;
        }
      }
      if (best) {
        lit = best;
        bestlen = n;
        if (n <= 2)
          break;
      }
    }
    return lit;
  }
  bool prove() {
    ++stats.branches;
    for (int cycles = 0; cycles < 200000; cycles++) {
      ++stats.cycles;
      int conflict = propagate();
      if (conflict >= 0) {
        if (refute(clauses[conflict]))
          return true;
        continue;
      }
      if (!d.feasible()) {
        if (refute(core()))
          return true;
        continue;
      }
      Vec x = d.sample();
      int l = pick(x);
      if (!l) {
        if (!discover(x))
          return false;
        continue;
      }
      decisions.push_back({d, int(trail.size())});
      stats.depth = max(stats.depth, int(decisions.size()));
      assign(-l, -1);
    }
    cerr << "search bound reached on case " << ix << " branch " << branch << endl;
    return false;
  }
};

int main(int argc, char **argv) {
  assert(argc == 2);
  int k = atoi(argv[1]);
  assert(k == 2 || k == 3);
  int i, pure;
  while (cin >> i >> pure) {
    Pack p{};
    for (Perm &q : p) {
      string s;
      cin >> s;
      assert(s.size() == 4);
      for (int j : I)
        q[j] = s[j] - '0';
      Perm t = q;
      sort(t.begin(), t.end());
      assert(t == I);
    }
    Model m(p, k);
    Totals stat;
    if (m.paired()) {
      for (int b : {1, 10, 11, 12, 13})
        if (!Task(p, k, b, i, pure, stat).prove())
          return 1;
    } else {
      for (int b = 0; b < 4; b++) {
        if (k == 3 && ((m.r[4][0] == 3 && (b & 1)) || (m.r[4][1] == 3 && (b & 2))))
          continue;
        if (!Task(p, k, b + 2, i, pure, stat).prove())
          return 1;
      }
    }
    cout << i << " " << stat.branches << " " << stat.cycles << " " << stat.cuts << " " << stat.faces
         << " " << stat.lattice << " " << stat.conflicts << " " << stat.depth << " " << Dict::maxden
         << endl;
  }
}
