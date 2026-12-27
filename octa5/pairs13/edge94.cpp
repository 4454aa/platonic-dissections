// Edge direction, nine plus four.
#include "edge.hpp"

// Cover G minus X by eight more translates of X and four translates
// of Y. Equal translates are treated as one choice until expansion.
template <class F> void mix(U X, const Cover &cx, const Cover &cy, F &emit) {
  vector<U> ax{1}, by;
  auto rec = [&](auto self, U rem, int a, int b) -> void {
    if (!rem) {
      assert(a == 0 && b == 0);
      emit(ax, by);
      return;
    }
    int best = 49, k = -1;
    for (U p = rem; p; p &= p - 1) {
      int j = bfirst(p), n = 0;
      if (a)
        for (int i : cx.occ[j])
          if (!(cx.rows[i] & ~rem))
            n++;
      if (b)
        for (int i : cy.occ[j])
          if (!(cy.rows[i] & ~rem))
            n++;
      if (!n)
        return;
      if (n < best) {
        k = j;
        best = n;
        if (n == 1)
          break;
      }
    }
    if (a)
      for (int i : cx.occ[k])
        if (!(cx.rows[i] & ~rem)) {
          ax.push_back(cx.keys[i]);
          self(self, rem ^ cx.rows[i], a - 1, b);
          ax.pop_back();
        }
    if (b)
      for (int i : cy.occ[k])
        if (!(cy.rows[i] & ~rem)) {
          by.push_back(cy.keys[i]);
          self(self, rem ^ cy.rows[i], a, b - 1);
          by.pop_back();
        }
  };
  rec(rec, ALL ^ X, 8, 4);
}

void source() {
  vector<pair<U, Cover>> ylist;
  auto add = [&](U Y) { ylist.emplace_back(Y, Cover(Y)); };
  choose(out, 3, 0, add);
  unordered_map<U, bool> viable;
  vector<Local> levels;
  for (int d = 1; d <= 5; d++)
    levels.emplace_back(d, 500);
  levels.emplace_back(4, 500, true);
  uint64_t count[8] = {};
  auto visit = [&](U X) {
    if (!normal(X))
      return;
    Cover cx(X);
    vector<pair<int, int>> fixes;
    for (int i : stab)
      for (U p = K; p; p &= p - 1) {
        int j = bfirst(p);
        if (left(i, right(X, j)) == X)
          fixes.emplace_back(i, j);
      }
    for (auto &pair : ylist) {
      U Y = pair.first;
      bool best = true;
      for (auto [i, j] : fixes)
        if (left(i, right(Y, j)) < Y)
          best = false;
      if (!best)
        continue;
      auto emit = [&](const vector<U> &ax, const vector<U> &by) {
        count[0]++;
        auto testB = [&](U B) {
          if (!viable.count(B))
            viable[B] = tiles(B, ALL ^ B);
          if (!viable.at(B))
            return;
          auto testA = [&](U A) {
            count[1]++;
            for (int i = 0; i < 6; i++) {
              if (!levels[i].test(A, B, i == 5 ? 0 : X, i == 5 ? 0 : Y))
                return;
              ++count[i + 2];
            }
            save(2, A, B);
          };
          if (cx.mult >= 2)
            neighbors(X, Y).front().join(ax, B, testA);
          else
            expand(ax, 0, 0, testA);
        };
        expand(by, 0, 0, testB);
      };
      mix(X, cx, pair.second, emit);
    }
  };
  choose(in, 4, 0, visit);
  cerr << "edge 9+4 x=4 branches " << count[0] << ", candidates " << count[1]
       << ", levels";
  for (int i = 2; i < 8; i++)
    cerr << " " << count[i];
  cerr << "\n";
}

void sink() {
  int count = 0, passed = 0;
  auto visit = [&](U Y) {
    if (!normal(Y))
      return;
    Cover cv(Y);
    auto emit = [&](const vector<U> &choices) {
      auto check = [&](U B) {
        if (canonL(B) != B)
          return;
        ++count;
        auto n = neighbors(0, Y);
        Neighbor q = n.front();
        for (auto &v : n)
          if (pop(v.fx) == 3) {
            q = v;
            break;
          }
        assert(pop(q.fx) >= 3 && !q.fy);
        set<U> gaps;
        auto gap = [&](U T) {
          U G = prod(B, T);
          if (pop(G) == 12)
            gaps.insert(ALL ^ G);
        };
        choose(q.h, 3, 0, gap);
        auto probe = [&](U T) {
          Cover c(T);
          for (U g : gaps)
            if (c.can(g))
              passed++;
        };
        choose(q.s, 4 - pop(q.fx), q.fx, probe);
      };
      expand(choices, 0, 1, check);
    };
    cv.enumerate(ALL ^ Y, emit);
  };
  choose(out, 12, 0, visit);
  cerr << "edge 9+4 x=0 candidates " << count << ", passed " << passed << "\n";
  assert(!passed);
}

int main() {
  init();
  set_direction(2);
  sink();
  source();
  cerr << "edge 9 residual " << residual.size() << "\n";
  output();
}
