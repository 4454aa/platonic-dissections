#include "edge.hpp"

// Group possible pairs (B,Y) at the apex by their covered set BY.
using Targets = map<U, vector<Pair>>;
Targets targets(int b, int x) {
  int a = 13 - b, y = (48 - a * x) / b;
  Targets t;
  auto add = [&](U Y) {
    if (b == 1)
      t[Y].emplace_back(1, Y);
    else
      for (int h = 1; h < 48; h++) {
        if (inverse[h] < h)
          continue;
        U z = left(h, Y);
        if (z & Y)
          continue;
        t[Y | z].emplace_back(1 | b1(h), Y);
      }
  };
  choose(out, y, 0, add);
  return t;
}

void run(int b, int x) {
  int a = 13 - b;
  Targets t = targets(b, x);
  Geometry w1(face(2), 1), w2(face(2), 2);
  for (auto g : {&w1, &w2})
    for (auto &v : g->nodes)
      v.base.forced = true;
  uint64_t count[4] = {};
  auto visit = [&](U X) {
    if (!normal(X))
      return;
    Cover cv(X);
    for (auto &set : t) {
      auto emit = [&](const vector<U> &choices) {
        assert(int(choices.size()) == a);
        for (auto pair : set.second) {
          U B = pair.first, Y = pair.second;
          count[0]++;
          Geometry g1 = w1, g2 = w2;
          anchor(g1, X, Y);
          anchor(g2, X, Y);
          auto check = [&](U A) {
            count[1]++;
            auto pass = [&](auto pattern) {
              if (!test(g1, pattern))
                return;
              count[2]++;
              if (!test(g2, pattern))
                return;
              count[3]++;
              save(2, A, B);
            };
            if (b == 1)
              pass(Pattern121(A, B));
            else
              pass(Pattern112(A, B));
          };
          if (cv.mult > 1) {
            auto n = neighbors(X, Y);
            auto found = find_if(n.begin(), n.end(), [&](const auto &q) {
              return !q.easy(X, Y, B);
            });
            if (found != n.end()) {
              found->join(choices, B, check);
              continue;
            }
          }
          expand(choices, 0, 0, check);
        }
      };
      cv.enumerate(ALL ^ set.first, emit);
    }
  };
  choose(in, x, 0, visit);
  cerr << "edge " << a << "+" << b << " x=" << x << " branches " << count[0]
       << ", candidates " << count[1] << ", d1 " << count[2] << ", d2 "
       << count[3] << "\n";
}
int main() {
  init();
  set_direction(2);
  run(1, 3);
  run(1, 4);
  run(2, 2);
  run(2, 4);
  cerr << "edge 12/11 residual " << residual.size() << "\n";
  output();
}
