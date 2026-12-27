// Edge direction, degree patterns (b,1) and (0,48/b), b = 6 or 8.
#include "edge.hpp"

struct Check {
  vector<Local> tests;
  int count[7] = {};
  Check(int lim) {
    tests.emplace_back(1, lim);
    tests.emplace_back(2, 80);
    tests.emplace_back(2, 100, true);
    tests.emplace_back(3, 150);
    tests.emplace_back(3, 180, true);
    tests.emplace_back(4, 250);
  }
  void operator()(U A, U B) {
    ++count[0];
    for (int i = 0; i < 6; i++) {
      if (!tests[i].test(A, B))
        return;
      ++count[i + 1];
    }
    save(2, A, B);
  }
  void report() {
    cerr << ", checked " << count[0] << ", levels";
    for (int i = 1; i <= 6; i++)
      cerr << " " << count[i];
    cerr << "\n";
  }
};

// Find all k labels including I for which the indicated translates
// (left or right) are pairwise disjoint.
template <class F> void packs(U set, bool onleft, int k, F &accept) {
  U col[48], allowed = 0, future[48] = {};
  for (int i = 1; i < 48; i++) {
    col[i] = onleft ? left(i, set) : right(set, i);
    if (!(col[i] & set))
      allowed |= b1(i);
  }
  if (pop(allowed) < k - 1)
    return;
  for (U p = allowed; p; p &= p - 1) {
    int i = bfirst(p);
    for (U q = p & (p - 1); q; q &= q - 1)
      if (!(col[i] & col[bfirst(q)]))
        future[i] |= low(q);
  }
  auto rec = [&](auto self, U choice, U rem, U opts, int n) -> void {
    if (!n) {
      accept(choice, rem);
      return;
    }
    while (pop(opts) >= n) {
      int i = bfirst(opts);
      opts &= opts - 1;
      self(self, choice | b1(i), rem ^ col[i], opts & future[i], n - 1);
    }
  };
  rec(rec, 1, ALL ^ set, allowed, k - 1);
}

void source(int b) {
  int a = 13 - b;
  Check check(80);
  unordered_map<U, bool> viable;
  int count = 0;
  auto accept = [&](U X) {
    for (int h : stab)
      if ((K & b1(h)) && left(h, right(X, inverse[h])) < X)
        return;
    auto emit = [&](U A, U B) {
      if (canonL(A) != A)
        return;
      ++count;
      if (!viable.count(B))
        viable[B] = tiles(B, ALL ^ B);
      if (viable.at(B))
        check(A, B);
    };
    packs(X, true, a, emit);
  };
  choose(in, b, 0, accept);
  cerr << "edge " << a << "+" << b << " x=" << b << " candidates " << count;
  check.report();
}

void sink(int b) {
  int a = 13 - b;
  Check check(50);
  // List all B up to left multiplication for which BY=G at the apex.
  unordered_set<U> valid;
  auto accept = [&](U Y) {
    for (U p = K; p; p &= p - 1)
      if (right(Y, bfirst(p)) < Y)
        return;
    Cover cv(Y);
    auto emit = [&](const vector<U> &choices) {
      auto saveB = [&](U B) {
        if (canonL(B) == B)
          valid.insert(B);
      };
      expand(choices, 0, 1, saveB);
    };
    cv.enumerate(ALL ^ Y, emit);
  };
  choose(out, 48 / b, 0, accept);
  // lookup[canonL(R)] is the complete set of h such that canonL(Rh)
  // belongs to valid. Indeed R must be left-equivalent to B h^{-1}.
  unordered_map<U, U> lookup;
  for (U B : valid)
    for (int i = 0; i < 48; i++)
      lookup[canonL(right(B, i))] |= b1(inverse[i]);
  int count = 0;
  auto inspect = [&](U A) {
    if (canonL(A) != A)
      return;
    vector<pair<int, int>> fixes;
    for (int h : stab) {
      U z = right(A, h), y = canonL(z);
      if (y < A)
        return;
      if (y == A)
        for (U q = z; q; q &= q - 1) {
          int k = inverse[bfirst(q)];
          if (left(k, z) == A)
            fixes.emplace_back(k, h);
        }
    }
    ++count;
    unordered_set<U> used;
    auto emit = [&](U T, U rem) {
      if (canonR(T) != T)
        return;
      auto it = lookup.find(canonL(rem));
      if (it == lookup.end())
        return;
      for (U w = it->second; w; w &= w - 1) {
        U B = right(rem, bfirst(w));
        bool best = true;
        for (auto [k, h] : fixes)
          if (left(k, right(B, h)) < B)
            best = false;
        if (best && used.insert(B).second)
          check(A, B);
      }
    };
    packs(A, false, b, emit);
  };
  choose(ALL ^ 1, a - 1, 1, inspect);
  cerr << "edge " << a << "+" << b << " x=0 B " << valid.size() << ", A "
       << count;
  check.report();
}

int main() {
  init();
  set_direction(2);
  for (int b : {6, 8}) {
    source(b);
    sink(b);
  }
  cerr << "edge 7/5 residual " << residual.size() << "\n";
  output();
}
