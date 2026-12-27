// Check a proposal by deriving a list of sufficient linear conditions for a
// contradiction. Never identify two symbolic points by numerical proximity.
#pragma once
#include "board.hpp"
using SiteF = Site<Form>;
struct Rebuild {
  const Setup &g;
  const Shift<Form> &v;
  const Theta &sample;
  bool success = true;
  List rows;
  int moves = 0, rot = 0, visited = 0;
  static constexpr Z ds = 1024;
  const Form margin = Band::ratio(1, 64) * A;
  Rebuild(const Setup &g, const Theta &sample) : g(g), v(g.lin), sample(sample) {}
  void check(const Form &f) {
    if (!(val(f, sample) > 1e-6)) {
      success = false;
      return;
    }
    for (auto b : f)
      assert(b.lo == b.hi);
    bool constant = true;
    for (int j = 0; j < 7; j++)
      constant &= f[j].null();
    if (!constant)
      rows.push_back(f);
    else
      assert(f[7].lo > 0);
  }
  void guard(const SiteF &t) {
    for (int j : I)
      if (j != t.i) {
        check(3 * A - t.x[j]);
        check(3 * A + t.x[j]);
      }
  }
  void positive(const SiteF &t, bool mother) {
    for (int j : I)
      if (j != t.i)
        check(t.x[j] - margin);
    if (mother)
      check(v.L + A - sum4(t.x) - margin);
  }
  void test(SiteF t, const Ptr &r, int d, int m, bool root = false) {
    if (!success)
      return;
    if (d > 5 || m > 20 || ++visited > 2000) {
      success = false;
      return;
    }
    moves = max(moves, m);
    rot = max(rot, d);
    assert(t.i >= 0 && t.i < 4);
    for (Band b : t.x[t.i])
      assert(b.null());
    assert(bool(r));
    assert(root == (r->why == Root));
    int k = r->k, j = r->j;
    switch (r->why) {
    case Outside:
      assert(!r->full && (k == -1 || k == 4) && 0 <= j && j < 4 && j != t.i);
      if (k == 4) {
        if (d + 1 > 5 || m + 1 > 20) {
          success = false;
          return;
        }
        moves = max(moves, m + 1);
        rot = max(rot, d + 1);
        guard(t);
        t = g.image(t, k, v);
      }
      check(-t.x[j] - margin);
      return;
    case Need:
      assert(r->full && g.active(t.i));
      positive(t, false);
      check(2 * A - g.cap(t) - 3 * margin);
      return;
    case CapHit: {
      assert(!r->full && 0 <= k && k < 4);
      if (d + 1 > 5 || m + 2 > 20) {
        success = false;
        return;
      }
      moves = max(moves, m + 2);
      rot = max(rot, d + 1);
      guard(t);
      auto y = g.image(t, 4, v);
      if (k != y.i)
        check(y.x[k] - A - margin);
      auto x = g.source(y, k, v);
      assert(g.active(x.i));
      check(2 * A - g.cap(x) - 3 * margin);
      return;
    }
    case NoMate: {
      assert(!r->full && g.neg.size() <= 4 && !g.neg.empty());
      if (d + 2 > 5 || m + 2 > 20) {
        success = false;
        return;
      }
      moves = max(moves, m + 2);
      rot = max(rot, d + 2);
      guard(t);
      auto y = g.image(t, 4, v);
      for (auto p : g.neg) {
        auto z = g.source(SiteF{p[y.i], rename(y.x, inv(p))}, 4, v);
        guard(z);
        int a = k & 3;
        k >>= 2;
        assert(z.i != a);
        check(-z.x[a] - margin);
      }
      return;
    }
    case Root:
    case Derived: {
      SiteF y = t;
      if (!root) {
        assert(0 <= k && k < 5 && !r->others[k]);
        m++;
        d += (k == 4);
        if (k == 4)
          guard(t);
        y = g.image(t, k, v);
      }
      if (r->full)
        positive(y, true);
      int count = 0;
      for (int i = 0; i < 5; i++)
        if (auto p = r->others[i]) {
          count++;
          assert(p->full != r->full);
          if (i == 4)
            guard(g.source(y, i, v));
          test(g.source(y, i, v), p, d + (i == 4), m + 1);
        }
      assert(count == (r->full ? 4 : 1) + root);
      return;
    }
    default:
      assert(false);
    }
  }
  bool conflict(const Board &b) {
    assert(b.left);
    SiteF s{b.root.i, {}};
    for (int j : I) {
      if (!(abs(b.root.x[j]) <= 8))
        return false;
      s.x[j] = Band::ratio(llround(b.root.x[j] * ds), ds) * A;
    }
    if (b.right) {
      assert(b.left->full != b.right->full);
      test(s, b.left, 0, 0);
      test(s, b.right, 0, 0);
    } else
      test(s, b.left, 0, 0, true);
    return success;
  }
};
