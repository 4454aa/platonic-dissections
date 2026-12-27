// Exact constraints at a neighbor of the apex. The first 48 bits are angular
// labels. The other bits require choosing one option in each slot of A.
#pragma once
#include "group.hpp"
struct Joint {
  struct Row {
    U a, mask;
  };
  Row rows[128];
  int ids[64][128], len[64], nr;
  U goal;
  set<U> found;
  void put(U a, U mask) {
    assert(nr < 128);
    for (U z = mask; z; z &= z - 1) {
      int i = bfirst(z);
      ids[i][len[i]++] = nr;
    }
    rows[nr++] = {a, mask};
  }
  void search(U A, U taken) {
    U rem = goal & ~taken;
    if (!rem) {
      found.insert(A);
      return;
    }
    int lowcount = 129, best = -1;
    for (U z = rem; z; z &= z - 1) {
      int i = bfirst(z), k = 0;
      for (int j = 0; j < len[i]; j++)
        if (!(taken & rows[ids[i][j]].mask) && ++k >= lowcount)
          break;
      if (!k)
        return;
      if (k < lowcount) {
        lowcount = k;
        best = i;
        if (k == 1)
          break;
      }
    }
    for (int j = 0; j < len[best]; j++) {
      Row r = rows[ids[best][j]];
      if (!(taken & r.mask))
        search(A | r.a, taken | r.mask);
    }
  }
  // T is the outgoing set at the neighbor. F is the mandatory incoming
  // subset. H contains all other allowed incoming labels.
  void run(const vector<vector<U>> &slots, U B, U T, U F, U H) {
    U seed = prod(B, F);
    if (pop(seed) != pop(B) * pop(F))
      return;
    int n = int(slots.size());
    assert(n <= 12);
    goal = (b1(48 + n) - 1) & ~(pop(B) == 1 ? H : 0);
    nr = 0;
    fill(begin(len), end(len), 0);
    for (int i = 0; i < n; i++) {
      int num = nr;
      for (U z : slots[i]) {
        U mask = prod(z, T);
        if (pop(mask) == pop(z) * pop(T) && !(mask & seed))
          put(z, mask | b1(48 + i));
      }
      if (nr == num)
        return;
    }
    if (pop(B) > 1) {
      U seen[48];
      int m = 0;
      for (U q = H; q; q &= q - 1) {
        U mask = right(B, bfirst(q));
        if ((mask & seed) || find(seen, seen + m, mask) != seen + m)
          continue;
        seen[m++] = mask;
        put(0, mask);
      }
    }
    search(0, seed);
  }
  void explore(const vector<vector<U>> &slots, U B, U forcedX, U freeX,
               U forcedY, U freeY) {
    int b = pop(B), a = 13 - b;
    for (int n = pop(forcedX); n <= 48 / a; n++) {
      int left = 48 - n * a;
      if (left % b)
        continue;
      if (left / b < pop(forcedY) || left / b > pop(forcedY | freeY))
        continue;
      auto accept = [&](U T) { run(slots, B, T, forcedY, freeY); };
      choose(freeX, n - pop(forcedX), forcedX, accept);
    }
  }
};
