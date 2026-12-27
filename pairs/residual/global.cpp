// Exhaustive cover of the fifth orientation, in the three remaining layouts.
// The other 96 layouts and the small neighborhoods have separate checks.
#include "cube.hpp"
#include <string>
Problem job;
void visit(int chart, int depth, D q) {
  auto &s = stats[depth];
  s.boxes++;
  if (depth >= 4) {
    job.setup(q, chart, depth);
    if (!job.start(depth)) {
      s.leaves++;
      return;
    }
  }
  if (depth == maxdepth) {
    s.open++;
    s.leaves++;
    s.timeout += job.why;
    cerr << "unresolved " << job.index << " " << chart << " " << depth;
    for (auto a : q)
      cerr << " " << a;
    cerr << " budget " << job.why << endl;
    exit(1);
  }
  s.split++;
  for (int b = 0; b < 8; b++) {
    D v{};
    int j = 0;
    for (int i : all) {
      v[i] = 2 * q[i];
      if (i != chart % 4)
        v[i] += ((b >> j++) & 1) ? 1 : -1;
    }
    visit(chart, depth + 1, v);
  }
}
int main() {
  for (int id : {17, 29, 41}) {
    job.load(id);
    LP::proofs = 0;
    LP::iterations = 0;
    for (auto &s : stats)
      s = Stats{};
    for (int chart = 0; chart < 8; chart++) {
      D q{};
      q[chart % 4] = 1;
      visit(chart, 0, q);
      assert(stats[0].boxes == chart + 1);
      cerr << "layout " << id << " chart " << chart << " cumulative certificates " << LP::proofs
           << endl;
    }
    Z cells = 0, leaves = 0, open = 0, cuts = 0, near = 0;
    cerr << "depth cells split rejected-by-neighborhood open-set-clauses" << endl;
    for (int j = 0; j <= maxdepth; j++) {
      auto s = stats[j];
      assert(s.boxes == (j ? 8 * stats[j - 1].split : 8));
      assert(s.boxes == s.leaves + s.split);
      cells += s.boxes;
      leaves += s.leaves;
      near += s.local;
      cuts += s.cuts;
      open += s.open;
      if (s.boxes)
        cerr << j << " " << s.boxes << " " << s.split << " " << s.local << " " << s.cuts << endl;
    }
    assert(7 * cells + 8 == 8 * leaves && stats[maxdepth].split == 0 && open == 0);
    cerr << "layout " << id << " cells " << cells << " leaves " << leaves << " near " << near
         << " cuts " << cuts << " certificates " << LP::proofs << " open " << open << endl;
    cout << "layout";
    for (auto p : job.pull) {
      cout << " ";
      for (int i : p)
        cout << i;
    }
    cout << " 8 charts 0 open" << endl;
  }
  cout << "PASS" << endl;
}
