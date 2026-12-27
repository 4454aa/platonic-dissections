// Eliminate two forced pairs (0,1),(0,2) by enclosing every orientation.
// Either sign is included. No enumeration of the four anchor permutations.
#include "rotation.hpp"

struct Proof {
  static constexpr int stop = 18;
  array<Z, stop + 1> count{}, split{}, near{};
  int chart, sign;

  bool exclude(const Chart &g) {
    for (int i : {1, 2, 3})
      if (!g.exceptional(i))
        return true;
    const Band t[4] = {0, Band::ratio(3, 20), Band::ratio(1, 3), Band::ratio(1, 2)};
    for (int j = 0; j < 3; ++j) {
      Tube d(g, t[j], t[j + 1]);
      for (int i : {1, 2, 3})
        d.exceptional(i);
      d.bounds();
      for (int a : {0, 1})
        for (int k : I)
          d.cap(a, k, a == k ? 0 : Tube::half);
      d.forced(0, 1);
      d.forced(0, 2);
      if (j == 2)
        d.center();
      if (!d.lp.impossible())
        return false;
    }
    return true;
  }
  void visit(Quad q, int depth) {
    ++count.at(depth);
    if (depth >= 3) {
      Chart g(q, chart, depth, sign);
      if (g.close(Band::ratio(1, 2048))) {
        ++near.at(depth);
        return;
      }
      if (exclude(g))
        return;
    }
    if (depth == stop) {
      cerr << "unproved " << chart << " " << sign << " ";
      for (auto t : q)
        cerr << t << " ";
      cerr << endl;
      exit(1);
    }
    ++split.at(depth);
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
    for (int i : I)
      for (int t : {-1, 1}) {
        chart = i;
        sign = t;
        Quad q{};
        q[i] = 1;
        visit(q, 0);
      }
    cout << "depth boxes split near excluded\n";
    for (int i = 0; i <= stop; ++i)
      if (count[i]) {
        assert(count[i] == (i ? 8 * split[i - 1] : 8));
        cout << i << " " << count[i] << " " << split[i] << " " << near[i] << " "
             << count[i] - split[i] - near[i] << "\n";
      }
    cout << "PASS\n";
  }
};
int main() {
  Proof proof;
  proof.run();
}
