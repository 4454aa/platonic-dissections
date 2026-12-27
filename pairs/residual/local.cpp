#include "local.hpp"
#include <string>
int main() {
  for (string p : {"0123 1032 0213 3021", "0123 2031 0213 2301", "0123 2031 0312 3201"}) {
    Perm s = I;
    int count = 0;
    do {
      Pack q{};
      for (int i : I)
        for (int j : I)
          q[i][j] = s.at(p.at(5 * i + j) - '0');
      Setup h(q);
      Solve work(h);
      if (!work.prove(work.base)) {
        cerr << "unproved " << p << " ";
        for (int i : s)
          cerr << i;
        cerr << endl;
        return 1;
      }
      count++;
    } while (next_permutation(s.begin(), s.end()));
    assert(count == 24);
    cout << p << " " << count << endl;
  }
  cout << "PASS" << endl;
}
