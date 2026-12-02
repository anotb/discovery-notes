/* Enumerate all translation-anchored kernel words of weights 2,4,...,10.
   Binary syndrome is a 36-bit integer. Qubits are indexed block*36+x*6+y. */
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <vector>

using U = uint64_t;
struct Half {
  U syndrome, support;
};
static std::array<U, 72> col;
static std::vector<Half> table;
static int side, min_q;
static std::ofstream out;

void right_sets(int lo, int depth, U syndrome, U support) {
  if (depth == side) {
    table.push_back({syndrome, support});
    return;
  }
  for (int j = lo; j <= 72 - (side - depth); ++j)
    right_sets(j + 1, depth + 1, syndrome ^ col[j],
               support | (U(j) << (7 * depth)));
}
void left_sets(int lo, int depth, U syndrome, U support) {
  if (depth == side) {
    auto it = std::lower_bound(table.begin(), table.end(), syndrome,
                               [](Half a, U b) { return a.syndrome < b; });
    for (; it != table.end() && it->syndrome == syndrome; ++it) {
      if ((int)(it->support & 127) < lo)
        continue;
      for (int k = 0; k < side; ++k)
        out << ((support >> (7 * k)) & 127) << " ";
      for (int k = 0; k < side; ++k)
        out << ((it->support >> (7 * k)) & 127) << (k + 1 == side ? '\n' : ' ');
    }
    return;
  }
  for (int j = lo; j <= 72 - (2 * side - depth); ++j)
    left_sets(j + 1, depth + 1, syndrome ^ col[j],
              support | (U(j) << (7 * depth)));
}
int main(int argc, char **argv) {
  if (argc != 3)
    return 1;
  out.open(argv[1]);
  int dx[2][3] = {{3, 0, 0}, {0, 1, 2}}, dy[2][3] = {{0, 1, 2}, {3, 0, 0}};
  for (int b = 0; b < 2; b++)
    for (int a = 0; a < 6; a++)
      for (int c = 0; c < 6; c++)
        for (int k = 0; k < 3; k++)
          col[b * 36 + a * 6 + c] ^=
              U(1) << (((a - dx[b][k] + 6) % 6) * 6 + ((c - dy[b][k] + 6) % 6));
  for (side = 1; side <= std::atoi(argv[2]) / 2; side++) {
    table.clear();
    right_sets(side, 0, 0, 0);
    std::sort(table.begin(), table.end(),
              [](Half a, Half b) { return a.syndrome < b.syndrome; });
    for (int anchor : {0, 36})
      left_sets(anchor + 1, 1, col[anchor], U(anchor));
    out.flush();
    std::fprintf(stderr, "enumerated weight %d using %zu right halves\n",
                 2 * side, table.size());
  }
}
