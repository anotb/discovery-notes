// Directly group distinct five-fault sets over the entire torus.
// This cross-check does not use symmetry to group syndromes or probabilities.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <vector>
using W = uint64_t;
using B = unsigned __int128;
const B mask = (B(1) << 90) - 1;
const int shards = 32;
int
bucket(B s)
{
  W v = W(s) ^ (W(s >> 64) * 0x9e3779b97f4a7c15ULL);
  v ^= v >> 29;
  v *= 0x9e3779b97f4a7c15ULL;
  return v >> 59;
}
int
main(int argc, char** argv)
{
  assert(argc == 2);
  std::ifstream in(argv[1]);
  int n, g, m;
  in >> n >> g >> m;
  std::vector<B> cols(n);
  std::vector<W> rates(n);
  for (int i = 0; i < n; i++) {
    W lo, hi;
    in >> lo >> hi >> rates[i];
    cols[i] = (B(hi) << 64) | lo;
  }
  std::vector<std::vector<int>> maps(g, std::vector<int>(n));
  for (auto& t : maps)
    for (auto& j : t)
      in >> j;
  std::set<std::vector<int>> logical;
  for (int i = 0; i < m; i++) {
    int l;
    in >> l;
    std::vector<int> p(l);
    for (auto& j : p)
      in >> j;
    for (const auto& t : maps) {
      std::vector<int> full;
      for (int j : p)
        full.push_back(t[j]);
      std::sort(full.begin(), full.end());
      logical.insert(full);
    }
  }
  std::array<std::set<B>, shards> forced_syn;
  W forced = 0, tied = 0, forced_count = 0, tied_count = 0, tied_syndromes = 0;
  for (int len : { 9, 10 }) {
    std::array<std::vector<W>, shards> patterns;
    for (auto& p : logical) {
      if (int(p.size()) != len)
        continue;
      for (int a = 0; a < len - 4; a++)
        for (int b = a + 1; b < len - 3; b++)
          for (int c = b + 1; c < len - 2; c++)
            for (int d = c + 1; d < len - 1; d++)
              for (int e = d + 1; e < len; e++) {
                B s = (cols[p[a]] ^ cols[p[b]] ^ cols[p[c]] ^ cols[p[d]] ^
                       cols[p[e]]) &
                      mask;
                W key =
                  ((((W(p[a]) << 10 | p[b]) << 10 | p[c]) << 10 | p[d]) << 10) |
                  p[e];
                patterns[bucket(s)].push_back(key);
              }
    }
    for (int b = 0; b < shards; b++) {
      auto& keys = patterns[b];
      std::sort(keys.begin(), keys.end());
      keys.erase(std::unique(keys.begin(), keys.end()), keys.end());
      std::map<B, std::map<unsigned, W>> classes;
      for (W key : keys) {
        B sig = 0;
        W rate = 1;
        for (int i = 0; i < 5; i++) {
          auto j = key & 1023;
          key >>= 10;
          sig ^= cols[j];
          rate *= rates[j];
        }
        B syndrome = sig & mask;
        if (len == 9) {
          forced_syn[b].insert(syndrome);
          forced += rate;
          forced_count++;
        } else if (!forced_syn[b].count(syndrome)) {
          classes[syndrome][unsigned(sig >> 90)] += rate;
          tied_count++;
        }
      }
      for (const auto& [s, c] : classes) {
        assert(c.size() >= 2);
        W sum = 0, hi = 0;
        for (const auto& entry : c) {
          sum += entry.second;
          hi = std::max(hi, entry.second);
        }
        tied += sum - hi;
        tied_syndromes++;
      }
    }
  }
  std::cout << argv[1] << " logical sets " << logical.size() << " forced "
            << forced_count << " tied " << tied_count << " syndromes "
            << tied_syndromes << " weights " << forced << " + " << tied << " = "
            << forced + tied << std::endl;
}
