// Count minimal undetected logical sets in a circuit's fault-column incidence
// matrix. Search canonical connected prefixes. The final two columns use an
// exact pair join. Projecting time away supplies a necessary-condition filter,
// with no false negatives.
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <omp.h>
#include <vector>
using U = uint64_t;
using Bits = std::array<U, 5>;
constexpr int D = 315;
struct Col {
  Bits h{};
  U hash = 0, spatial = 0;
  int obs = 0;
};
std::vector<Col> col;
std::array<std::vector<int>, D> at;
std::array<Bits, D> neighbors{};
std::array<U, D> label;
std::vector<int> heads, links;
std::vector<uint32_t> pairs;
std::vector<U> b3, b4;
std::vector<U> b2spatial, b2full, b3fold;
std::vector<int> singles;
std::array<U, 90> fold_label;
std::vector<U> folded;
U mix(U x) {
  x ^= x >> 30;
  x *= 0xbf58476d1ce4e5b9ULL;
  x ^= x >> 27;
  x *= 0x94d049bb133111ebULL;
  return x ^ (x >> 31);
}
int bits(const Bits &v) {
  int n = 0;
  for (auto x : v)
    n += std::popcount(x);
  return n;
}
Bits plus(const Bits &a, const Bits &b) {
  Bits s;
  for (int i = 0; i < 5; i++)
    s[i] = a[i] ^ b[i];
  return s;
}
template <class F> void each(const Bits &a, F f) {
  for (int i = 0; i < 5; i++) {
    U x = a[i];
    while (x) {
      int t = std::countr_zero(x);
      f(64 * i + t);
      x &= x - 1;
    }
  }
}
void set(Bits &a, int d) { a[d / 64] |= 1ULL << (d % 64); }
bool zero(const Bits &a) { return (a[0] | a[1] | a[2] | a[3] | a[4]) == 0; }
U bitindex(U a, const std::vector<U> &v) {
  return mix(a) & (64 * v.size() - 1);
}
void put(U a, std::vector<U> &v) {
  auto p = bitindex(a, v);
  v[p >> 6] |= 1ULL << (p & 63);
}
bool maybe(U a, const std::vector<U> &v) {
  auto p = bitindex(a, v);
  return (v[p >> 6] >> (p & 63)) & 1;
}

void prepare() {
  int n = col.size();
  for (int i = 0; i < D; i++)
    label[i] = mix(i + 172);
  for (size_t i = 0; i < fold_label.size(); i++)
    fold_label[i] = mix(i + 941);
  std::vector<U> space, fold_space;
  folded.resize(n);
  for (int i = 0; i < n; i++) {
    each(col[i].h, [&](int d) {
      at[d].push_back(i);
      col[i].hash ^= label[d];
      folded[i] ^= fold_label[d % 90];
      for (int k = 0; k < 5; k++)
        neighbors[d][k] |= col[i].h[k];
    });
    space.push_back(col[i].spatial);
    fold_space.push_back(folded[i]);
  }
  std::sort(space.begin(), space.end());
  space.erase(std::unique(space.begin(), space.end()), space.end());
  b3.resize(1 << 19);
  b4.resize(1 << 23); // 4 and 64 MiB
  b2spatial.resize(1 << 13);
  b2full.resize(1 << 19);
  b3fold.resize(1 << 23);
  std::sort(fold_space.begin(), fold_space.end());
  fold_space.erase(std::unique(fold_space.begin(), fold_space.end()),
                   fold_space.end());
  put(0, b3fold);
  put(0, b2spatial);
  for (size_t i = 0; i < fold_space.size(); i++) {
    U a = fold_space[i];
    put(a, b3fold);
    for (size_t j = 0; j < i; j++) {
      U b = a ^ fold_space[j];
      put(b, b3fold);
      for (size_t k = 0; k < j; k++)
        put(b ^ fold_space[k], b3fold);
    }
  }
  put(0, b3);
  put(0, b4);
  for (size_t i = 0; i < space.size(); i++) {
    U a = space[i];
    put(a, b3);
    put(a, b4);
    put(a, b2spatial);
    for (size_t j = 0; j < i; j++) {
      U b = a ^ space[j];
      put(b, b3);
      put(b, b4);
      put(b, b2spatial);
      for (size_t k = 0; k < j; k++) {
        U c = b ^ space[k];
        put(c, b3);
        put(c, b4);
        for (size_t h = 0; h < k; h++)
          put(c ^ space[h], b4);
      }
    }
  }
  heads.assign(1 << 22, -1);
  singles.resize(n);
  std::iota(singles.begin(), singles.end(), 0);
  std::sort(singles.begin(), singles.end(),
            [](int a, int b) { return col[a].hash < col[b].hash; });
  for (const auto &c : col)
    put(c.hash, b2full);
  size_t size = size_t(n) * (n - 1) / 2;
  links.reserve(size);
  pairs.reserve(size);
  for (int i = 0; i < n; i++)
    for (int j = 0; j < i; j++) {
      auto combined = col[i].hash ^ col[j].hash;
      put(combined, b2full);
      auto pos = combined & (heads.size() - 1);
      links.push_back(heads[pos]);
      heads[pos] = pairs.size();
      pairs.push_back((i << 16) | j);
    }
}
struct Worker {
  std::vector<char> forbidden;
  std::array<U, 10> found{}, visits{};
  Worker() : forbidden(col.size()) {}
  int pick(const Bits &s, int rem, int start) {
    // Fired detectors with disjoint incident-column sets need distinct
    // remaining faults. Greedy repeated selection gives a sound lower bound
    // even when it is not maximal.
    Bits left = s;
    int choice = -1, count = 0;
    while (!zero(left)) {
      if (++count > rem)
        return -1;
      int d = -1;
      for (int w = 0; w < 5; w++)
        if (left[w]) {
          d = 64 * w + std::countr_zero(left[w]);
          break;
        }
      if (choice < 0)
        choice = d;
      for (int w = 0; w < 5; w++)
        left[w] &= ~neighbors[d][w];
    }
    int degree = 100000;
    // Count choices remaining after the fixed least-index anchor. Lists are
    // sorted.
    each(s, [&](int d) {
      auto &v = at[d];
      int a = v.end() - std::upper_bound(v.begin(), v.end(), start);
      if (a < degree) {
        degree = a;
        choice = d;
      }
    });
    return degree ? choice : -1;
  }
  void step(const Bits &s, U hash, U spatial, U fold, int obs, int rem,
            int start, int cap) {
    visits[rem]++;
    if (zero(s)) {
      if (obs)
        found[cap - rem]++;
      return;
    }
    if (rem < 1 || bits(s) > 5 * rem)
      return;
    if (rem == 3 && (!maybe(spatial, b3) || !maybe(fold, b3fold)))
      return;
    if (rem == 4 && !maybe(spatial, b4))
      return;
    if (rem == 2) {
      if (!maybe(spatial, b2spatial) || !maybe(hash, b2full))
        return;
      auto single =
          std::lower_bound(singles.begin(), singles.end(), hash,
                           [](int i, U h) { return col[i].hash < h; });
      while (single != singles.end() && col[*single].hash == hash) {
        int i = *single++;
        if (i > start && !forbidden[i] && col[i].h == s && (obs ^ col[i].obs))
          found[cap - 1]++;
      }
      auto pos = hash & (heads.size() - 1);
      for (int m = heads[pos]; m >= 0; m = links[m]) {
        int a = pairs[m] >> 16, b = pairs[m] & 65535;
        if (b > start && !forbidden[a] && !forbidden[b] &&
            (obs ^ col[a].obs ^ col[b].obs) &&
            (col[a].hash ^ col[b].hash) == hash &&
            plus(col[a].h, col[b].h) == s)
          found[cap]++;
      }
      return;
    }
    int d = pick(s, rem, start);
    if (d < 0)
      return;
    std::array<int, 128> undo{};
    int used = 0;
    for (int i : at[d]) {
      if (i <= start || forbidden[i])
        continue;
      forbidden[i] = 1;
      undo[used++] = i;
      auto &c = col[i];
      step(plus(s, c.h), hash ^ c.hash, spatial ^ c.spatial, fold ^ folded[i],
           obs ^ c.obs, rem - 1, start, cap);
    }
    for (int j = 0; j < used; j++)
      forbidden[undo[j]] = 0;
  }
};
int main(int argc, char **argv) {
  if (argc < 3)
    return 2;
  int cap = std::stoi(argv[2]), threads = argc > 3 ? std::stoi(argv[3]) : 4;
  if (cap < 3 || cap > 9 || threads < 1)
    return 2;
  auto begin = std::chrono::steady_clock::now();
  std::ifstream in(argv[1]);
  int n;
  if (!(in >> n) || n >= 65536)
    return 2;
  for (int i = 0; i < n; i++) {
    Col c;
    in >> c.obs;
    for (int t = 0; t < 7; t++) {
      U x;
      in >> x;
      c.spatial ^= x;
      while (x) {
        int h = std::countr_zero(x);
        set(c.h, t * 45 + h);
        x &= x - 1;
      }
    }
    if (!in || zero(c.h) || bits(c.h) > 5)
      return 3;
    col.push_back(c);
  }
  // Make scarce first-round columns late and high-degree interior columns
  // early.
  std::stable_sort(col.begin(), col.end(), [](const Col &a, const Col &b) {
    return bits(a.h) > bits(b.h);
  });
  prepare();
  for (auto &v : at)
    if (v.size() > 128)
      return 4;
  std::cerr << "prepared " << n << " columns, threads " << threads << std::endl;
  std::array<U, 10> counts{}, nodes{};
  const int anchor_lo = argc > 4 ? std::stoi(argv[4]) : 0;
  const int anchor_hi = argc > 5 ? std::stoi(argv[5]) : n;
  if (anchor_lo < 0 || anchor_hi > n || anchor_lo >= anchor_hi)
    return 5;
  int done = 0;
#pragma omp parallel num_threads(threads)
  {
    Worker w;
#pragma omp for schedule(dynamic, 2)
    for (int i = anchor_lo; i < anchor_hi; i++) {
      const Col &c = col[i];
      w.step(c.h, c.hash, c.spatial, folded[i], c.obs, cap - 1, i, cap);
      int finished;
#pragma omp atomic capture
      finished = ++done;
      if (finished % 100 == 0)
        std::cerr << finished << " anchors "
                  << std::chrono::duration<double>(
                         std::chrono::steady_clock::now() - begin)
                         .count()
                  << " s" << std::endl;
    }
#pragma omp critical
    for (int i = 0; i < 10; i++) {
      counts[i] += w.found[i];
      nodes[i] += w.visits[i];
    }
  }
  std::cout << "{\"completed\":true,\"input\":\"" << argv[1]
            << "\",\"anchor_range\":[" << anchor_lo << "," << anchor_hi
            << "],\"weights\":[";
  for (int i = 0; i <= cap; i++)
    std::cout << (i ? "," : "") << counts[i];
  std::cout << "],\"nodes_by_remaining_depth\":[";
  for (int i = 0; i <= cap; i++)
    std::cout << (i ? "," : "") << nodes[i];
  std::cout << "],\"seconds\":"
            << std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                             begin)
                   .count()
            << "}\n";
}
