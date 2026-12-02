/* Exact parity-check search. Each syndrome bit touches at most six data
   columns. The remaining one, two or three columns are completed by a syndrome
   hash join. */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define NMAX 160
#define DMAX 80
#define HSIZE (1 << 20)
#define TMAX 680000
typedef uint64_t U;
typedef struct {
  U a, b;
} Bits;
typedef struct {
  int prev, word;
} Entry;
static Entry tab[TMAX];
static int heads[HSIZE], used;
static Bits col[NMAX], neighborhood[DMAX];
static unsigned logical[NMAX];
static int at[DMAX][8], degree[DMAX], blocked[NMAX], path[40];
static int n, checks, limit, found;
static unsigned long long visits;
static Bits add(Bits a, Bits b) { return (Bits){a.a ^ b.a, a.b ^ b.b}; }
static int equal(Bits a, Bits b) { return a.a == b.a && a.b == b.b; }
static int first(Bits a) {
  return a.a ? __builtin_ctzll(a.a) : 64 + __builtin_ctzll(a.b);
}
static int has(Bits a, int d) {
  return (d < 64 ? a.a >> (d & 63) : a.b >> (d & 63)) & 1;
}
static int weight(Bits a) {
  return __builtin_popcountll(a.a) + __builtin_popcountll(a.b);
}
static int bucket(Bits a) {
  U x = a.a + (a.b * UINT64_C(0x9e3779b97f4a7c15));
  x ^= x >> 30;
  x *= UINT64_C(0xbf58476d1ce4e5b9);
  x ^= x >> 27;
  return (int)x & (HSIZE - 1);
}
static void put(Bits s, int word) {
  int b = bucket(s);
  if (used >= TMAX)
    abort();
  tab[used] = (Entry){heads[b], word};
  heads[b] = used++;
}
static int report(int count) {
  printf("FOUND %d", count);
  for (int i = 0; i < count; i++)
    printf(" %d", path[i]);
  printf(" visits %llu\n", visits);
  found = 1;
  return 1;
}
static int complete(Bits s, unsigned obs, int depth, int rem) {
  for (int pos = heads[bucket(s)]; pos >= 0; pos = tab[pos].prev) {
    int word = tab[pos].word, cnt = word >> 24;
    if (cnt > rem)
      continue;
    Bits v = {0, 0};
    unsigned l = obs;
    int valid = 1;
    for (int i = 0; i < cnt; i++) {
      int j = (word >> (8 * i)) & 255;
      if (blocked[j]) {
        valid = 0;
        break;
      }
      v = add(v, col[j]);
      l ^= logical[j];
      path[depth + i] = j;
    }
    if (valid && l && equal(s, v))
      return report(depth + cnt);
  }
  return 0;
}
static int dfs(Bits s, unsigned obs, int depth) {
  visits++;
  int rem = limit - depth;
  if (!s.a && !s.b)
    return obs ? report(depth) : 0;
  if (weight(s) > 3 * rem)
    return 0;
  if (rem <= 3)
    return complete(s, obs, depth, rem);
  Bits left = s;
  int disjoint = 0, pick = -1, smallest = 9;
  while (left.a || left.b) {
    int d = first(left), allowed = 0;
    if (++disjoint > rem)
      return 0;
    for (int t = 0; t < degree[d]; t++)
      allowed += !blocked[at[d][t]];
    if (!allowed)
      return 0;
    if (allowed < smallest) {
      pick = d;
      smallest = allowed;
    }
    left.a &= ~neighborhood[d].a;
    left.b &= ~neighborhood[d].b;
  }
  int added[8], count = 0;
  for (int t = 0; t < degree[pick]; t++) {
    int j = at[pick][t];
    if (blocked[j])
      continue;
    blocked[j] = 1;
    added[count++] = j;
    path[depth] = j;
    if (dfs(add(s, col[j]), obs ^ logical[j], depth + 1))
      return 1;
  }
  for (int j = 0; j < count; j++)
    blocked[added[j]] = 0;
  return 0;
}
int main(int argc, char **argv) {
  if (argc != 3)
    return 2;
  FILE *f = fopen(argv[1], "r");
  if (!f || fscanf(f, "%d %d", &n, &checks) != 2)
    return 2;
  if (n > NMAX || checks > DMAX)
    return 2;
  limit = atoi(argv[2]);
  if (limit < 1 || limit >= 30)
    return 2;
  memset(heads, 255, sizeof(heads));
  for (int j = 0; j < n; j++) {
    unsigned long long lo, hi;
    if (fscanf(f, "%llx %llx %x", &lo, &hi, &logical[j]) != 3)
      return 2;
    col[j] = (Bits){lo, hi};
    if (weight(col[j]) != 3)
      return 2;
    for (int d = 0; d < checks; d++)
      if (has(col[j], d)) {
        if (degree[d] >= 8)
          return 2;
        at[d][degree[d]++] = j;
      }
    put(col[j], (1 << 24) | j);
    for (int k = 0; k < j; k++) {
      Bits pair = add(col[j], col[k]);
      put(pair, (2 << 24) | (j << 8) | k);
      for (int h = 0; h < k; h++)
        put(add(pair, col[h]), (3 << 24) | (j << 16) | (k << 8) | h);
    }
  }
  for (int d = 0; d < checks; d++)
    for (int t = 0; t < degree[d]; t++) {
      Bits v = col[at[d][t]];
      neighborhood[d].a |= v.a;
      neighborhood[d].b |= v.b;
    }
  for (int j = 0; j < n && !found; j++) {
    blocked[j] = 1;
    path[0] = j;
    dfs(col[j], logical[j], 1);
  }
  if (!found)
    printf("NONE %d visits %llu\n", limit, visits);
  fclose(f);
  return 0;
}
