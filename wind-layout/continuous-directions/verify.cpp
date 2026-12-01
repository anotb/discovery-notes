// C++17, IEEE binary64, strict floating-point mode. See README.md.
#include <algorithm>
#include <array>
#include <cassert>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <utility>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#else
void omp_set_num_threads(int) {}
#endif
#ifdef __FAST_MATH__
#error Fast math is incompatible with this interval proof.
#endif
#ifdef NDEBUG
#error Compile with runtime assertions enabled.
#endif
using std::max;
using std::min;
struct I {
  double l, h;
};
I C(double z) { return {z, z}; }
double dn(double z) { return z - (std::abs(z) * 1e-15 + 1e-299); }
double up(double z) { return z + (std::abs(z) * 1e-15 + 1e-299); }
I en(double l, double h) { return {dn(l), up(h)}; }
I operator+(I a, I b) { return en(a.l + b.l, a.h + b.h); }
I operator-(I a, I b) { return en(a.l - b.h, a.h - b.l); }
I operator-(I a) { return {-a.h, -a.l}; }
I operator*(I a, I b) {
  double v = a.l * b.l, w = a.h * b.h, x = a.l * b.h, y = a.h * b.l;
  return en(min(min(v, w), min(x, y)), max(max(v, w), max(x, y)));
}
I operator/(I a, I b) {
  assert(b.l > 0);
  return a * en(1 / b.h, 1 / b.l);
}
I pos(I a) { return {max(0., a.l), max(0., a.h)}; }
I ab(I a) {
  return {max(0., max(a.l, -a.h)), max(std::abs(a.l), std::abs(a.h))};
}
I sq(I a) {
  I b = ab(a);
  return pos(en(b.l * b.l, b.h * b.h));
}
I rt(I a) {
  a = pos(a);
  return pos(en(std::sqrt(a.l), std::sqrt(a.h)));
}
I hull0(I a) { return {min(0., a.l), max(0., a.h)}; }
I common(I a, I b) {
  I x = {max(a.l, b.l), min(a.h, b.h)};
  assert(x.l <= x.h);
  return x;
}
I unit = {0., 1.};
I pi180, sigma0, kwind, sc[360][2], etable[161], ws[20], pr[360][20];
struct edge {
  int i, j;
  I x, y, dx, dy;
};
std::vector<edge> all;
I loadi(std::istream &in) {
  I z;
  std::uint64_t a, b;
  in >> a >> b;
  std::memcpy(&z.l, &a, 8);
  std::memcpy(&z.h, &b, 8);
  assert(in && z.l <= z.h && std::isfinite(z.l) && std::isfinite(z.h));
  return z;
}
void load(std::string name) {
  std::ifstream in(name);
  assert(in);
  pi180 = loadi(in);
  sigma0 = loadi(in);
  kwind = loadi(in);
  for (auto &row : sc)
    for (auto &r : row)
      r = loadi(in);
  for (auto &r : etable)
    r = loadi(in);
  for (auto &r : ws)
    r = loadi(in);
  for (auto &row : pr)
    for (auto &r : row)
      r = pos(loadi(in));
  for (int i = 0; i < 81; i++)
    for (int j = 0; j < i; j++)
      all.push_back({i, j, loadi(in), loadi(in), loadi(in), loadi(in)});
}
// For 0<=x<=80, r=x-floor(2x)/2 is an exact binary64 subtraction (Sterbenz).
// degree-16 Taylor on 0<=r<=.5; certified table and a 4e-14 evaluation
// allowance.
I eminus_point(double x) {
  if (x <= 0)
    return C(1);
  if (x >= 80)
    return {0., etable[160].h};
  int n = (int)(x * 2);
  double r = x - .5 * n, p = 1.;
  for (int k = 16; k >= 1; k--)
    p = 1. - r / k * p;
  return etable[n] * I{p - 4e-14, p + 4e-14};
}
I eminus(I x) {
  return common({eminus_point(x.h).l, eminus_point(max(0., x.l)).h}, unit);
}
// Rotate the tabulated half-degree direction by d=midpoint offset (radians).
// Terms through degree six and seven at |d|<.009 have remainder < 2e-21.
std::pair<I, I> trig(int sector, double a, double b) {
  I d = C(.5 - (a + b) * .5) * pi180;
  I d2 = sq(d);
  I sn = d * (C(1) - d2 * (C(1) / C(6) - d2 * (C(1) / C(120) - d2 / C(5040))));
  I cs = C(1) - d2 * (C(1) / C(2) - d2 * (C(1) / C(24) - d2 / C(720)));
  sn = sn + I{-1e-19, 1e-19};
  cs = cs + I{-1e-19, 1e-19};
  I s = sc[sector][0] * cs + sc[sector][1] * sn;
  I c = sc[sector][1] * cs - sc[sector][0] * sn;
  double r = (C((b - a) * .5) * pi180).h;
  return {s + I{-r, r}, c + I{-r, r}};
}
struct Rot {
  I U, V, du, dv;
};
Rot rotate(const edge &e, I s, I c) {
  I du = c * e.dx + s * e.dy, dv = c * e.dy - s * e.dx;
  return {c * e.x + s * e.y + hull0(du), c * e.y - s * e.x + hull0(dv), du, dv};
}
std::vector<edge> active(int sector) {
  auto [s, c] = trig(sector, 0, 1);
  std::vector<edge> out;
  for (const auto &e : all) {
    auto r = rotate(e, s, c);
    if (ab(r.V).l > (C(10) * (sigma0 + kwind * ab(r.U))).h)
      continue;
    out.push_back(e);
  }
  return out;
}
struct Acc {
  I S = {0, 1e-39}, S0 = {0, 1e-39}, S1 = {0, 1e-39}, dS = {-1e-39, 1e-39};
  double dl2 = 1e-39;
};
struct Bounds {
  I val[2];
};
I weight(I u, I v) {
  I sig = sigma0 + kwind * ab(u), q = C(4356) / sq(sig), h = rt(C(1) - q);
  return pos(sq(q / (C(1) + h)) * eminus(sq(v / sig)));
}
void add_direct(Acc &one, Acc &other, I u, I v, bool candidate) {
  I w = weight(u, v);
  I &a = candidate ? one.S1 : one.S0, &b = candidate ? other.S1 : other.S0;
  if (u.h > 0)
    a = a + (u.l > 0 ? w : hull0(w));
  if (u.l < 0)
    b = b + (u.h < 0 ? w : hull0(w));
}
I power(I speed) {
  I a = (speed - C(4)) / C(7);
  I f = {min(1., max(0., a.l)), min(1., max(0., a.h))};
  return f * sq(f);
}
Bounds cell(int sector, double a, double b, const std::vector<edge> &edges,
            bool direct = false) {
  auto [s, c] = trig(sector, a, b);
  std::array<Acc, 81> acc;
  for (const edge &e : edges) {
    auto r = rotate(e, s, c);
    if (direct) {
      I u0 = c * e.x + s * e.y, v0 = c * e.y - s * e.x;
      add_direct(acc[e.i], acc[e.j], u0, v0, false);
      add_direct(acc[e.i], acc[e.j], u0 + r.du, v0 + r.dv, true);
    }
    I u = ab(r.U), sig = sigma0 + kwind * u, v = r.V / sig,
      q = C(4356) / sq(sig); // 198^2/9
    I v2 = sq(v), g = eminus(v2);
    I h = rt(C(1) - q);
    I A = q / (C(1) + h);
    I w = sq(A) * g;
    if (r.U.l <= 0 && r.U.h >= 0) {
      for (int id : {e.i, e.j}) {
        acc[id].S = acc[id].S + I{0., w.h};
        acc[id].dS = acc[id].dS + I{-w.h, w.h};
        acc[id].dl2 = up(acc[id].dl2 + w.h);
      }
      continue;
    }
    // sigma depends on |U|. Squared crosswind eliminates orientation of V.
    I du = r.U.l > 0 ? r.du : -r.du;
    I f = ((v2 - (C(1) + h) / h) * kwind * du - v * r.dv) / sig;
    I dw = C(2) * w * f;
    int id = r.U.l > 0 ? e.i : e.j;
    Acc &z = acc[id];
    z.S = z.S + w;
    z.dS = z.dS + dw;
    z.dl2 = up(z.dl2 + (w * sq(f)).h);
  }
  Bounds res{{C(0), C(0)}};
  int laws[] = {sector, (sector + 1) % 360};
  for (const Acc &z : acc) {
    I l = rt(z.S);
    double dmax = rt(C(z.dl2)).h;
    I dl = {-dmax, dmax};
    if (l.l > 0)
      dl = common(dl, z.dS / (C(2) * l));
    I slopes[] = {C(0), C(0)}, diff[] = {C(0), C(0)};
    I l0 = C(0), l1 = C(0);
    if (direct) {
      l0 = rt(z.S0);
      l1 = rt(z.S1);
      dl = common(dl, l1 - l0);
    }
    for (int i = 0; i < 20; i++) {
      I w = ws[i] * (C(1) - l);
      if (w.h <= 4. || w.l >= 11.)
        continue;
      I f = common((w - C(4)) / C(7), unit);
      I m = (C(3) / C(7)) * ws[i] * sq(f);
      if (w.l < 4. || w.h >= 11.)
        m.l = 0.;
      I dp = C(0);
      if (direct) {
        dp = common(-dl * m,
                    power(ws[i] * (C(1) - l1)) - power(ws[i] * (C(1) - l0)));
      }
      for (int j = 0; j < 2; j++) {
        slopes[j] = slopes[j] + pr[laws[j]][i] * m;
        if (direct)
          diff[j] = diff[j] + pr[laws[j]][i] * dp;
      }
    }
    for (int j = 0; j < 2; j++) {
      I y = -dl * slopes[j];
      res.val[j] = res.val[j] + (direct ? common(y, diff[j]) : y);
    }
  }
  for (auto &r : res.val)
    r = r * C(87600);
  return res;
}
struct Sector {
  int leaves = 0, tests = 0, bad = 0, depth = 0;
  double lower = 1e100, gap = 0;
};
double target = 0;
void prove(int k, double a, double b, int depth, int maxd,
           const std::vector<edge> &edges, Sector &ans) {
  Bounds z = cell(k, a, b, edges);
  ans.tests++;
  double l = min(z.val[0].l, z.val[1].l);
  if (l <= target && depth >= 8) {
    z = cell(k, a, b, edges, true);
    l = min(z.val[0].l, z.val[1].l);
  }
  if (l > target || depth == maxd) {
    ans.leaves++;
    ans.depth = max(ans.depth, depth);
    ans.lower = min(ans.lower, l);
    if (l <= target) {
      ans.gap += b - a;
      ans.bad++;
    }
    return;
  }
  double mid = (a + b) * .5;
  prove(k, a, mid, depth + 1, maxd, edges, ans);
  prove(k, mid, b, depth + 1, maxd, edges, ans);
}
int main(int argc, char **argv) {
  static_assert(std::numeric_limits<double>::is_iec559 &&
                    std::numeric_limits<double>::digits == 53 &&
                    sizeof(double) == 8,
                "requires binary64");
  assert(std::fegetround() == FE_TONEAREST && argc >= 2);
  load(argv[1]);
  if (argc == 6 && std::string(argv[2]) == "single") {
    int k = atoi(argv[3]);
    double a = atof(argv[4]), b = atof(argv[5]);
    auto ed = active(k);
    auto z = cell(k, a, b, ed);
    printf("%d active %zu [%.12g,%.12g] [%.12g,%.12g]\n", k, ed.size(),
           z.val[0].l, z.val[0].h, z.val[1].l, z.val[1].h);
    return 0;
  }
  int first = argc > 2 ? atoi(argv[2]) : 0,
      end = argc > 3 ? atoi(argv[3]) : 360,
      depth = argc > 4 ? atoi(argv[4]) : 24;
  target = argc > 5 ? atof(argv[5]) : 0;
  assert(0 <= first && first < end && end <= 360 && depth < 45);
  std::array<Sector, 360> ans;
  omp_set_num_threads(min(4, end - first));
#pragma omp parallel for schedule(dynamic)
  for (int k = first; k < end; k++) {
    auto ed = active(k);
    prove(k, 0, 1, 0, depth, ed, ans[k]);
#pragma omp critical
    {
      auto &a = ans[k];
      printf("%d %zu %d %d %d %d %.17g %.17g\n", k, ed.size(), a.tests,
             a.leaves, a.depth, a.bad, a.lower, a.gap);
      fflush(stdout);
    }
  }
  for (int k = first; k < end; k++) {
    const auto &r = ans[k];
    if (r.bad || r.gap != 0. || !std::isfinite(r.lower) ||
        !(r.lower > target) || r.tests != 2 * r.leaves - 1)
      return 2;
  }
  return 0;
}
