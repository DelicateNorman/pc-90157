// Independent bounded-length path computation. GNU C++20.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cmath>
#include <stdexcept>
using namespace std;
#ifdef NDEBUG
#error Assertions required
#endif
using Int = int64_t;
using Big = __int128_t;
constexpr int K = 39, L = 13, R = 4, U = L + 2 * R, N = 2 * U + 1;
constexpr Int Q = Int(1) << K, MAXV = Int(1) << 55;
struct TooWide {};
struct Jet {
  Int c = 0, d[4] = {}, error = 0;
  Int spread() const { return abs(d[0]) + abs(d[1]) + abs(d[2]) + abs(d[3]); }
  Int total() const { return abs(c) + spread() + error; }
  void verify() const {
    if (total() > MAXV)
      throw TooWide();
  }
};
Jet point(Int x) {
  assert(abs(x) <= MAXV);
  return Jet{x};
}
Jet add(Jet u, Jet v, int s = 1) {
  u.c += s * v.c;
  for (int i = 0; i < 4; i++)
    u.d[i] += s * v.d[i];
  u.error += v.error;
  u.verify();
  return u;
}
Jet mul(Jet x, Jet y) {
  if (Big(x.total()) * y.total() > Big(MAXV - 12) * Q)
    throw TooWide();
  Jet z;
  z.c = (Big(x.c) * y.c) >> K;
  for (int i = 0; i < 4; i++)
    z.d[i] = (Big(x.c) * y.d[i] + Big(y.c) * x.d[i]) >> K;
  Big err = Big(x.spread()) * y.spread() + Big(x.error) * y.total() +
            Big(y.error) * (x.total() - x.error);
  z.error = (err >> K) + 6;
  return z;
}

Jet recip(Jet a) {
  Int w = a.spread() + a.error;
  if (a.c - w < Q / 2 || w > Q)
    throw TooWide();
  Jet r = point((Big(Q) * Q) / a.c);
  Int slope = (Big(r.c) * r.c) >> K;
  for (int i = 0; i < 4; i++)
    r.d[i] = (-Big(slope) * a.d[i]) >> K;
  // floor(1/m)^2 then truncate: slope error at most 5 units.
  // The reciprocal remainder is bounded by 8*w^2.
  r.error = 11 + 4 * a.error + ((8 * Big(w) * w) >> K);
  r.verify();
  return r;
}
Jet divide(Jet v, int n) {
  v.c /= n;
  for (int i = 0; i < 4; i++)
    v.d[i] /= n;
  v.error = v.error / n + 6;
  v.verify();
  return v;
}
struct Region {
  int left, right;
  Int lo[4] = {}, hi[4] = {};
  Jet param(int i) const {
    Jet x = point((hi[i] + lo[i]) / 2);
    x.d[i] = hi[i] - x.c;
    return x;
  }
};
constexpr int S = 2 * R + 1;
struct Replay {
  Jet pathL[N][L + 1], pathD[N][L + 1], score[S + 2][N];
  int first, last, j0, j1;
  void build(Region box) {
    int a = box.left, b = box.right;
    first = max(-U, 1 - 2 * a);
    last = min(U, 2 * b);
    j0 = max(-R, 1 - a);
    j1 = min(R, b - 1);
    Jet y = box.param(1), x = box.param(0), z = box.param(2), al = box.param(3);
    Jet one = point(Q);
    if (a < U)
      x = mul(point(Q * 2 * a), y);
    else if (b < U)
      x = add(one, mul(point(Q * (2 * b + 1)), y), -1);
    Jet be = add(one, al, -1);
    Jet coord[N], factor[N], base = mul(mul(y, y), z);

    for (int t = first; t <= last; t++) {
      Jet d = add(x, mul(point(t * Q), y));
      coord[U + t] = d;
      factor[U + t] = mul(mul(z, d), mul(d, add(one, d, -1)));
    }
    for (int h = first; h <= last; h++) {
      auto down = pathD[h + U], up = pathL[h + U];
      down[0] = up[0] = one;
      for (int n = 1; n <= L && h - n >= first; n++) {
        int j = h - n + 1;
        down[n] = divide(j % 2 ? down[n - 1] : mul(down[n - 1], factor[j + U]), n);
      }
      if (h % 2 == 0)
        continue;
      for (int n = 1; n <= L && h + n <= last; n++) {
        int j = h + n;
        Jet term = mul(al, up[n - 1]);
        if (j % 2)
          term = mul(term, factor[j + U]);
        Jet dist = add(add(coord[h + U], coord[j + U]), y);
        Jet inv = recip(add(one, mul(mul(al, base), dist)));
        up[n] = divide(mul(term, inv), n);
      }
    }
    // Trace every path backwards: s up steps, d down steps, p up steps
    // in reverse order. Only odd input sites are relevant.
    auto visit = [&](int j, int index) {
      Jet tail = one;
      Jet *column = score[index];
      for (int h = first; h <= last; h++)
        column[h + U] = Jet{};
      for (int s = 0; s <= L && j - s >= first; s++) {
        int u = j - s;
        if (s > 0) {
          tail = mul(tail, be);
          if ((u + 1) % 2)
            tail = mul(tail, factor[U + u + 1]);
          Jet dist = add(coord[U + j], coord[U + u + 1]);
          Jet inv = recip(add(one, mul(mul(base, be), dist)));
          tail = divide(mul(inv, tail), s);
        }

        for (int d = 0; d + s <= L && u + d <= last; d++) {
          int t = u + d;
          Jet dt = mul(tail, pathD[t + U][d]);
          for (int p = (t % 2 == 0); p + s + d <= L && t - p >= first; p += 2) {
            int h = t - p;
            Jet result = mul(dt, pathL[h + U][p]);
            column[h + U] = add(column[h + U], result, (p + s) % 2 ? -1 : 1);
          }
        }
      }
    };
    if (a)
      for (int j = j0; j <= j1; j++)
        visit(2 * j, R + j);
    visit(1, S);
    if (b == 1)
      visit(2, S + 1);
  }

  // Compute integer suggestions from a real linear system, with pivoting.
  void suggest(Int *out) {
    long double a[S][S + 1] = {};
    int count = j1 - j0 + 1, mid = -j0;
    for (int i = 0; i < count; i++) {
      for (int j = 0; j < count; j++) {
        auto &v = score[R + j0 + j];
        int h = 2 * (i - mid) + (i < mid ? -1 : 1);
        a[i][j] = v[U + h].c;
        if (i == mid)
          a[i][j] -= v[U - 1].c;
      }
      if (i == mid)
        a[i][count] = 2 * Q;
    }
    for (int i = 0; i < count; i++) {
      int p = i;
      for (int k = i + 1; k < count; k++)
        if (fabs(a[k][i]) > fabs(a[p][i]))
          p = k;
      if (fabs(a[p][i]) < 1.e-7)
        throw TooWide();
      if (p != i)
        swap(a[i], a[p]);
      for (int k = i + 1; k < count; k++) {
        long double b = a[k][i] / a[i][i];
        for (int j = i; j <= count; j++)
          a[k][j] -= b * a[i][j];
      }
    }
    for (int i = count - 1; i >= 0; i--) {
      long double b = a[i][count];
      for (int j = i + 1; j < count; j++)
        b -= a[i][j] * out[j0 + R + j] / Q;
      b /= a[i][i];
      if (!isfinite(b) || fabs(b) > 128)
        throw TooWide();
      out[j0 + R + i] = llround(b * Q);
    }
  }
  static Big lower(Big a, int n, int d) { return a * n / d - (a < 0); }
  static Big step(Big v) { return min(lower(v, 3, 2), lower(v, 2, 3)); }

  bool check(Region box) {
    build(box);
    for (int mode = 0; mode < 3; mode++) {
      if (mode == 1 && box.right != 1)
        continue;
      if (mode == 2 && !box.left)
        continue;
      Int weights[S + 2] = {};
      if (mode == 2)
        suggest(weights);
      else
        weights[S + mode] = mode == 0 ? Q : -Q;
      Jet v[N];
      Big tail = 0;
      for (int j = 0; j < S + 2; j++)
        if (weights[j]) {
          int shift = j < S ? abs(j - R) : 0;
          // 1/1750 times (3/2)^(shift+1)
          Int error = abs(weights[j]);
          for (int k = 0; k <= shift; k++)
            error = (3 * error + 1) / 2;
          tail += error / 1750 + 1;
          for (int h = first; h <= last; h++)
            if (h % 2) {
              int b = U + h;
              v[b] = add(v[b], mul(score[j][b], point(weights[j])));
            }
        }
      for (int sign = 1; sign >= (mode == 2 ? -1 : 1); sign -= 2) {
        auto coefficient = [&](int h) {
          auto &b = v[U + h];
          return b.c * sign - b.error - b.spread();
        };
        int start = mode == 2 ? -1 : 1;
        Big left = 0, right = 0;
        for (int h = first; h < start; h++)
          if (h % 2)
            left = step(left + coefficient(h));
        for (int h = last; h > 1; h--)
          if (h % 2)
            right = step(right + coefficient(h));
        Big value = right + coefficient(1) - tail;
        if (mode == 2) {
          value = sign > 0 ? lower(value, 3, 2) : lower(value, 2, 3);
          value += coefficient(-1);
        }
        if (left + value <= 0)
          return false;
      }
    }
    return true;
  }
};
Replay runner;

int leaves = 0, depthmax = 0;
void verify(Region d, int k) {
  try {
    if (runner.check(d)) {
      leaves++;
      depthmax = max(depthmax, k);
      return;
    }
  } catch (const TooWide &) {
  }
  int wt[] = {36, 95, 1, 9}, i = 0;
  if (d.left < U)
    wt[1] = 30 + 26 * d.left;
  if (d.right < U)
    wt[1] = 120 + 55 * d.right;
  for (int j = 1; j < 4; j++)
    if (wt[j] * (d.hi[j] - d.lo[j]) > wt[i] * (d.hi[i] - d.lo[i]))
      i = j;
  if (k >= 50 || d.hi[i] - d.lo[i] < 2)
    throw runtime_error("unresolved box");
  Int mid = (d.lo[i] + d.hi[i]) / 2;
  auto e = d;
  e.lo[i] = mid;
  d.hi[i] = mid;
  verify(e, k + 1);
  verify(d, k + 1);
}
void root(int l, int r, bool large) {
  Region box{l, r};
  box.hi[3] = Q;
  if (large) {
    box.hi[0] = (l == U && r == U) ? Q : 0;
    box.hi[1] = Q / 85 + 1;
    box.hi[2] = 1351 * Q / 100 + 1;
  } else {
    Int m = 2 * (l + r) + 1, c = 0;
    for (Int t = 1; t < m; t++)
      c = max(c, t * t * (m - t));
    box.lo[0] = 2 * l * Q / m;
    box.hi[0] = box.lo[0] + 1;
    box.lo[1] = Q / m;
    box.hi[1] = Q / m + 1;
    box.hi[2] = Int(2 * Big(m) * m * m * Q / c) + 1;
  }
  verify(box, 0);
}
int main() {
  for (int r = 3; r < 2 * U; r++)
    for (int i = 0; i < r; i++)
      root(i, r - i, false);
  printf("finite %d\n", leaves);
  fflush(stdout);
  root(U, U, true);
  for (int j = 0; j < U; j++) {
    if (j)
      root(U, j, true);
    root(j, U, true);
  }
  assert(leaves > 0);
  printf("passed %d leaves, depth %d\n", leaves, depthmax);
  return 0;
}
