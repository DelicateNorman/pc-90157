// Integer enclosures for the adjacent-ratio proof. Compile as GNU C++20.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
using namespace std;
#ifdef NDEBUG
#error Enable assertions
#endif
using I = int64_t;
using W = __int128_t;
constexpr int L = 13, R = 4, U = L + 2 * R + 1, N = 2 * U + 1, S = 2 * R + 1;
constexpr int bits = 41;
constexpr I unit = I(1) << bits, limit = I(1) << 56;
struct Split {};

// (m+x*u+y*v+z*w+t*s+[-r,r])/unit on [-1,1]^4.
struct T {
  I m, x, y, z, t, r;
  T(int v = 0) : m(unit * v), x(0), y(0), z(0), t(0), r(0) {}
  T(I m, I x, I y, I z, I t, I r) : m(m), x(x), y(y), z(z), t(t), r(r) {}
  I e() const { return abs(x) + abs(y) + abs(z) + abs(t) + r; }
  I norm() const { return abs(m) + e(); }
};
T point(I v) {
  assert(-limit <= v && v <= limit);
  return {v, 0, 0, 0, 0, 0};
}
T operator+(T a, T b) {
  T c = {a.m + b.m, a.x + b.x, a.y + b.y, a.z + b.z, a.t + b.t, a.r + b.r};
  if (c.norm() > limit)
    throw Split();
  return c;
}
T operator-(T a) { return {-a.m, -a.x, -a.y, -a.z, -a.t, a.r}; }
T operator-(T a, T b) { return a + (-b); }

T operator*(T a, T b) {
  W e = a.e(), f = b.e();
  if ((e + abs(a.m)) * (f + abs(b.m)) > W(limit - 16) * unit)
    throw Split();
  W u = a.m, v = b.m;
  return {I((u * v) >> bits),
          I((u * b.x + v * a.x) >> bits),
          I((u * b.y + v * a.y) >> bits),
          I((u * b.z + v * a.z) >> bits),
          I((u * b.t + v * a.t) >> bits),
          I((W(a.r) * abs(b.m) + W(b.r) * abs(a.m) + e * f) >> bits) + 6};
}
T rat(I p, I q) {
  assert(q > 0 && 0 <= p && p <= 100 * q);
  return {I(W(p) * unit / q), 0, 0, 0, 0, 1};
}
T inv(T a) {
  if (a.m - a.e() < unit / 2)
    throw Split();
  T q = point(I(W(unit) * unit / a.m));
  T d = T(1) - a * q;
  if (d.norm() > unit)
    throw Split();
  T b = q * (T(1) + d);
  return b + T(0, 0, 0, 0, 0, I((2 * W(d.norm()) * d.norm()) >> bits) + 1);
}
struct Box {
  T b[4];
  int l, r;
};

// Roots: 0<=l<22 or 1<=r<22 fixes the distance to the
// corresponding edge. In the interior X=2i/(2r_total+1) is independent.
// Local positions j are measured from 2i; U is the truncation radius.
struct Work {
  int lo, hi, il, ir;
  T E[N + 1], D[N + 1], b[N + 1], m[N + 1], P[N][L + 1], H[N][S + 2];
  int ll, rr;

  void calc(Box d) {
    T X = d.b[0], Y = d.b[1], z = d.b[2], al = d.b[3];
    if (d.l < U)
      X = Y * (2 * d.l);
    else if (d.r < U)
      X = T(1) - Y * (2 * d.r + 1);
    il = max(-R, 1 - d.l);
    ir = min(R, d.r - 1);
    lo = max(1 - 2 * d.l, -U);
    hi = min(2 * d.r, U);
    ll = (lo % 2 == 0) ? lo + 1 : lo;
    rr = (hi % 2 == 0) ? hi - 1 : hi;
    T c = Y * Y * z;
    for (int j = lo; j <= hi; j++) {
      T W = X + Y * j;
      T Q = z * (W * W * (T(1) - W));
      int k = U + j;
      m[k] = j % 2 ? T(1) : Q;
      b[k] = j % 2 ? Q : T(1);
    }
    for (int h = ll; h <= rr; h += 2) {
      T p(1);
      T root = al * c;
      for (int t = h + 1; t <= min(h + L, hi); t++) {
        p = p * b[U + t] * (-al) * inv(T(1) + root * (X * 2 + Y * (h + t + 1))) *
            (rat(1, t - h));
        P[U + h][t - h] = p;
      }
    }
    T be = T(1) - al;
    // Multiply the last two factors at one output, then apply the first.
    // Exclude only paths of total length >=14: we keep some longer paths too.
    auto column = [&](int j, int col) {
      T f(1);
      E[U + j] = f;
      for (int h = j - 1; h >= max(lo, j - L); h--) {
        f = f * b[U + h + 1] * (-be) * inv(T(1) + be * c * (X * 2 + Y * (j + h + 1))) *
            (rat(1, j - h));
        E[U + h] = f;
      }
      for (int t = max(lo, j - L); t <= min(j + L, hi); t++) {
        T v;
        if (t <= j)
          v = E[U + t];
        T p(1);
        for (int h = t - 1; h >= max({lo, j - L, t - L}); h--) {
          p = p * m[U + h + 1] * (rat(1, t - h));
          if (h <= j)
            v = v + p * E[U + h];
        }
        D[U + t] = v;
      }
      for (int h = ll; h <= rr; h += 2) {
        T v;
        if (h >= j - L && h <= j + L)
          v = D[U + h];
        for (int t = max(h + 1, j - L); t <= min({h + L, j + L, hi}); t++)
          v = v + P[U + h][t - h] * D[U + t];
        H[h + U][col] = v;
      }
    };
    for (int j = il; j <= ir; j++)
      if (d.l)
        column(2 * j, R + j);
    column(1, S);
    if (d.r == 1)
      column(2, S + 1);
  }
  // Guess signed weights for neighboring internal equations. No sign or
  // accuracy requirement on the solver: test() rechecks the rounded integers.
  void stencil(I *w) {
    double t[S][S + 1] = {};
    for (int j = il; j <= ir; j++) {
      int h = 2 * j + (j < 0 ? -1 : 1);
      for (int k = il; k <= ir; k++)
        t[j + R][k + R] =
            (H[U + h][k + R].m - (j == 0 ? H[U - 1][k + R].m : 0.)) / double(unit);
      if (j == 0)
        t[j + R][S] = 2;
    }
    for (int j = il + R; j <= ir + R; j++) {
      double p = t[j][j];
      if (!isfinite(p) || fabs(p) < 1.e-8)
        throw Split();
      for (int k = j; k <= S; k++)
        t[j][k] /= p;
      for (int i = il + R; i <= ir + R; i++)
        if (i != j) {
          double z = t[i][j];
          for (int k = j; k <= S; k++)
            t[i][k] -= z * t[j][k];
        }
    }
    for (int j = il + R; j <= ir + R; j++) {
      double z = t[j][S];
      if (!isfinite(z) || fabs(z) > 100)
        throw Split();
      w[j] = llround(z * unit);
      assert(abs(w[j]) <= 100 * unit);
    }
  }

  // Check both faces, as well as the odd and terminal outputs.
  static W adjust(W z) { return z >= 0 ? 2 * z / 3 : (3 * z - 1) / 2; }
  static W grow(W z) { return (3 * z + 1) / 2; }
  static W tail(I w, int n) {
    W cost = (abs(w) + 1799) / 1800;
    for (int i = 0; i < n; i++)
      cost = grow(cost);
    return cost;
  }
  W test(Box d) {
    calc(d);
    I w[S + 2] = {};
    if (d.l > 0)
      stencil(w); // floating point is only a proposal
    auto check = [&](int mode) -> W {
      I v[N] = {};
      W cost = 0;
      for (int k = 0; k < S + 2; k++) {
        I z = mode == 0 ? (k == S ? unit : 0) : mode == 1 ? (k == S + 1 ? -unit : 0) : w[k];
        if (z)
          cost += tail(z, k < S ? abs(k - R) + 1 : 1);
      }
      for (int h = ll; h <= rr; h += 2) {
        T z;
        if (mode == 0)
          z = H[h + U][S];
        else if (mode == 1)
          z = -H[h + U][S + 1];
        else
          for (int k = il + R; k <= ir + R; k++)
            z = z + H[h + U][k] * point(w[k]);
        v[h + U] = (mode == 2 ? -z.m : z.m) - z.e();
      }
      W a = 0, b = 0;
      for (int h = ll; h < (mode >= 2 ? -1 : 1); h += 2)
        a = adjust(a + v[h + U]);
      for (int h = rr; h > 1; h -= 2)
        b = adjust(b + v[h + U]);
      W t = v[U + 1] + b;
      if (mode < 2)
        return a + t - cost;
      W f = mode == 2 ? (2 * t - 2) / 3 : (3 * t - 1) / 2;
      return v[U - 1] + a + f - grow(cost);
    };
    W ans = check(0);
    if (d.r == 1)
      ans = min(ans, check(1));
    if (d.l > 0)
      ans = min(ans, min(check(2), check(3)));
    return ans;
  }
};
Work ws;

I cells = 0, rejected = 0;
W best = unit;
int maxdepth = 0;
void split(Box d, int depth) {
  W ans = 0;
  try {
    ans = ws.test(d);
  } catch (const Split &) {
  }
  if (ans > 0) {
    cells++;
    best = min(best, ans);
    maxdepth = max(maxdepth, depth);
    return;
  }
  rejected++;
  int k = 0;
  I mx = 0;
  int wt[] = {400, d.l < U ? 300 * d.l + 600 : d.r < U ? 700 * d.r + 1500 : 1000, 12, 100};
  for (int i = 0; i < 4; i++) {
    auto v = d.b[i];
    I h = (v.e() - v.r) * wt[i];
    if (h > mx) {
      mx = h;
      k = i;
    }
  }
  if (depth >= 50 || mx == 0) {
    fprintf(stderr, "unresolved: %d %d depth %d\n", d.l, d.r, depth);
    exit(1);
  }
  T &v = d.b[k];
  I h = (v.e() - v.r) / 2;
  if (!h)
    throw runtime_error("precision exhausted");
  // Charge the one lost unit when the half-width is odd.
  v.r += (v.e() - v.r) % 2;
  v.x /= 2;
  v.y /= 2;
  v.z /= 2;
  v.t /= 2;
  v.m -= h;
  split(d, depth + 1);
  v.m += 2 * h;
  split(d, depth + 1);
}

T range(int j, I p, I q) {
  T v = rat(p, 2 * q);
  v.r = 2;
  if (j == 0)
    v.x = v.m;
  if (j == 1)
    v.y = v.m;
  if (j == 2)
    v.z = v.m;
  if (j == 3)
    v.t = v.m;
  return v;
}

void report(int id) {
  printf("%d cells %lld depth %d least %lld\n", id, (long long)cells, maxdepth,
         (long long)best);
  fflush(stdout);
}
int main() {
  int roots = 0;
  for (int r = 3; r < 2 * U; r++) {
    int a = 2 * r + 1;
    int c = 0;
    for (int j = 1; j < a; j++)
      c = max(c, j * j * (a - j));
    for (int i = 0; i < r; i++) {
      Box b{};
      b.l = i;
      b.r = r - i;
      b.b[0] = rat(2 * i, a);
      b.b[1] = rat(1, a);
      b.b[2] = range(2, 2 * a * a * a, c);
      b.b[3] = range(3, 1, 1);
      roots++;
      split(b, 0);
    }
    if (r % 10 == 0 || r == 43)
      report(r);
  }
  for (int i = -U; i < U; i++) {
    Box b{};
    b.l = i < 0 ? U : i;
    b.r = i >= 0 ? U : -i;
    if (i == -U)
      b.b[0] = range(0, 1, 1);
    b.b[1] = range(1, 1, 89);
    b.b[2] = range(2, 1351, 100);
    b.b[3] = range(3, 1, 1);
    roots++;
    split(b, 0);
    if (i == -U || i % 10 == 0)
      report(i);
  }
  assert(roots == 987 && cells == rejected + roots && best > 0);
  printf("roots %d\n", roots);
  report(100);
  return 0;
}
