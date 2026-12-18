"""Exact supplemental checks for midpoint.md. Python >= 3.10, no packages."""
from math import comb, factorial
from fractions import Fraction as F


def solve(A, b):
    B = [list(map(F, row)) + [F(v)] for row, v in zip(A, b)]
    n = len(B)
    for i in range(n):
        p = next(j for j in range(i, n) if B[j][i])
        B[p], B[i] = B[i], B[p]
        B[i] = [v / B[i][i] for v in B[i]]
        for j in range(n):
            if i != j and B[j][i]:
                B[j] = [v - B[j][i] * w for v, w in zip(B[j], B[i])]
    return [row[-1] for row in B]


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def vmul(x, A):
    return [dot(x, col) for col in zip(*A)]


def rows(a, d):
    return [[F((-1)**(j-h)*comb(j, h)**2, comb(2*d+h+j+1, j-h))
             if j >= h else F(0) for j in range(a+1)]
            for h in range(1, a, 2)]


def invrows(a, d):
    # Use the forward, positive string coefficients of [W] and eliminate.
    R = []
    for j in range(a, -1, -1):
        v = [F(i == j) for i in range(a+1)]
        for h in range(j+1, a+1):
            p = F(comb(h, j)**2, comb(2*d+2*h, h-j))
            v = [x - p*y for x, y in zip(v, R[a-h])]
        R.append(v)
    return R[::-1][1::2]


def transform(a, v):
    # Polynomial substitution (1+z)^a V(-z/(1+z)), by Horner.
    w = [v[a]]
    for j in range(a-1, -1, -1):
        w = [v[j]] + [v[j]*comb(a-j, i+1) - x for i, x in enumerate(w)]
    return w


def coefficient_system(r, k, p):
    a = 2*r
    D = [[F((-1)**j*comb(a-j, i-j)) if j <= i else F(0)
          for j in range(a+1)] for i in range(a+1)]
    A = rows(a, k) + [vmul(q, D) for q in rows(a, p)]
    z = solve(list(zip(*A))[1:], [-x for x in D[-1][1:]])
    assert min(z) > 0
    return z


def replay(r, k, p, z, sign=1):
    a, l = 2*r, r+p
    m = r+k+l
    # Cancel the factorials in the symmetric trial formula before evaluation.
    f = F(1)
    for h in range(1, r+1):
        f *= F((k+h)*(l+h), h*(m-r+h))
    X, Y = invrows(a, k), invrows(a, p)
    assert len(z) == a and min(z) > 0
    for j in range(a+1):
        v = [F(i == j) for i in range(a+1)]
        w = transform(a, v)
        q = [dot(row, v) for row in X] + [dot(row, w) for row in Y]
        assert dot(z, q) + sign*w[-1] == f*v[0]


def tangent(n):
    # Divide sinh(x/2) by cosh(x/2) with signed coefficients.
    t = []
    for i in range(n):
        x = F(1, 2**(2*i+1)*factorial(2*i+1))
        t.append(x - sum(t[i-j]/(2**(2*j)*factorial(2*j))
                         for j in range(1, i+1)))
        b = abs(t[i])
        assert t[i]*(-1)**i > 0
        if i:
            assert 8*b <= abs(t[i-1])
            assert (2*i+1)*b == sum(abs(t[j]*t[i-1-j]) for j in range(i))/2
    assert t[0] == F(1, 2)
    if n > 1:
        assert t[1] == -F(1, 24)
    return t


def path(r, k, p, u, raw):
    a = 2*r
    tau = F(1, 2*k) + F(1, 2*p)
    alpha, beta = F(p, k+p), F(k, k+p)
    c = [u*tau*j*j*(a+1-j) for j in range(a+1)]
    assert max(c) <= 1
    steps = [F(1) if j % 2 else c[j] for j in range(a+1)]
    def P(theta, h):
        row = [F(0)]*h + [F(1)]
        for j in range(h+1, a+1):
            row.append(-row[-1]*theta*(c[j] if j % 2 else 1) /
                       ((j-h)*(1+(h+j+1)*theta*u*tau)))
        return row

    ts = tangent(r)
    L = []
    D = []
    for i in range(a+1):
        v, w, val = [F(0)]*(a+1), [F(0)]*(a+1), F(1)
        for j in range(i, -1, -1):
            w[j] = (-1)**j * val/factorial(i-j)
            if (i-j) % 2:
                v[j] = ts[(i-j-1)//2]*val
            val *= steps[j]
        L.append(v)
        D.append(w)

    # Build (5) with t fixed at one instead of normalizing S.
    X = [P(alpha, h) for h in range(1, a, 2)]
    Y = [P(beta, h) for h in range(1, a, 2)]
    def mid(q, second):
        w = vmul(q, L)
        return [(-q[j]-w[j] if second and j % 2 else q[j]+w[j])
                for j in range(1, a+1)]
    e = [F(0)]*a + [F(1)]
    M = [mid(q, False) for q in X] + [mid(q, True) for q in Y]
    z = solve(list(zip(*M)), [-x for x in mid(e, True)])
    assert min(z) > 0
    x, y = vmul(z[:r], X), vmul(z[r:], Y)
    w = vmul([u0+v0 for u0, v0 in zip(y, e)], D)
    assert all(x[j]+w[j] == 0 for j in range(1, a+1))
    if not u:
        assert z == [1]*a
    if u == 1:
        s = [F(1)]
        for j in range(1, a+1):
            s.append(s[-1]*((a-j+1) if j % 2 else 1/(j*j*tau)))
        assert [v*s[-1]/s[2*(h % r)+1] for h, v in enumerate(z)] == raw


    S = [(x[j]+y[j])/2 for j in range(1, a, 2)]
    E = [-x[j]-y[j] for j in range(2, a+1, 2)]
    assert E[-1] == 1
    for i in range(r):
        B = x[2*i+1]-S[i]
        for j, q, theta in ((i, x, alpha), (i+r, y, beta)):
            assert 0 <= q[2*i+1]-z[j] <= (-q[2*i]*theta/2 if i else 0)
            assert 0 <= -q[2*i+2] <= theta*q[2*i+1]
        if i+1 < r:
            assert 3*S[i+1]/4 <= E[i] <= S[i+1] < 3*S[i]
            R = B-c[2*i+2]*(y[2*i+2]-x[2*i+2])/4
            assert 5*abs(R) <= 2*S[i]
            assert 10*min(z[i], z[r+i]) >= S[i]
        else:
            assert 2*B == -c[a]*x[a]
            assert 2*z[i] >= (2-alpha)*S[i] and 2*z[r+i] >= beta*S[i]


def cases(r):
    c = max(h*h*(2*r+1-h) for h in range(1, 2*r+1))
    b, d = c//2+1, c*(c+2)//4
    assert c % 2 == 0 and c*(b+d) == 2*b*d
    return ((c, c), (b, d), (d, b), (3*c+1, 2*c+1))


def check():
    tangent(64)
    n = q = rejected = boundary = 0
    for r in (*range(1, 11), 12, 16):
        for k, p in cases(r):
            z = coefficient_system(r, k, p)
            replay(r, k, p, z)
            n += 1
            boundary += max(h*h*(2*r+1-h) for h in range(1, 2*r+1))*(k+p) == 2*k*p
            for u in (F(0), F(1, 3), F(9, 10), F(1)):
                path(r, k, p, u, z)
                q += 1
            for i in sorted({-1, 0, r-1, r, 2*r-1}):
                bad = z[:]
                if i >= 0:
                    bad[i] += F(1, 10**30)
                try:
                    replay(r, k, p, bad, -1 if i < 0 else 1)
                except AssertionError:
                    rejected += 1
                else:
                    raise AssertionError("altered identity accepted")
    print(n, "systems;", boundary, "on boundary;", q, "deformation checks;", rejected, "rejections")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    check()
