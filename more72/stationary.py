"""Independent exact stationary-point check of the two (7,12,17) floors."""
from fractions import Fraction as Q
from math import comb, isqrt
from pathlib import Path
import gzip, json

if not __debug__:
    raise RuntimeError('Enable assertions')
P = (14, 24, 34)
J = Q(35, 36)


def up(x):
    assert x >= 0
    return Q(isqrt((x.numerator << 80)//x.denominator)+1, 1 << 40)


def peak(H, r, C, a, b, c, slope):
    # Loss = r^2 (H-q^2) D(q) - 2 r C q^2 + slope q.
    # The derivative has positive constant and negative cubic and quadratic
    # coefficients, hence exactly one positive root by Descartes' rule.
    assert min(H, r, C, a, b, c, slope) > 0
    def D(q):
        return a+q*(b+c*q)
    def derivative(q):
        return r*r*((H-q*q)*(b+2*c*q)-2*q*D(q))-4*r*C*q+slope
    lo, hi = Q(0), Q(31, 10)
    assert H < hi**2 and derivative(hi) < 0
    for _ in range(28):
        m = (lo+hi)/2
        if derivative(m) > 0:
            lo = m
        else:
            hi = m
    assert derivative(lo) > 0 >= derivative(hi)
    return r*r*max(0, H-lo*lo)*D(hi)-2*r*C*lo*lo+slope*hi


def check(record, W, U):
    start, target, raw = record
    assert len(raw) == 9 and all(type(z) is int and z > 0 for z in raw)
    L = Q(start, 1000)
    e = (10+28*L)/(15-30*L+129*L*L)
    om = up(e*(e-Q(1, 36)))
    dy, dz = sum(U)-3*L, 72*e-2
    assert min(dy, dz) >= 0
    R, y, z = [], [], []
    for p, cap, t in zip(P, U, raw[3:6]):
        eta, low = Q(t, 10000), cap-dy
        assert low > cap/2
        left, right = 2-(72-p)*e, p*e
        R.append(left*right/4-eta**2-2*om*up(low*dy))
        y.append(2*eta-1-2*e)
        z.append(eta-(left+right)/4)
        assert R[-1]+min(low*y[-1], cap*y[-1])+min(left*z[-1], right*z[-1]) > 0

    rows = []
    for i, (weight, penalty) in enumerate(zip((1, 2, 5), (40, 40, 30))):
        s, t = [j for j in range(3) if j != i]
        a, b = P[s], P[t]
        n = a+b
        N = comb(n, 2)
        u = Q(b-3, n-6)
        def blend(j, sign):
            return (u*comb(a-j, 4-j)+sign*(1-u)*comb(b-j, 4-j))/comb(n-2*j, 4-j)
        tau = blend(2, 1)
        v = Q(b-1, n-2)+blend(1, -1)/(3*tau)
        assert 0 < u < 1 and 0 < v < 1 and tau > 0
        T = v*comb(a, 2)+(1-v)*comb(b, 2)
        H = Q((P[i]+4)*(70-P[i]), 144)
        x1 = v*U[s]+(1-v)*U[t]
        x0, d = x1-max(v, 1-v)*dy, 1+U[i]-dy-P[i]*e
        assert 0 < d < W[i] < N
        c0, c1 = (T-x1)/N, (T-x0)/(N-W[i])
        assert 0 < c0 < c1 < x0/W[i]
        A, B = blend(0, 1)+tau*((6-2*J)*c1-6*T/N), 2*J*tau
        r, beta, lam = Q(raw[i], 10000), Q(raw[6+i], 10000), Q(penalty, 100)
        f, h, k = 4*tau**2/lam, om*up(H), 4*d/(N-d)
        m = peak(H, r, A+B*x0/W[i],
                 2*J+f*(h*h+comb(P[i]+4, 2)*e*e-k*H*(1-om/2)),
                 2*f*J*h, f*(J*J+k), 4*r*tau*h*(x1/d-c0))
        fee = lam*N*beta/(N-d)
        rows.append((i, s, t, weight, 2*r*u, 2*r*(1-u), v,
                     2*fee-2*r*H*B, -fee*(beta+2*T/N)-2*r*H*A-m))

    def total(j, k):
        Y = [U[i]-dy*(j == i) for i in range(3)]
        Z = [P[i]*e-dz*(k == i) for i in range(3)]
        V = [R[i]+y[i]*Y[i]+z[i]*Z[i] for i in range(3)]
        return sum(w*(l*V[s]+h*V[t]+cx*(v*Y[s]+(1-v)*Y[t])+cd*(1+Y[i]-Z[i]))
                   for i, s, t, w, l, h, v, cx, cd in rows)
    result = min(total(j, k) for j in range(4) for k in range(3))
    assert result > Q(target, 1000)
    print(start, 'floor', target, 'in thousandths, verified lower bound', float(result))


if __name__ == '__main__':
    with gzip.open(Path(__file__).with_name('cuts38.json.gz')) as src:
        groups = json.load(src)
    data, _, _, _, caps, _ = groups[2]
    ranges, floors, ceilings = data[-3:]
    assert len(groups) == 3 and data[0] == [7, 12, 17]
    assert ranges == [[7194, 153], [7346, 139], [0, 136]]
    assert [f[:2] for f in floors] == [[7194, 33681], [7346, 37284]]
    W, U = [[Q(k, 1000) for k in row] for row in ceilings]
    assert len(W) == len(U) == len(caps)//2 == 3 and len(caps) == 6
    assert all(0 < Q(*pair) <= limit for pair, limit in zip(caps, W+U))
    for row in floors:
        check(row, W, U)
