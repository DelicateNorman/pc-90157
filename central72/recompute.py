"""Independent rational replay of the fourth-order inequalities in 72 orbitals.

The price identities, spectral comparison, prefix prices and overlap tree
are separate inputs. This check verifies the envelope built from those
prices, the replacement costs, and both branches of all 18 spectral bands.
Only the Python standard library is required.
"""
from fractions import Fraction as Q
from math import comb, isqrt, lcm
from pathlib import Path
import json
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
HERE = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("Enable Python assertions for the rational checks")

PARTICLES = (18, 18, 36)
MEAN_EDGE = Q(7276, 1000)
CLOSE = Q(1, 8)
BASE = Q(1, 36)
BANDS = (0, 6300, 6500, 6700, 6850, 6950, 7050, 7100, 7150, 7175,
         7200, 7220, 7240, 7250, 7260, 7265, 7270, 7273, 7276)


def ceiling_root(x):
    # Least upper approximation on a dyadic grid, including perfect squares.
    assert x >= 0
    a = x.numerator << 80
    b = x.denominator
    j = isqrt(a // b)
    z = Q(j + (b*j*j != a), 1 << 40)
    assert z*z >= x
    return z


def occupation(x):
    return (14 + 39*x) / (21 - 42*x + 180*x*x)


def envelope():
    # Length 1..16 uses the individual coefficient cap. The rest uses the
    # simple linear price sums or the four separate norming bounds.
    data = json.loads((HERE / 'deep8' / 'p8.json').read_text())
    assert len(data) == 20
    prices = {1: 24969, 2: 24476, 3: 23617, 4: 22370}
    charges = (502**2, 502**2, 501**2)
    vector = [486281]*16 + [449128]*15 + [439223, 411221, 276985, 156776, 74439]
    assert len(vector) == 36 and vector == sorted(vector, reverse=True)
    start = Q(13, 2)
    M = Q(vector[0], 10**6)
    assert M**2 >= start*occupation(start)
    total = 0
    for length, increment in enumerate(vector, 1):
        total += increment
        if length <= 16:
            continue
        d = 36 - length
        if d in prices:
            assert total**2 >= prices[d]*10**10
        else:
            row = data[d]
            assert len(row) >= 10 and all(type(i) is int for i in row)
            assert min(row[4:]) >= 0
            cost = (sum(row[:3]) + 2*d*row[3])*10**6
            for i, cap in enumerate(charges):
                cost += 504000*row[4+2*i] + cap*row[5+2*i]
            assert cost >= 0 and 3000*total**2 >= cost
    b, c, d = [Q(sum(i**j for i in vector), 10**(6*j)) for j in (2, 4, 6)]
    assert b < Q(7278107, 10**6)
    assert Q(1577356, 10**6) < c < Q(1578, 1000)
    assert d < Q(347163, 10**6)
    return M, b, c, d


def odd_trace(n):
    # Triangular transfer inversion for the raw self traces. A second
    # triangular inversion removes the divided lifts from lower orders.
    values = []
    for j in range(1, n+1, 2):
        raw, primitive = [], []
        for r in range(4):
            transfer = comb(n-j, r)*comb(n-j+r, r)
            known = sum((-1)**i*comb(n-i, r-i)*raw[i] for i in range(r))
            raw.append((-1)**r*(transfer-known))
            lifts = sum(primitive[i]*Q(comb(n-i, r-i)**2, comb(72-2*i, r-i))
                        for i in range(r))
            primitive.append(Q(raw[r])-lifts)
        shift = Q(97, 6)*primitive[1] if n == 19 else (
            Q(4, 5)*primitive[1] + Q(271, 500)*primitive[3])
        values.append(raw[3]+shift)
    return max(values)


def multipliers():
    t19, t37 = odd_trace(19), odd_trace(37)
    assert (t19, t37) == (Q(516287, 432), Q(2918091587, 351900))
    assert 59*t19 < 266**2 and 266*t37 < 1486**2
    # Change only the contraction costs, variance coefficient and slope
    # of the common row. Theta is nonnegative, Delta = 36^2 S.
    def theta(q, m):
        return q + sum(Q(2*x, (68-p)*(69-p)) for p, x in zip(PARTICLES, m))

    old_q, new_q = Q(298, 100000), Q(105, 10000)
    assert theta(old_q, (259, 259, 1496)) > theta(new_q, (266, 266, 1486))
    variance = Q(18**2, 69**2)*(58/old_q - 60/new_q)
    assert variance > 0
    change = Q(9, 4)*82*(Q(187, 100)-Q(186, 100))/Q(110108, 100000)
    _, _, denominator, active, integers = json.loads((HERE / 'trialend.json').read_text())
    assert type(denominator) is int and denominator > 0
    assert len(integers) == 956 and all(type(z) is int for z in integers)
    assert len(active) == 58 and active == sorted(set(active))
    assert all(type(i) is int and 0 <= i < len(integers) for i in active)
    # Reconstruct integer prices with their common denominator still present.
    def price(index):
        value = integers[index]
        assert value > 0
        return value if index in active else value*denominator

    return price(122), price(933), price(955), variance*CLOSE-change


def required(lo, hi, far, prices):
    w4, w3, wt, gain = prices
    # The stored tail is the trace of (X-B)(B-p)^2 plus a scalar.
    # At the new edge x the scalar is (hi-x)(hi-p)^2.
    j = [p//2 for p in PARTICLES]
    p = Q(sum(comb(k, 2) for k in j), 3*comb(36, 2))
    mean = Q(sum(comb(k, 2) for k in PARTICLES), 3*comb(72, 2))
    assert Q(11, 100) < p < mean
    old_hi = Q(sum(k*(37-k) for k in j), 108) - Q(555, 1000)
    old_x = Q(11, 10)
    x = (Q(23, 20) if far else Q(1)) + MEAN_EDGE-hi
    assert x < hi <= MEAN_EDGE < old_hi
    if old_x >= x:
        assert lo >= p
        v = (lo-p)**2
    else:
        v = 60
    # Evaluate the old and new costs at the same endpoint of the
    # interval for Tr(B-p)^2. The cubic trace cancels exactly.
    old = old_x*v + (old_hi-old_x)*(old_hi-p)**2
    new = x*v + (hi-x)*(hi-p)**2
    credit = (old-new)*wt + (gain*w3 if far else 0)
    return Q(2237, 10) - credit/w4


def lift(a, b):
    # Compute the coefficient by successive single lifts instead of a
    # binomial quotient. The primitive degree-three contributions cancel.
    n = a+b
    def coeff(p, j):
        result = Q(1)
        for step in range(4-j):
            result *= Q(p-j-step, n-2*j-step)
        return result

    u = coeff(b, 3)/(coeff(a, 3)+coeff(b, 3))
    average = lambda j, sign: u*coeff(a, j) + sign*(1-u)*coeff(b, j)
    assert average(3, -1) == 0
    tau = average(2, 1)
    v = Q(b-1, n-2) + average(1, -1)/(3*tau)
    T = v*comb(a, 2)+(1-v)*comb(b, 2)
    N = comb(n, 2)
    assert 0 < u < 1 and tau > 0 and 0 < v < 1
    return u, v, tau, T, N, average(0, 1) - 6*tau*T/N


def upper_quartic(values, depth=8):
    # Homogeneous integer de Casteljau. A level of subdivision scales
    # both children by 2^4. Each leaf is bounded by its control polygon.
    denom = lcm(*(x.denominator for x in values))
    layer = [tuple(int(denom*x) for x in values)]
    for _ in range(depth):
        children = []
        for a, b, c, d, e in layer:
            middle = a+4*b+6*c+4*d+e
            children.append((16*a, 8*(a+b), 4*(a+2*b+c), 2*(a+3*b+3*c+d), middle))
            children.append((middle, 2*(b+3*c+3*d+e), 4*(c+2*d+e), 8*(d+e), 16*e))
        layer = children
    return Q(max(max(poly) for poly in layer), denom << (4*depth))


def square_loss(H, J, e, omega, p, r, tau, lam, dmin, N, cmin, bmax):
    # Build both quadratics directly in the degree-two Bernstein basis
    # and multiply in that basis. Only q <= sqrt(H) needs the radical bound.
    end = Q(31, 10)
    h = ceiling_root(H)
    assert 0 < h < end and bmax > 0
    z = omega*h
    sq = (z*z, z*(z+J*end), (z+J*end)**2)
    residual = (H, H, H-end**2)
    turn = 4*r*tau*omega*bmax*h*end
    penalty = (Q(0), turn/2, turn-2*r*cmin*end**2)
    block = []
    for base, remain in zip(sq, residual):
        removed = 4*dmin*(remain-omega*H/2)/(N-dmin)
        block.append(2*J + 4*tau*tau*(base+comb(p+4, 2)*e*e-removed)/lam)
    assert min(block) > 0
    ans = [Q(0)]*5
    for i in range(3):
        for j in range(3):
            w = Q(comb(2, i)*comb(2, j), comb(4, i+j))
            ans[i+j] += w*(r*r*residual[i]*block[j]+penalty[i])
    return upper_quartic(ans)


# Each affine form holds its value at the midpoint and its signed changes
# along the three half-widths. The minimum is attained by choosing each
# sign against its coefficient, after adding all the weighted slots.
ONE = (Q(1), Q(0), Q(0), Q(0))


def line(index, a, b):
    assert a <= b
    out = [(a+b)/2, Q(0), Q(0), Q(0)]
    out[index] = (b-a)/2
    return tuple(out)


def combine(*terms):
    return tuple(sum(weight*seq[i] for weight, seq in terms) for i in range(4))


def extrema(seq):
    span = sum(map(abs, seq[1:]))
    return seq[0]-span, seq[0]+span


def fourth(lo, hi, far, powers):
    M, second, fourth_sum, sixth = powers
    e = occupation(lo)
    low, high = BASE, e
    if lo >= Q(13, 2):
        # Apply weak majorization to 6 M^2 v^2 - v^4 and to v^4.
        lower = fourth_sum-6*M*M*(second-lo)
        low = max(low, lower/(hi*hi))
        high = min(high, fourth_sum/(lo*lo))
    assert BASE <= low <= high <= e < 2*BASE
    # gamma(e-gamma) decreases above BASE. This also covers the bands
    # where the sixth moment envelope is unavailable.
    error2 = BASE*(e-BASE)
    if lo >= Q(724, 100):
        error2 = min(error2, sixth/lo**3-low**2)
    omega = ceiling_root(error2)
    radius = 18*e-Q(1, 2)
    if not far:
        radius = min(radius, ceiling_root(CLOSE*2*(high-BASE)))
    assert radius > 0
    upper = (Q(6819, 1000), Q(6819, 1000), Q(9153, 1000))
    moved = Q(9*28, 18*19)
    vmax = min(upper[0], moved*(3*hi+2*radius)/(1+2*moved))
    # The two equal slots reduce the variables to a three-dimensional box.
    xi = line(1, lo, hi)
    y0 = line(2, (3*lo-upper[2])/2, vmax)
    z0 = line(3, Q(1, 2)-radius, Q(1, 2)+radius)
    y = (y0, y0, combine((3, xi), (-2, y0)))
    z = (z0, z0, combine((2, ONE), (-2, z0)))
    assert extrema(y0)[0] > 0
    y2min = extrema(y[2])[0]
    assert upper[2]/2 < y2min <= upper[2]
    # The two smaller residual vectors are each -1/2 of the last one.
    leakage = omega*ceiling_root(y2min*(upper[2]-y2min))
    removal = []
    for i, p in enumerate(PARTICLES):
        a, b = 2-(72-p)*e, p*e
        tangent = y[i][0]+z[i][0]/2
        constant = a*b/4-tangent**2-(2 if i == 2 else 1)*leakage
        form = combine((constant, ONE), (2*tangent-1-2*high, y[i]),
                       (tangent-(a+b)/4, z[i]))
        assert extrema(form)[0] > 0
        removal.append(form)

    contributions = []
    J = 1-low
    for i, p in enumerate(PARTICLES):
        s, t = [j for j in range(3) if j != i]
        u, v, tau, T, N, sigma = lift(PARTICLES[s], PARTICLES[t])
        lam = Q((33, 33, 22)[i], 100)
        r = Q((258, 258, 73)[i], 1000)
        H = Q((p+4)*(70-p), 144)
        X = combine((v, y[s]), (1-v, y[t]))
        D = combine((1, ONE), (1, y[i]), (-1, z[i]))
        x0, x1 = extrema(X)
        d0, d1 = extrema(D)
        assert 0 < d0 <= d1 < N
        lower_c, upper_c = (T-x1)/(N-d0), (T-x0)/(N-d1)
        assert 0 < lower_c <= upper_c < x0/d1
        beta = X[0]/D[0]-T/N
        assert 0 < beta < 2*(x0/d1-T/N)
        projection = combine((sigma+6*tau*upper_c, D),
                             (2*J*tau, combine((1, X), (-upper_c, D))))
        smallest = sigma+6*tau*upper_c+2*J*tau*(x0/d1-upper_c)
        loss = square_loss(H, J, e, omega, p, r, tau, lam, d0, N,
                           smallest, x1/d0-lower_c)
        tangent = combine((2*beta, X), (-beta*(beta+2*T/N), D))
        bound = combine((2*r*u, removal[s]), (2*r*(1-u), removal[t]),
                        (-2*r*H, projection), (-loss, D),
                        (lam*N/(N-d0), tangent))
        contributions.append(((10, 10, 26)[i], bound))
    return extrema(combine(*contributions))[0]


def run():
    powers = envelope()
    prices = multipliers()
    assert len(BANDS) == 19 and BANDS[0] == 0 and Q(BANDS[-1], 1000) == MEAN_EDGE
    margins = []
    for a, b in zip(BANDS, BANDS[1:]):
        lo, hi = Q(a, 1000), Q(b, 1000)
        assert lo < hi
        for far in (False, True):
            # At the bottom interval the bare weighted sum is nonnegative.
            value = fourth(lo, hi, far, powers) if a else Q(0)
            target = required(lo, hi, far, prices)
            margin = value-target
            assert margin > 0, (a, b, far, value, target)
            margins.append(margin)
            print(a, b, 'large' if far else 'small', 'lower', float(value),
                  'required', float(target), 'margin', float(margin))
    assert len(margins) == 36
    print('verified branches', len(margins), 'least margin', float(min(margins)))


if __name__ == '__main__':
    run()
