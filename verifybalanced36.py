"""Rational checks for balanced36.md; assertions required."""
from fractions import Fraction as Q
from math import comb as C

# Each row is (b, coefficients of theta_3, theta_5, ...).
rows = {
    2: (0, Q(1,3)),
    3: (2, Q(13,22), Q(5,2)),
    4: (5, Q(395,442), Q(121,169), Q(84,13)),
    5: (5, Q(10178,12213), Q(120505,914736), Q(3555,472), Q(31255,708)),
    6: (11, Q(881924,3485075), Q(78036,600875), Q(749008,1131735),
        Q(67501,6137), Q(116896,1805)),
}

def data(k):
    p = 2*k
    t, n = C(p,2), C(3*p,2)
    f = Q(C(2*k,k)**2, C(3*k,k))
    U = Q(2*k+1,3)
    h = Q(k-1,3*(3*k-1))
    return p, t, n, f, U, h

def poly(x, U, h):
    a = Q(1,3)
    return (x - a + a*a/(h+a) - (x-h)*a*a/(h+a)**2
            + (x-h)**2*a*a/((h+a)**2*(U+a)))

def verify(k, row):
    b, *coefs = row
    assert len(coefs)==k-1 and min(coefs)>0
    p,t,n,f,U,h = data(k)
    a = Q(1,3)
    J = t*t/(t+n*a)
    assert 0 <= b < J
    assert 0 < h < Q(t,n) < U and U+(n-1)*h==t
    assert U == Q(t*(3*p-p+2),(p-1)*(3*p))
    assert C(2*k,k)**2*C(3*k,k)**2 == f*C(3*k,k)**3
    # Both cleared sides have degree <= 3.
    for x in (0,h,U,1,U+1):
        assert x*x-(x+a)*poly(x,U,h)==(x-h)**2*(U-x)*a*a/((h+a)**2*(U+a))
    # Affine functional on free coordinates p_2,...,p_{2k/2}.
    for v in [0,*range(2,k+1)]:
        q = [Q(1),Q(p,3)]+[Q(j==v) for j in range(2,k+1)]
        P = q+q[-2::-1]
        theta = []
        for i in range(p+1):
            theta.append(P[i]-sum(Q(C(p-j,i-j)**2,C(3*p-2*j,i-j))*theta[j]
                                  for j in range(i)))
        assert theta[0]==1 and theta[1]==0
        F = sum((-1)**i*x for i,x in enumerate(P))
        S = sum((-1)**i*C(p-i,2)*x for i,x in enumerate(P))
        # Integrate the quadratic by interpolation.
        c = poly(0,U,h)
        l = (poly(1,U,h)-poly(-1,U,h))/2
        r = poly(1,U,h)-c-l
        T = c*n+l*t+r*P[2]
        assert f*T+b*(F-f)-S == sum(x*y for x,y in zip(coefs,theta[3::2]))
    return f,J

if __name__ == "__main__":
    rejected = 0
    for k,r in rows.items():
        f,J = verify(k,r)
        print(k, "trial", f, "trace", C(4*k,2*k), "J-b", J-r[0], "min", min(r[1:]))
        for j in range(len(r)):
            wrong = list(r)
            wrong[j] += Q(1,10**9)
            try:
                verify(k,wrong)
            except AssertionError:
                rejected += 1
            else:
                raise AssertionError((k,j,"accepted changed constant"))
    assert rejected==20
    print("20 altered constants rejected")
