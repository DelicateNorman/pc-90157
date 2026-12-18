"""Rational controls for convolution.md. Run with assertions enabled."""
from fractions import Fraction as F
from math import comb, factorial as fac


def expup(t):
    n = 20
    return sum(t**i / fac(i) for i in range(n)) + t**n / fac(n) / (1-t/(n+1))


def bounds():
    g = F(11, 10)
    h = F(1049, 1000)
    z = F(2967, 1000)
    t = F(2842, 1000)
    assert h*h > g and z*z > 8*g and t*t > 2*(g+1/g)**2
    assert F(14, 10)**2 < 2 and 2*F(14, 10) > F(11, 7)
    # sin is decreasing here. Alternating lower truncation after degree 15.
    sinlo = sum((-1)**i*t**(2*i+1)/fac(2*i+1) for i in range(8))
    assert sinlo > 0 and t < F(314, 100)
    B = h*expup(z)*z
    K = 2*B*((z+3)/2+10)*t/sinlo
    assert K < 15500 and F(4*15500, 700000) < 1-1/g
    print("K upper bound under", (K.numerator//K.denominator)+1)

    lowerpi, upperpi = F(314,100), F(22,7)
    assert upperpi**2 < F(99, 10)
    assert 4*(lowerpi**2/4-F(1, 20)) > 9
    assert 1-F(1, 7)**2/6 > F(99, 100)
    assert 4*(1-upperpi**2/20) >= 2
    assert expup(F(10,3)) < 29 and F(10,3)**2 > 11
    assert h < F(21,20) and F(21,20)*29*F(10,3) < 102
    assert F(21,20)*29*(F(100,9)+10)/2 < 330
    assert 2*(F(330,10)+102)*10 == 2700
    assert F(4*2700*11*5,10) == 59400 < 250**2
    assert expup(F(13,4))+1 < 28
    assert F(1,20)*13 < F(3,4)
    assert F(1,11)+F(3,4) < 1
    print("rate estimate", F(59400,250**2))


def pathcheck(r, alpha, u):
    a = 2*r
    lam = F(5, 2)  # also stress the local estimates above the theorem
    c = max(j*j*(a+1-j) for j in range(1, a+1))
    D = F(a*a, c)
    v = lam*u/c
    beta = 1-alpha
    def w(j):
        return v*j*j*(a+1-j) if 1 <= j <= a else F(0)

    assert all(abs(w(i)-w(i+1)) <= lam*D for i in range(a+1))
    assert (2*a+1)*v <= D
    counts = [0]*5
    # Enumerate paths backwards from the output. Include the exterior even
    # outputs of (9), both endpoint omissions and the terminal comparison.
    for j in range(-2, a+3):
        if j % 2 and not 1 <= j <= a:
            continue
        sites = [j] if j % 2 else [b for b in (j-2, j, j+2, j-4, j+4)
                                    if 2 <= b <= a-2]
        if j == a:
            sites.append(None)
        for length in range(1-j%2, 9, 2):
            for p in range(length+1):
                for s in range(length-p+1):
                    q = length-p-s
                    lo = j-s
                    hi = lo+q
                    h = hi-p
                    assert h % 2
                    allowed = min(h, lo) >= 1 and max(j, hi) <= a
                    value = F(1)
                    if allowed:
                        for t in range(h+1, hi+1):
                            value *= (w(t) if t % 2 else 1)/(1+(h+t+1)*alpha*v)
                        for t in range(lo+1, hi+1):
                            value *= w(t) if t % 2 == 0 else 1
                        for t in range(lo+1, j+1):
                            value *= (w(t) if t % 2 else 1)/(1+(t+j)*beta*v)

                    for b in sites:
                        off = 0 if b is None else abs(b-j)//2
                        if b is None:
                            if not allowed:
                                continue
                            ref = F(0)**(length//2)
                            val = value
                            counts[0] += 1
                        else:
                            ref = w(b)**(length//2)
                            if not 1 <= j < a:
                                val = F(0)**(length//2)
                                counts[1] += 1
                            else:
                                val = value if allowed else F(0)
                                counts[2 if allowed else 3] += 1
                                if j % 2:
                                    counts[4] += 1
                        cost = D*lam**(length//2)*(length+F(length**2, 2)+length*off)
                        assert abs(val-ref) <= cost
    assert min(counts) > 0
    return counts


def inverse(n):
    # Coefficients of (7) and the inverse as polynomials in S and S^{-1}.
    def row(h, scale):
        return {k: scale*(-1)**(h-k)*comb(2*h,h+k) for k in range(-h, h+1)}

    t = [F(1)]
    for i in range(1, n+1):
        t.append(-sum(t[i-j]*(-1)**j/fac(2*j+1) for j in range(1, i+1)))
        assert t[-1] > 0
        # Inverse in the variable w. Test every Laurent coefficient.
        z = {}
        for j in range(i+1):
            a = row(i-j, F(1,fac(2*(i-j)+1)))
            b = row(j, (-1)**j*t[j])
            for k, x in a.items():
                for l, y in b.items():
                    z[k+l] = z.get(k+l, 0)+x*y
        assert not any(z.values())
    print(n, "nonconstant inverse orders with zero residual")



if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    bounds()
    inverse(18)
    counts = [pathcheck(r, al, u) for r in (3, 5, 9, 20)
              for al in (F(0), F(1, 2), F(99, 100), F(1))
              for u in (F(0), F(1, 3), F(1))]
    print("Path bounds: terminal, exterior, present, omitted, odd subset")
    print([sum(t) for t in zip(*counts)])
