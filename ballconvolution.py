"""Independent numerical checks of the examples in (2)."""
from flint import arb, ctx
from fractions import Fraction as Q

ctx.prec = 320
ctx.threads = 1


def test(r):
    a = 2*r
    h = (2*a+2)//3   # continuous maximum at 2*(a+1)/3
    c = max(j*j*(a+1-j) for j in [h, h+1])
    if r == 700000:
        g, lam, limit = arb(11)/10, arb(2), Q(2)
    else:
        delta = 250/arb(r).sqrt()
        g = 1+(delta/5).sqrt()
        lam, limit = arb.pi()**2/4-delta, Q(12,5)
        assert arb(limit.numerator)/limit.denominator < lam
    z = 2*(lam*g).sqrt()
    t = lam.sqrt()*(g+1/g)
    A = g.sqrt()*z.exp()*(z*z+3*z)/2
    B = g.sqrt()*z.exp()*z
    K = 2*(A+B/(g-1))*t/t.sin()
    assert t < arb.pi() and 4*K/r < 1-1/g
    k = r+int(c/limit)+1
    e = Q(c,2*k)+Q(c,2*(k-r))   # l=k
    assert 1 < e < limit
    print(r, 'symmetric e', float(e), 't', float(t), 'ratio', float(4*K/r/(1-1/g)))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("enable assertions")
    for r in [700000, 25000000, 10**9, 10**24, 10**80]:
        test(r)
