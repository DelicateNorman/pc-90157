"""Low-purity replay: products of odd bounds, exact square tests and scaled masses."""
from fractions import Fraction as R
from math import comb,isqrt,prod
D=2**42


def sqrt_hi(v):
    r=R(1+isqrt(v*D**2//1),D)
    assert r>0 and r*r>=v>=0
    return r


def check(s):
    d=R(16*350*(350-15)-330,350**2)
    y=R(8,5)
    C=min(R(31)/y,(y+(s-1)*d)/(d*y))
    avg=R(16,350)
    # Solve (cost - 2s avg)^2 <= C cost/100 with an upper root bound.
    a=2*s*avg
    j=C/100
    u=a+(j+sqrt_hi(j*j+4*a*j))/2
    assert u>=a+j/2 and (u-a)**2>=j*u
    cost0=min(C*(32*avg+R(1,100)),u)

    def action(l):
        # Bound the centered part against a centered rank-l projection.
        return C*(avg*l+sqrt_hi(R(l*(1600-l),1600*100)))

    def h(i):
        a=i*(785+i)
        return R(a-2-2*i,a)

    odd=[R(0)]*17
    for i in range(1,16):
        # Sum over the final step in the expansion of the odd recurrence.
        odd[i]=sum(prod(h(k) for k in range(i,p))*(1+action(31-2*p)/p)
                   for p in range(i,16))
    restart=[cost0]
    mass=R(1)
    rate=d+y*(s-1)
    for i in range(1,17):
        mass*=rate
        assert mass>0
        restart.append(mass*action(32-2*i))
        cost=min(restart[k]*prod(odd[k+1:i+1]) for k in range(i+1))
        gap=(rate-1)*mass-cost/i
        assert gap>0
        rate=R(D*gap//(h(i)*mass),D)
        assert rate>0 and rate*h(i)*mass<=gap
    return int(D*rate)


def test():
    values=[check(i) for i in range(2,1+int(R(comb(32,2)*5,8)))]
    return len(values),2+values.index(min(values)),min(values)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print(test())
