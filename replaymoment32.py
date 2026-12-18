"""Independent rational replay, via mass bounds and quadratic inequalities."""
try:
    from gmpy2 import mpq as Q
except ImportError:
    from fractions import Fraction as Q
from math import isqrt
S=10**10

def hi(u):
    z=Q(-(-u*S//1),S)
    assert z>=u
    return z

def root(u):
    v=Q(1+isqrt(u*S*S//1),S)
    assert v>=0 and v*v>=u
    return v

def replay(s,L,U,first=0,last=16):
    z=Q(1)
    y=Q(27,10)
    c0=Q(16)-Q(240,3600)-Q(330,3600**2)
    assert Q(15933,1000)<c0
    if s:
        c=Q(min(s,31))/y
        a=Q(1)
        T=c0+(s-1)*y
    else:
        def val(x):return x*max(Q(0),x-y)/(c0*(c0-y))
        z=min(Q(1),val(last))
        a=min(z,val(Q(21,2)),val(21-first))
        assert 0<a<=z
        c=(31*(5-y)+11)/c0/(c0-y)
        T=c0+(L-Q(512,3600))*300/16/(16-y)
    def act(n):
        if not n:return Q(0)
        ub=hi(min(c*root(n*U),n*c))
        if s:ub=min(ub,n*s/(4*y-4))
        return ub
    # Solve each upper bound from the two quadratic inequalities.
    odd={16:Q(0)}
    for j in reversed(range(1,16)):
        A=act(31-2*j)/j+odd[j+1]
        h=(z-a)*(16-j)
        b=hi(min(z+A,(a+A+root((a+A)**2+4*h))/2))
        assert b>=z+A or (b>=0 and b*(b-A-a)>=h)
        odd[j]=b
    # If the first mass exceeds T, obtain successive positive masses.
    # Accumulate the odd-ratio products from each possible restart.
    mass=[Q(1)]
    rates=[Q(0),T]
    cost=c*U
    if first>5:
        main=2*last*(last-5)*(16-first)/15
        other=U*(11-(first-5))
        cost=min(cost,(U*31*(5-y)+other+main)/c0/(c0-y))
    costs=[cost]
    for j in range(1,17):
        m=mass[-1]*rates[-1]
        assert m>0
        mass.append(m)
        costs.append(act(32-2*j)*m)
        product=Q(1)
        for i in range(j-1,-1,-1):
            product*=odd[i+1]
            costs[j]=min(costs[j],costs[i]*product)
        bound=(rates[j]-min(z,a+(z-a)*(17-j)/rates[j]))*m-costs[j]/j
        assert bound>0
        rates.append(Q(S*bound//m,S))
        assert 0<rates[-1]*m<=bound
    return rates[-1]


def test():
    low=[replay(i,0,Q(17,25)) for i in range(2,1+int(Q(4960,27)))]
    limits=[Q(i,100) for i in (0,1500,1580,1588,1590,1592,1594,1600)]
    high=[]
    for x,h in zip(limits,limits[1:]):
        vals=[replay(0,Q(p,125),Q(p+1,125),x,h) for p in range(85,4000)]
        high.extend(vals)
    assert min(low)>Q(13,100) and min(high)>Q(17,100)
    return len(low),int(S*min(low)),len(high),int(S*min(high))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print(test())
