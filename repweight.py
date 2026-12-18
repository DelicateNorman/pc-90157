"""Independent rational replay, via mass bounds and quadratic inequalities."""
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

def replay(s,L,U):
    y=Q(27,10)
    c0=Q(16)-Q(240,10000)-Q(330,10000**2)
    assert Q(639,40)<c0
    if s:
        c=Q(min(s,31))/y
        a=Q(1)
        T=c0+(s-1)*y
    else:
        a=Q(21,2)*(Q(21,2)-y)/c0/(c0-y)
        c=(31*(5-y)+11)/c0/(c0-y)
        T=c0+(L-Q(512,10000))*300/16/(16-y)
    def act(n):
        if not n:return Q(0)
        ub=hi(min(c*root(n*U),n*c))
        if s:ub=min(ub,n*s/(4*y-4))
        return ub
    # Solve each upper bound from the two quadratic inequalities.
    odd={16:Q(0)}
    for j in reversed(range(1,16)):
        A=act(31-2*j)/j+odd[j+1]
        h=(1-a)*(16-j)
        b=hi(min(1+A,(a+A+root((a+A)**2+4*h))/2))
        assert b>=1+A or (b>=0 and b*(b-A-a)>=h)
        odd[j]=b
    # If the first mass exceeds T, obtain successive positive masses.
    # Accumulate the odd-ratio products from each possible restart.
    mass=[Q(1)]
    rates=[Q(0),T]
    costs=[c*U]
    for j in range(1,17):
        m=mass[-1]*rates[-1]
        assert m>0
        mass.append(m)
        costs.append(act(32-2*j)*m)
        product=Q(1)
        for i in range(j-1,-1,-1):
            product*=odd[i+1]
            costs[j]=min(costs[j],costs[i]*product)
        bound=(rates[j]-min(1,a+(1-a)*(17-j)/rates[j]))*m-costs[j]/j
        assert bound>0
        rates.append(Q(S*bound//m,S))
        assert 0<rates[-1]*m<=bound
    return rates[-1]

def test():
    low=[replay(i,0,Q(3,5)) for i in range(2,1+int(4960/27))]
    # Use a different, finer partition and slightly stronger input constants.
    high=[replay(0,Q(i,128),Q(i+1,128)) for i in range(76,32*128)]
    assert min(low)>Q(3,4) and min(high)>Q(1,5)
    return len(low),min(low),len(high),min(high)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print(test())
