"""Independent finite moment test: Young's inequality, mass products and a different cover."""
try:
    from gmpy2 import mpq as Q
except ImportError:
    from fractions import Fraction as Q
from math import isqrt
D=10**11
Y=Q(27,10)


def above(x):
    a=Q(-(-D*x//1),D)
    assert a>=x
    return a


def sqrtplus(x):
    u=Q(isqrt((D**2*x)//1)+1,D)
    assert u>0 and u*u>x>=0
    return u


def cap(m):
    return Q(16*m*(m-15)-330,m**2)


def replay(m,M,s=0,L=0,U=0,A=0,H=0):
    d,e=cap(m),cap(M)
    mu=Q(16,m)
    if s:
        t=d+Y*(s-1)
        z=a=Q(1)
        purity=Q(4,5)
        c=min(Q(31)/Y,(s-1)/Y+1/d)
        init=purity*c/t
    else:
        assert 0<=L<U<=e and 0<A<H<=32
        def weight(x):return max(x-Y,0)*x/d/(d-Y)
        z=min(Q(1),weight(U))
        a=min(z,weight((e+5)/2),weight(e-(L-5)))
        assert a>0
        t=d+300*A/e/(e-Y)
        purity=H+32*mu
        c=(31*(5-Y)+e-5)/d/(d-Y)
        init=purity*c/t
        if L>=5:
            term=U*(U-5)*2*(16-L)/15
            init=min(init,(purity*(e-L+31*(5-Y))+term)/d/(d-Y)/t)
        # sqrt(c*H*q)*v <= theta*q + c*H*v^2/(4*theta)
        u=2*mu/Y
        w=u*L*max(Q(0),L-Y)**2/e/(e-Y)
        for i in range(1,33):
            theta=Q(i,64)
            init=min(init,(u+max(Q(0),c*H/(4*theta)-w)/t)/(1-theta))
    def action(n):
        g=c*min(n,sqrtplus(n*purity))
        if s:return min(g, n*((s-1)/(Y-1)+1/(d-1))/4)
        return min(g, c*(mu*n+sqrtplus(n*H)))
    def factor(j):return Q(j*(M-15+j)-2*j-2,j*(M-15+j))
    odd={16:Q(0)}
    for i in range(15,0,-1):
        r=odd[i+1]*factor(i)+action(31-2*i)/i
        h=(z-a)*(16-i)
        b=above(min(r+z,(r+a+sqrtplus((r+a)**2+4*h))/2))
        assert b>0 and (b>=r+z or b*(b-r-a)>=h)
        odd[i]=b
    # Masses in units of the first mass, with bounds from every earlier restart.
    mass=Q(1)
    costs=[init]
    for i in range(1,17):
        assert mass>0 and t>0
        cost=action(32-2*i)*mass
        product=Q(1)
        for j in range(i,0,-1):
            product*=odd[j]
            cost=min(cost,product*costs[j-1])
        costs.append(cost)
        gain=max((t-z)*mass,(t-a)*mass-(z-a)*(17-i)*mass/t)-cost/i
        if gain<=0:return Q(0)
        t=Q((gain*D)//(mass*factor(i)),D)
        if not t:return Q(0)
        mass*=t
        assert 0<mass*factor(i)<=gain
    return t


def test():
    marks=(1600,1675,1775,1900,2050,2220,2440,2690,2970,3270,3600)
    low=[]
    high=[]
    for m,M in zip(marks,marks[1:]):
        low.extend(replay(m,M,s) for s in range(2,1+int(496/Y)))
        assert min(low)>0
        def cover(l,u,p,q,k=0):
            t=replay(m,M,0,l,u,p,q)
            if t>0:
                high.append(t)
                return
            assert k<24,(m,l,u,p,q)
            if l>=12 and (u-l)*2>q-p:
                x=(u+l)/2
                cover(l,x,p,q,k+1)
                cover(x,u,p,q,k+1)
            else:
                x=(p+q)/2
                cover(l,u,p,x,k+1)
                cover(l,u,x,q,k+1)
        cuts=(Q(0),Q(12),Q(15),Q(63,4),cap(M))
        for a,b in zip(cuts,cuts[1:]):
            cover(a,b,Q(4,5)-Q(512,m),Q(32))
    return len(low),int(D*min(low)),len(high),int(D*min(high))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print(test())
