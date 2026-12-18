"""Independent finite moment test: quadratic test, mass products and a different cover."""
try:
    from gmpy2 import mpq as Q
except ImportError:
    from fractions import Fraction as Q
from math import isqrt
D=10**12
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



def ratio(A,b,K,e,t,top):
    # If x=1/T1, r <= A-b*x+sqrt(K*x*r), bound r+e*x.
    lo=1/top if top else Q(0)
    hi=1/t
    assert A-b*hi>0 and 0<=lo<=hi and K>0
    def valid(v):
        c=v-A
        h=b-e
        # Slope in r and sign of (r-A+bx)^2 - K*x*r at r=v-e*x.
        if min(c+h*x-K*x/2 for x in (lo,hi))<0:return False
        p=h*h+K*e
        u=2*c*h-K*v
        x=min(hi,max(lo,-u/(2*p))) if p else hi
        return p*x*x+u*x+c*c>=0
    # A few candidate tangents to find a tight rational v.
    angles=[Q(1,4)]
    for x in (lo,hi):
        if x:
            angles.append(1/(1+sqrtplus(1+4*(A-b*x)/(K*x))))
    if b>0:
        angles.append(K/(2*(sqrtplus((b-e)**2+e*K)+b-e)))
    def bound(a):
        z=K/(4*a)-b+e*(1-a)
        return (A+max(z*lo,z*hi))/(1-a)
    v=above(min(bound(a) for a in angles if 0<a<1))
    assert valid(v)
    return v


def replay(m,M,raw,s=0,L=0,U=0,A=0,H=0,left=0,right=None):
    d,e=cap(m),cap(M)
    mu=Q(16,m)
    if s:
        t=d+Y*(s-1)
        z=a=Q(1)
        purity=raw
        c=min(Q(31)/Y,(s-1)/Y+1/d)
        delta=raw-32*Q(16,M)
        v=above((4*s*mu+c*delta+sqrtplus(c*delta*(c*delta+8*s*mu)))/2)
        assert v>=2*s*mu and (v-2*s*mu)**2>=c*delta*v
        init=min(v,purity*c)/t
        top=None
    else:
        assert 0<=L<U<=e and 0<A<H<=32
        def weight(x):return max(x-Y,0)*x/d/(d-Y)
        z=min(Q(1),weight(U))
        a=min(z,weight((e+5)/2),weight(e-(L-5)))
        assert a>0
        t=d+265*A/e/(e-Y)
        top=t+right if right else None
        t+=left
        assert not top or t<top
        purity=H+32*mu
        c=(31*(5-Y)+e-5)/d/(d-Y)
        init=purity*c/t
        B=L*max(Q(0),L-Y)/e/(e-Y)
        avg=2*mu/Y
        init=min(init,ratio(avg,avg*B*max(Q(0),L-Y),c*H,0,t,top))
        if L>=5:
            tail=(31*(5-Y)+e-L)/d/(d-Y)
            origin=2*(16-L)/15
            main=min(origin,2*mu+sqrtplus((origin/L-Q(2,M))*H))
            if top:tail=min(tail,(top-L*B)/Y**2)
            init=min(init,(main*z+tail*purity)/t,
                     ratio(avg,avg*L*B,tail*H,main*z,t,top))
    def action(n):
        g=c*min(n,sqrtplus(n*purity))
        if s:return min(g,n*((s-1)/(Y-1)+1/(d-1))/4)
        g=min(g,c*(mu*n+sqrtplus(n*H)))
        if top and L>=5:
            g=min(g,z*min(2,n/(4*L-4))+(top-L*B)*min(2,n/(4*Y-4))/Y)
        return g
    def factor(j):return Q(j*(M-15+j)-2*j-2,j*(M-15+j))
    odd={16:Q(0)}
    for i in range(15,0,-1):
        r=odd[i+1]*factor(i)+action(31-2*i)/i
        h=(z-a)*z*Q((16-i)*(M-16+i),M-1)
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
        k=min(U,e) if i==1 and not s else Q((17-i)*(M-16+i),M)
        gain=max((t-z)*mass,(t-a)*mass-(z-a)*z*k*mass/t)-cost/i
        if gain<=0:return Q(0)
        t=Q((gain*D)//(mass*factor(i)),D)
        if not t:return Q(0)
        mass*=t
        assert 0<mass*factor(i)<=gain
    return t


def test():
    marks=(800,820,860,910,980,1060,1160,1290,1440,1600)
    boundaries=(102,101,99,98,96,95,93,91,90)
    low=[]
    high=[]
    for m,M,pct in zip(marks[:-1],marks[1:],boundaries,strict=True):
        raw=Q(pct,100)
        low.extend(replay(m,M,raw,i) for i in range(2,1+int(496/Y)))
        assert min(low)>0
        start=len(high)
        def cover(l,u,p,q,k=0):
            def run(a=0,b=None):
                return replay(m,M,raw,0,l,u,p,q,a,b)
            value=run()
            if value>0:
                high.append(value)
                return
            if l>5 and u-l<=Q(1,3) and q-p<=1:
                # Ascending upper endpoints. Keep both halves only on success.
                for j in (3,6,9,12,15,18,24,32):
                    h=Q(j,8)
                    x=run(0,h)
                    if not x:break
                    y=run(h)
                    if y>0:
                        high.extend((x,y))
                        return
            assert k<26,(m,l,u,p,q)
            if l>=12 and (u-l)*2>q-p:
                x=(l+u)/2
                cover(l,x,p,q,k+1)
                cover(x,u,p,q,k+1)
            else:
                x=(p+q)/2
                cover(l,u,p,x,k+1)
                cover(l,u,x,q,k+1)
        cuts=(Q(0),Q(12),Q(15),Q(31,2),cap(M))
        for a,b in zip(cuts,cuts[1:]):
            cover(a,b,raw-Q(512,m),Q(32))
        print("quadratic",m,M,pct,len(high)-start,int(D*min(high[start:])))
    return len(low),int(D*min(low)),len(high),int(D*min(high))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print(test())
