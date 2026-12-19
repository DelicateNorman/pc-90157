"""Single-mode bounds, conditioning on the first 39 pairs."""
from functools import cache
from math import isqrt
from sectors86 import Q,LIST

N=Q(39*4,43)
def up(x):
    assert x>=0
    return Q(1+isqrt(int(x*10**24)),10**12)

def slopes(t):
    out=[]
    for i in range(1,len(t)):
        out.append((t[i]-t[i-1],1))
        while len(out)>1:
            u,c=out[-1];v,b=out[-2]
            if u*b<=v*c:break
            out[-2:]=[(u+v,b+c)]
    v=tuple(z/b for z,b in out for _ in range(b))
    assert len(v)==len(t)-1 and v[-1]>=0
    return v


def dot(x,y):return sum(a*b for a,b in zip(x,y,strict=True))

def profiles(g,d,l,h):
    r=g/2
    m=43
    a=max(0,l,-h)
    def occ(j):
        w=Q(j*(m-j),m)
        b=min(j,39)-Q(39*j,m)
        top=up(r/N)
        if h<0:top-=Q(1,10**12)
        return min(up(r*w),h*b*top+up(r*(1-a*a)*(w-b*b/N)))
    U=[Q(0)]
    tau=Q(13,14)
    for j in range(1,38):
        u=occ(j)
        p=Q(16,m)+u/j
        if p<=Q(13,25):
            den=d*d*(tau+(1-tau)*p)-(2*d-1)*p*p
            f=(p+d*tau)*p*(1-p)/den
            s=((p+tau*d)*(1-2*p)+p-p*p-f*(d*d*(1-tau)-2*(2*d-1)*p))/den
            assert s>0 and f>s*p
        else:f=Q(27,112)/(d-1)
        val=up(j*j*d*f)
        b=m-j
        if 6<=b<=11:
            for i in range(b):
                slope=Q(30-j-2*i,2)
                assert slope<0
                val=min(val,up((16-i)*(j-15+i)+slope*(Q(32*b,m)-2*i-2*u)))
        U.append(val)
    U.extend([up(Q(38262,100))]*6)
    for b,p,t in LIST:
        j=m-b
        U[j]=min(U[j],up((p+t*occ(j))/100))
    cut=U[39]
    knots={Q(0),cut/39}
    for i,v in enumerate(U):
        if i!=39:
            x=(v-cut)/(i-39)
            if 0<x<cut/39:knots.add(x)
    for x in knots:
        yield slopes([min(v,cut+(i-39)*x) for i,v in enumerate(U)])

def certify(z,h,t):
    d=Q(19264-h,1849)
    g=Q(z,1000)
    vals=[];prices=[]
    for j in range(-50,50):
        l=Q(j,50);u=Q(j+1,50)
        for v in profiles(g,d,l,u):
            vals.append(d-dot(v,v))
        if t==550:continue
        k=up(g/(2*N))
        if l>=0:k-=Q(1,10**12)
        a=max(0,l,-u)
        for v in profiles(g,d-Q(1,25),l,u):
            q=[x*x for x in v]
            mass=sum(q)
            b=sum(q[:39])-Q(39,43)*mass
            assert b>=0 and max(q)<=Q(7,25)
            L=l*b*k-up(g*(1-a*a)*(dot(q,q)-mass*mass/43-b*b/N)/2)
            beta=Q(59,500)
            prices.append((L+(d-mass)/beta-Q(7,25)*beta*g/2)/d+Q(t-4,10000))
    assert min(vals)>0,(z,h,min(vals))
    assert not prices or min(prices)>0,(z,h,t,min(prices))
    return len(vals),int(10**9*min(vals)),len(prices),int(10**9*min(prices)) if prices else 10**9
