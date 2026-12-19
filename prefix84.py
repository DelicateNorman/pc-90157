"""Single-mode bounds, conditioning on the first 36 pairs (39 for the low outside count branch)."""
from functools import cache
from math import isqrt
from sectors84 import Q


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

def profiles(g,d,l,h,k,ri,ro):
    N=Q(k*(42-k),42)
    r=g/2
    m=42
    a=max(0,l,-h)
    def occ(j):
        w=Q(j*(m-j),m)
        b=min(j,k)-Q(k*j,m)
        top=up(r/N)
        if h<0:top-=Q(1,10**12)
        return min(up(r*w),h*b*top+up(r*(1-a*a)*(w-b*b/N)*(ri if j<=k else ro)))
    U=[Q(0)]
    tau=Q(25,27)
    for j in range(1,37):
        u=occ(j)
        p=Q(16,m)+u/j
        if p<=Q(13,25):
            den=d*d*(tau+(1-tau)*p)-(2*d-1)*p*p
            f=(p+d*tau)*p*(1-p)/den
            s=((p+tau*d)*(1-2*p)+p-p*p-f*(d*d*(1-tau)-2*(2*d-1)*p))/den
            assert s>0 and f>s*p
        else:f=Q(26,108)/(d-1)
        val=up(j*j*d*f)
        b=m-j
        if 6<=b<=11:
            for i in range(b):
                slope=Q(30-j-2*i,2)
                assert slope<0
                val=min(val,up((16-i)*(j-15+i)+slope*(Q(32*b,m)-2*i-2*u)))
        U.append(val)
    U.extend([up(Q(36658,100))]*6)
    spec=(3,35755,90) if k==36 else (3,35706,360)
    for b,p,t in ((6,31746,200),(5,33262,275),(4,34582,400),spec):
        j=m-b
        U[j]=min(U[j],up((p+t*occ(j))/100))
    cut=U[36]
    knots={Q(0),cut/36}
    for i,v in enumerate(U):
        if i!=36:
            x=(v-cut)/(i-36)
            if 0<x<cut/36:knots.add(x)
    for x in knots:
        yield slopes([min(v,cut+(i-36)*x) for i,v in enumerate(U)])


def certify(z,h,t):
    d=Q(18144-h,1764)
    g=Q(z,1000)
    beta=Q(61,500)
    vals=[];prices=[]
    def visit(k,l,u,left,right,shift,depth=0):
        N=Q(k*(42-k),42)
        if k==39 and (u<=0 or g*N*u*u/2<Q(16*3,42)**2-2*Q(16*3,42)*Q(31,50)+Q(31,50)**2):return
        a=max(0,l,-u)
        coeff=up(g/(2*N))-(Q(1,10**12) if l>=0 else 0)
        scores=[]
        for v in profiles(g,d-(Q(1,25) if shift else 0),l,u,k,right,1-left):
            if not shift:
                scores.append(d-dot(v,v))
            else:
                q=[s*s for s in v]
                mass=sum(q)
                b=sum(q[:k])-Q(k,42)*mass
                assert b>=0 and max(q)<=Q(7,25)
                L=l*b*coeff-up(g*(1-a*a)*(dot(q,q)-mass*mass/42-b*b/N)/2)
                scores.append((L+(d-mass)/beta-Q(7,25)*beta*g/2)/d+Q(t-4,10000))
            if scores[-1]<=0:break
        if min(scores)>0:
            (prices if shift else vals).extend(scores)
            return
        assert depth<17,(z,h,t,k,float(l),float(left),shift,float(min(scores)))
        if (depth<2 or depth%2 or right-left<Q(1,32)) and u-l>Q(1,1000):
            mid=(l+u)/2
            visit(k,l,mid,left,right,shift,depth+1)
            visit(k,mid,u,left,right,shift,depth+1)
        else:
            mid=(left+right)/2
            visit(k,l,u,left,mid,shift,depth+1)
            visit(k,l,u,mid,right,shift,depth+1)
    for k in (36,39):
        for a in range(-8 if k==36 else 0,8):
            for shift in range(1+(t!=550)):
                visit(k,Q(a,8),Q(a+1,8),Q(0),Q(1),shift)
    return len(vals),int(10**9*min(vals)),len(prices),int(10**9*min(prices)) if prices else 10**9
