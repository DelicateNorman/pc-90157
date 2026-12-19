"""Prefix comparisons by pooling at all knots."""
from math import isqrt
from sectorsrange66 import Q,LIST
from rangeparams66 import gain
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

def certify(m,z,h):
    g=Q(z,1000)
    d=Q(16*m*(m-15)-h,m*m)
    planes=[row[1:]for row in LIST if row[0]==m]
    anchor=m-max(b for b,t,p in planes)
    tau=1-Q(2,m-15)
    U=[Q(0)]+[up(Q(gain[m],100))]*m
    for j in range(1,anchor+1):
        b=m-j
        u=up(g*j*b/(2*m))
        p=Q(16,m)+u/j
        if p<=Q(13,25):
            den=d*d*(tau+(1-tau)*p)-(2*d-1)*p*p
            f=(p+d*tau)*p*(1-p)/den
            s=((p+tau*d)*(1-2*p)+p-p*p-f*(d*d*(1-tau)-2*(2*d-1)*p))/den
            assert s>0 and f>s*p
        else:f=Q(m-16,4*(m-15))/(d-1)
        U[j]=up(j*j*d*f)
        if j>=30:
            for i in range(b):
                slope=Q(30-j-2*i,2)
                assert slope<=0
                U[j]=min(U[j],up((16-i)*(j-15+i)+slope*(Q(32*b,m)-2*i-2*u)))
    for b,t,p in planes:
        j=m-b
        U[j]=min(U[j],up((p+t*up(g*j*b/(2*m)))/100))
    v=U[anchor]
    knots={Q(0),v/anchor}
    for i,y in enumerate(U):
        if i!=anchor:
            x=(y-v)/(i-anchor)
            if 0<x<v/anchor:knots.add(x)
    def clearance(t):
        a=slopes([min(y,v+(i-anchor)*t)for i,y in enumerate(U)])
        return d-dot(a,a)
    gap=min(map(clearance,knots))
    assert gap>0,(m,z,h,float(gap))
    return len(knots),int(10**9*gap)
