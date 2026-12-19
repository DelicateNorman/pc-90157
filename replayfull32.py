"""Second verification: secants, transfer coordinates and a scalar quadratic."""
from full32params import limits,planes,extend
from fractions import Fraction as Q
from math import isqrt
from replayprefixrange66 import profile
import replaysectorsrange66 as active
import gzip,json
from pathlib import Path

def root(x):
    assert x>=0
    return Q(1+isqrt(int(x*2**110)),2**55)

def boundary(m,z,h):
    d=16-Q(240,m)-Q(h,m*m)
    p=Q(240,m*(m-1))
    g=Q(z,1000)
    S,w=limits[m]
    w=Q(w,100)
    B=(d-p)**2*(d-2)
    assert 0<p<1<2<w<d
    mu=Q(16,m)
    eta=1-2*mu
    delta=2*mu-Q(1,2)
    v=Q(3,4)
    def price(y):return Q(m-16,4*(m-15))/(y-1)-Q(1,m)
    assert price(d)>0 and delta>0
    def exclude(y,u,third=False):
        a,b=price(y),price(u)
        if third:
            assert y==u==w
            s=q=Q(3)
            T=3*w;off=0
            def charge(c):return 18*a*(c-delta)**2
            M=18*a
        else:
            assert 2<=u<=y<=d and b>=a
            s=1+v;q=1+v*v
            T=y+v*u
            off=v*(1-v)*u
            def charge(c):
                i=c-delta;j=v*(c-v*delta)
                return 2*(a*(i+j)**2+(b-a)*j*j)
            M=2*(a*s*s+(b-a)*v*v)
        U=T+s*eta
        c=(T/16+3*U/(m-16))/2-s/m
        if c<=delta or U<=0:return False
        # Bound the norm at T+t by its value at T and the norm of t times its slope.
        e=root(g*charge(c))
        slope=root(g*M)*(Q(1,16)+Q(3,m-16))/2
        return (T*T/16+U*U/(m-16)>T-off+mu*eta*q+s*(T+U)/m+M/8+e and
                2*(T/16+U/(m-16))>1+2*s/m+slope)
    assert exclude(w,w,True)
    def interval(l,r):
        # Two largest eigenvalues y>=u, with u in [l,r].
        b=min(w,r)
        def fits(Y):
            return ((b-2)*S+(r-b)*(r-p)**2+max(0,Y-b)*(Y-p)**2)<=B
        if fits(d):return 1
        a=l;t=d
        if fits(l):
            for i in range(16):
                mid=(a+t)/2
                if fits(mid):a=mid
                else:t=mid
        if exclude(a,l):return 1
        assert r-l>Q(1,10**6),(m,z,float(l),float(a))
        x=(2*l+r)/3;y=(l+2*r)/3
        return interval(l,x)+interval(x,y)+interval(y,r)
    return interval(Q(2),d)
def read(t):
    m,z,a,h,x,lo,v,w,den,indices,mults=t
    co=price=0

    assert den>0 and all(type(u) is int for u in [den,*indices,*mults,*v,*t[:6]])
    assert indices==sorted(set(indices)) and indices[0]>=0 and indices[-1]<len(mults) and len(indices)==84+m
    y=[s*den for s in mults]
    for j in indices:y[j]//=den
    validate(8,m,v,w)
    d=[R(x,y) for x,y in w]
    if h:d[2]=R(16*m*(m-15)-h,m*m)
    count=pos=blocks=0
    total=Sum()
    for dim,rows in alternate(8,m,R(x,100),d,R(price,10000),R(a,1000),R(co,100),R(lo,100)):
        cs=y[pos:pos+len(rows)]
        test_signs(dim,cs)
        for multiplier,row in zip(cs,rows,strict=True):
            for i,z in row.items():total[i]=total.get(i,0)+multiplier*z
        pos+=len(rows);blocks+=dim>0;count+=dim
    assert pos==len(y) and len(total)==len(indices)
    assert not any(total.values())
    return pos,blocks,count,len(total)



from replayrange66 import alternate,validate,R,test_signs,Sum
def source(name):
    with gzip.open(Path(__file__).with_name(name+'.jsonl.gz')) as f:
        return [json.loads(s) for s in f]
def check(records,run=True):
    t=iter(records)
    for m in sorted(limits,reverse=True):
        assert next(t,[])[:6]==[m,0,2300,0,0,0]
        assert next(t,[])[:6]==[m,0,0,0,0,limits[m][0]*100]
        z=2300
        for l in [250,0]:
            v=next(t,[])
            assert len(v)==11 and v[:3]==[m,z,l] and 0<v[3]<1000 and v[4:6]==[200,0]
            z=l
    assert next(t,None) is None
    if not run:return
    import replaysinefull32
    replaysinefull32.phases()
    out=[]
    with extend(active):
        for key,r in zip(planes,source('sectorsfull32'),strict=True):
            assert key==r[:4]
            print('sector',*key,*active.replay(*r))
        for row in records:
            m,z,_,h=row[:4]
            results=read(row)
            stats=[profile(m,z,h),boundary(m,z,h)] if z else [0,0]
            out.append([*results,*stats])
            print('row',*row[:6],*out[-1])
    return [sum(a) for a in zip(*out,strict=True)]
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print('replay',check(source('full32')))
