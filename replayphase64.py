"""Independent Newton recursion and rational substitutions for the phase tests at 32 pairs."""
from collections import defaultdict
from fractions import Fraction as R
from functools import cache
from math import comb as C
from replaypowerkernel32 import DEN,positive
from replayharmonicphase70 import V,W,approx
U=[0,16796630610826,0,-7881617646554,0,1093800242997,0,-67173313897,0,1737247901]


def expression(g=U,f=V,h=W):
    m=32
    Z=C(m,16)
    def add(out,key,x,*powers):
        if 1 in powers:return
        key=tuple(sorted(key+tuple(p for p in powers if p>2)))
        out[key]+=x*m**powers.count(0)


    @cache
    def subset(size,k):
        # kth derivative of the elementary symmetric polynomial in exp(d_i t)
        if k==0:return {():C(m,size)}
        if not size:return {}
        out=defaultdict(int)
        for r in range(1,size+1):
            for j in range(k+1):
                if j==1:continue
                a=(-1)**(r-1)*C(k,j)*r**j
                for key,v in subset(size-r,k-j).items():add(out,key,v*a,j)
        for p,v in out.items():
            assert v%size==0
            out[p]=v//size
        return out


    def combine(poly):
        out=defaultdict(int)
        for j,c in enumerate(poly):
            if c:
                for key,v in subset(16,j).items():out[key]+=v*c
        return out


    def marked(g,k):
        output=defaultdict(int)
        for j,x in enumerate(g):
            if not x:continue
            for a in range(1,17):
                for b in range(1,17-a) if k==2 else (0,):
                    sign=(-1)**(a+b-k)
                    for i in range(j+1):
                        base=sign*x*C(j,i)*a**i
                        for l in range(j-i+1) if k==2 else (0,):
                            val=base*C(j-i,l)*b**l
                            for key,u in subset(16-a-b,j-i-l).items():
                                output[key,i,l]+=val*u
        return {abc:x for abc,x in output.items() if x}


    def norm(h,k):
        out=defaultdict(int)
        for (p,i,j),v in h.items():
            for (q,r,s),u in h.items():
                if k==0:add(out,p+q,v*u)
                if k==1:add(out,p+q,v*u,i+r)
                if k==2:
                    add(out,p+q,v*u,i+r,j+s)
                    add(out,p+q,-v*u,i+r+j+s)
        return out


    def energy(poly):
        return norm({(p,0,0):v for p,v in combine(poly).items() if v},0)


    def squares(poly):
        t=[0]*(2*len(poly)-1)
        for i,v in enumerate(poly):
            for j,u in enumerate(poly):t[i+j]+=u*v
        return combine(t)
    f2=squares(g)
    h2=squares(h)
    s2=squares(f)
    u=energy([0]+g)
    e=energy(g)
    v=norm(marked(g,1),1)
    w=norm(marked(g,2),2)
    q=energy([0]+f)
    r=energy(h)
    k=norm(marked(h,1),1)
    D=Z*DEN**2
    main={}
    tilted={}
    for p in set().union(f2,h2,s2,u,e,v,w,q,r,k):
        A=R(e.get(p,0),Z)
        B=(v.get(p,0)-16*C(m-1,15)*A)/C(m-2,15)
        H=(R(w.get(p,0),2)-120*C(m-2,14)*A-15*C(m-3,14)*B)/C(m-4,14)
        J=f2.get(p,0)-A-B-H
        assert A==H==0
        main[p]=(R(u.get(p,0)*31,8*Z)-J*R(15,14))/D
        T=R(r.get(p,0),Z)
        R1=(k.get(p,0)-16*C(m-1,15)*T)/C(m-2,15)
        assert R1==0
        tilted[p]=(T+R(q.get(p,0)*31,8*Z)-h2.get(p,0)-s2.get(p,0))/D
    raw=lambda p:{t:R(x,Z*DEN) for t,x in combine(p).items()}
    clean=lambda p:{t:x for t,x in p.items() if x}
    return tuple(map(clean,(main,raw(h),raw([0]+f),tilted)))


def check_cells():
    counts=[0,0,0]
    for i in range(3340):
        l=R(i,10000)
        h=R(i+1,10000)
        g=max(h*h+R(658,3200),3*h*h+R(433,3200))
        u=1-h*h-R(3542,10000)-g*R(16,15)
        if u>R(3542,10000):counts[0]+=1
        elif u>R(86,25)*(R(334,1000)-l):counts[1]+=1
        else:
            assert u>0
            r=R(33402,100000)-l*R(92626,100000)
            s=u*R(35829,100000)**2
            t=g*R(16,15)*R(101,10000)
            assert r>0 and s>t+r*r and (s-t-r*r)**2>4*t*r*r
            counts[2]+=1
    print('uniform cells',counts)

def phases():
    eps=approx(U,R(42,25),R(283,100),1)
    assert eps<R(82,100000)
    assert approx(V,R(19,25),R(3),1)<R(1,100000)
    assert approx(W,R(19,25),R(3),0)<R(1,100000)
    assert R(33482,100000)**2<R(3542*3167,10**8)
    assert R(31,32)*R(334,1000)**2<R(3542,10000)*R(14,25)**2
    print('Taylor',int(eps*10**10)+1)
    a,b,c,d=expression()
    for key in a:
        for j in key:a[key]*=R(14,25)**(j-2)
    bound=R(182015,10**6)
    assert bound**2>R(8,31)*R(35829,10**5)**2
    for p,z in zip((a,b,c,d),(R(3167,10000),R(92626,10**5),bound,-R(101,10000))):
        p[()]+=R(597,2000)-z
        print('Newton',len(p),positive(p))
    check_cells()

if __name__=='__main__':phases()
