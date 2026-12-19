"""Independent Newton recursion and rational substitutions for five slices."""
from collections import defaultdict
from fractions import Fraction as R
from functools import cache
from math import comb as C
from replaypowerkernel32 import COEF,DEN,positive,approximate


def expression(g,m):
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

    t=[0]*(len(g)*2-1)
    for i,u in enumerate(g):
        for j,v in enumerate(g):t[i+j]+=u*v
    f2=combine(t)
    u=energy([0]+g)
    e=energy(g)
    v=norm(marked(g,1),1)
    w=norm(marked(g,2),2)
    out={}
    # Work with sums (not probabilities) on the slice. The incidence
    # singular values squared are C(16-j,k-j) C(m-k-j,16-k).
    for p in set(f2)|set(e)|set(u)|set(v)|set(w):
        A=R(e.get(p,0),Z)
        B=(v.get(p,0)-16*C(m-1,15)*A)/C(m-2,15)
        H=(R(w.get(p,0),2)-120*C(m-2,14)*A-15*C(m-3,14)*B)/C(m-4,14)
        J=f2.get(p,0)-A-B-H
        val=R(u.get(p,0)*m*(m-1),16*(m-16)*Z)-10*A-H*R(5*m,m-12)-J*R(5*m,7*m-36)
        if val:out[p]=val/(Z*DEN**2)
    return out


def verify():
    approximate(COEF)
    for m in range(45,40,-1):
        assert 16*(m-16)*16<169*m
        poly=expression(COEF,m)
        # Earlier positive() subtracts 597/2000. Subtract another 15/2000.
        poly[()]-=R(15,2000)
        nodes=positive(poly)
        assert nodes==135751
        print('Newton',m,len(poly),nodes)
    assert (R(613,2500)**2)*2<R(153,500)*(1-R(11,10)*R(49,200)**2-R(27,50))
