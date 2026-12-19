"""Independent Newton recursion and rational substitutions for 60 and 62 orbitals."""
from collections import defaultdict
from fractions import Fraction as R
from functools import cache
from math import comb as C
from replaypowerkernel32 import DEN,positive
from math import factorial
COEF=[0,15798433670396,0,-6563765046437,0,810033157198,0,-44870628823,0,1078073999]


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
        c={30:1080,31:1073}[m]
        val=R(u.get(p,0)*m*(m-1),16*(m-16)*Z)-10*A-H*R(1000*m,c*(m-2)-1000*m)-J*R(1000*m,c*(2*m-6)-1000*m)
        if val:out[p]=val/(Z*DEN**2)
    return out


def approximate(g):
    tau=R(79,50)
    d=R(279,100)
    assert d*d>R(16*15,31)
    z=[R(0)]*26
    for i in range(1,26,2):z[i]=(-1)**((i-1)//2)*tau**i/factorial(i)
    for i,x in enumerate(g):z[i]-=R(x,DEN)
    error=(d*tau)**27/factorial(27)
    h=d/256
    for j in range(128):
        a=(2*j+1)*h
        s=sum(abs(sum(z[k]*C(k,i)*a**(k-i) for k in range(i,26)))*h**i for i in range(26))
        assert s+error<R(1,2500)


def powers():
    approximate(COEF)
    for m,a,k,c,loss in ((31,3127,349,1073,213),(30,3150,365,1080,155)):
        assert 16*(m-16)*100**2<279**2*m
        p=expression(COEF,m)
        p[()]-=R(a-2985,10000)
        assert positive(p)==135751
        K=R(k,1000)
        V=(K+R(1,2500))**2*10000/a
        x=25*V/86
        assert 0<x<K
        for t in (R(0),x,K):
            assert 1-R(11,10)*(K-t)**2-V-min(V,R(86,25)*t)>R(c,1000)*(R(loss,1000)+(K-t)**2-K*K)
        print('Newton',m,len(p),135751)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    powers()
