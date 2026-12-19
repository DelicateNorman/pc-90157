"""Independent Newton recursion and rational substitutions for the two phase tests at 36 pairs."""
from collections import defaultdict
from fractions import Fraction as R
from functools import cache
from math import comb as C
from replaypowerkernel32 import DEN,positive
from math import factorial
U,V,W=[[0,16894055756798,0,-8011315552800,0,1118391755823,0,-68188435561,0,1708842010],[0,7599998701312,0,-731619446821,0,21122937551,0,-288559678,0,2070111],[9999981488726,0,-2887897076349,0,138917190246,0,-2647535515,0,23864404,0]]


def expression(g=U,f=V,h=W):
    m=36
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
        main[p]=(R(u.get(p,0)*63,16*Z)-25*A-H*R(3600,89)-J*R(1200,1187))/D
        T=R(r.get(p,0),Z)
        R1=(k.get(p,0)-16*C(m-1,15)*T)/C(m-2,15)
        tilted[p]=(T+R(q.get(p,0)*63,16*Z)-29*R1-h2.get(p,0)-s2.get(p,0))/D
    raw=lambda p:{t:R(x,Z*DEN) for t,x in combine(p).items()}
    clean=lambda p:{t:x for t,x in p.items() if x}
    return tuple(map(clean,(main,raw(h),raw([0]+f),tilted)))

def approx(poly,t,d,sn):
    # Full degree 30 and 256 translated intervals, exact input data.
    h=d/512
    z=[(-1)**(j//2)*t**j/factorial(j) if j%2==sn else R(0) for j in range(31)]
    for j,x in enumerate(poly):z[j]-=R(x,DEN)
    worst=R(0)
    for b in range(1,512,2):
        a=b*h
        w=sum(abs(sum(z[j]*C(j,k)*a**(j-k) for j in range(k,31)))*h**k for k in range(31))
        worst=max(worst,w)
    return worst+(d*t)**31/factorial(31)


def partition():
    # Clear both square roots by taking account of the sign first.
    k=R(1429,5000)
    v=(k+R(151,100000))**2*5000/1607
    assert 63*R(17936,100000)**2>16*R(35585,100000)**2
    def cell(l,h):
        g=h*h+R(231,500)-k*k
        z=1-R(26,25)*h*h-v-R(217,200)*g
        if z>v or 25*z>86*(k-l):return 1
        if z<=0:return 0
        u=R(96,10000)*(1-l*l-z+29*g*R(18,17))/30
        a=k+R(1,50000)-l*R(4637,5000)
        b=z*R(7117,20000)**2
        assert a>0 and u>0
        return int(b>u+a*a and (b-u-a*a)**2>4*u*a*a)
    def visit(l,h):
        if cell(l,h):return 1
        assert h-l>R(1,10**8)
        mid=(l+h)/2
        return visit(l,mid)+visit(mid,h)
    return visit(R(0),k)

def six():
    limit=R(16)
    def count(a,b,y,z):
        if a+y>1:return 0
        p=min((1-y)**2,(1-a)**2*(1+a*a))
        q=min(1-y,(1-a)**2,1-p)
        value=16*b*b+15*p+38*(q/3+z*z/7)
        if value<limit:return 1
        assert b-a>R(1,10**7)
        return sum(count(i,j,k,l) for i,j in ((a,(a+b)/2),((a+b)/2,b))
                   for k,l in ((y,(y+z)/2),((y+z)/2,z)))
    assert 15+R(380,21)*R(2,5)<16*R(8,5)
    return count(R(0),R(3,5),R(0),R(1))


def sign(p,y):
    z=p.copy()
    z[()]+=R(597,2000)-y
    assert positive(z)==135751


def powers():
    assert 32000*100<299**2*36
    d=R(299,100)
    errors=[approx(U,R(169,100),d,1),approx(V,R(19,25),R(3),1),approx(W,R(19,25),R(3),0)]
    print('errors',*[int(x*10**10)+1 for x in errors])
    assert errors[0]<R(151,100000) and max(errors[1:])<R(1,100000)
    p=expression()
    for f,q in zip(p,(R(1607,5000),R(4637,5000),R(1121,6250),-R(6,625)),strict=True):sign(f,q)
    print('Newton',*map(len,p))
    print('amplitude and outer cells',partition(),six())

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    powers()
