"""Newton moments, translated Taylor bounds and endpoint comparison."""
from functools import cache
from math import comb as C
from collections import defaultdict
from fractions import Fraction as R
from replaypowerkernel32 import positive,DEN
from replayharmonicphase70 import approx
U=[0,15694896546371,0,-6424672004084,0,774778028142,0,-40886043485,0,889894457]

def expression(g=U):
    m=44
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
    for i,x in enumerate(g):
        for j,y in enumerate(g):t[i+j]+=x*y
    f2=combine(t)
    u=energy([0]+g)
    e=energy(g)
    v=norm(marked(g,1),1)
    w=norm(marked(g,2),2)
    out={}
    for p in set(f2)|set(e)|set(u)|set(v)|set(w):
        A=R(e.get(p,0),Z)
        B=(v.get(p,0)-16*C(m-1,15)*A)/C(m-2,15)
        H=(R(w.get(p,0),2)-120*C(m-2,14)*A-15*C(m-3,14)*B)/C(m-4,14)
        J=f2.get(p,0)-A-B-H
        val=R(u.get(p,0)*m*(m-1),16*(m-16)*Z)-R(100,11)*A-R(1100,118)*H-R(1100,1278)*J
        if val:out[p]=val/(Z*DEN**2)
    return out

def phases():
    m=44
    p=expression()
    test={a:v*R(77,100)**(sum(a)-2*len(a)) for a,v in p.items()}
    test[()]+=R(597,2000)-R(3024,10000)
    assert positive(test)==135751
    e=approx(U,R(157,100),R(3191,1000),1)
    assert e<R(138,100000)
    assert 16*28*10**6<44*3191**2
    assert R(3024,10000)*R(14,11)**2<4*R(16*28,44*43)*R(77,100)**2
    def fourth(l):
        N=16
        def moment(i):
            lo=max(0,N-(m-l))
            return R(sum(C(l,j)*C(m-l,N-j)*(m*j-N*l)**i for j in range(lo,min(N,l)+1)),C(m,N))
        return R(l*(m-l)**4+(m-l)*l**4,(m*l*(m-l))**2),moment(4)/moment(2)**2
    x0,y0=fourth(1)
    x1,y1=fourth(m//2)
    slope=(y0-y1)/(x0-x1)
    assert slope<0 and y0+slope*(R(1,m)-x0)<R(43,25)**2
    K=R(2223,10000)
    a=b=R(1)
    P=[]
    for i in range(8):
        a*=R(8-i,36-i)
        b*=R(28-i,16-i)
        assert a<K and a*(1+2*b if i else 1)<=R(5,9)
        P.append(2*b*a*(K+(-a if i==0 else a))/(K*K-a*a))
    r=max(P[0]-(P[0]-q)*R(1100,1218 if i==1 else 2378) for i,q in enumerate(P) if i)
    lam=P[0]-r
    assert lam>0 and r>0
    def value(t):return (t+R(69,50000))**2/R(189,625)
    for i in range(8192):
        l=K+(1-K)*i/8192
        h=l+(1-K)/8192
        cost=r*(1-l*l)+lam*(value(h)+11*h*h/100)
        assert (K-l+R(7,11)**2*(1-K))*cost<2*R(7,11)**2*(1-h)**2
    for i in range(2223):
        l=R(i,10000)
        h=l+R(1,10000)
        y=420+44*(h*h-(1-R(111,100)*h*h-value(K)-min(value(K),R(86,25)*(K-l)))*R(25,29))
        assert y<=min(R(39724,100),R(40453,100)-240*h*h,R(39463,100)+87*l*l)
    print('Newton',len(p),135751,int(10**10*e)+1,8192,2223)

if __name__=='__main__':phases()
