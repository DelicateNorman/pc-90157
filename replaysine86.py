"""Newton moments, translated Taylor bounds and endpoint comparison."""
from functools import cache
from math import comb as C
from collections import defaultdict
from fractions import Fraction as R
from replaypowerkernel32 import positive,DEN
from replayharmonicphase70 import approx
U=[0,15794875986267,0,-6548266738761,0,799796374416,0,-42749268408,0,942513436]

def expression(g=U):
    m=43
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
        val=R(u.get(p,0)*m*(m-1),16*(m-16)*Z)-R(100,11)*A-R(860,83)*H-R(43,49)*J
        if val:out[p]=val/(Z*DEN**2)
    return out

def phases():
    m=43
    p=expression()
    test={a:v*R(73,100)**(sum(a)-2*len(a)) for a,v in p.items()}
    test[()]+=R(597,2000)-R(30698,100000)
    assert positive(test)==135751
    e=approx(U,R(158,100),R(3170,1000),1)
    assert e<R(1368,1000000)
    assert 16*27*10**6<43*3170**2
    assert R(3060,10000)*R(54,43)**2<4*R(16*27,43*42)*R(73,100)**2

    print('Newton',len(p),135751,int(10**10*e)+1)
    initial()
    middle()
    gain()

def initial():
    k=R(1143,5000)
    short=R(27,43)
    for case,D in [(0,k),(1,R(1,2)),(2,R(1,2))]:
        k=R(451,2000) if case==2 else R(1143,5000)
        p=h=R(1);B=[]
        for i in range(8):
            p*=R(8-i,35-i)
            h*=R(27-i,16-i)
            assert D>p
            B.append(p*h*(D+(-p if i==0 else p))/(D**2-p**2))
        a=max(B[0]-(B[0]-v)*R(860,943 if i==1 else 1840) for i,v in enumerate(B) if i)
        assert B[0]>a>0
        lo,hi=(-k,k) if case else (k,R(1))
        for x in [short] if not case else [short,(R(119,250) if case==2 else R(12,25))]:
            worst=R(-1)
            for j in range(4096):
                l=lo+(hi-lo)*j/4096
                r=lo+(hi-lo)*(j+1)/4096
                if case:
                    # 2x+c y>0 at c=M/(x(1-y)) for either sign of y.
                    assert 2*x*x>k*B[0]
                radius=max(l*l,r*r)
                small=0 if l<=0<=r else min(l*l,r*r)
                test=((k if case else r)+R(69,50000))**2/R(153,500)
                M=a*(1-small)+(B[0]-a)*(test+R(11,100)*radius)
                if case:assert M<B[0]
                q=D+(1-D)*x*x-l
                if q<0:continue
                worst=max(worst,q*M-x*x*(1-r)**2)
            print('endpoint',case,x,float(worst))
            assert worst<0


def middle():
    lo=R(451,2000)
    hi=R(1143,5000)
    k0=R(109,500)
    p=h=R(1)
    prices=[]
    for i in range(8):
        p*=R(8-i,35-i)
        h*=R(27-i,16-i)
        prices.append(p*h/(k0+(p if not i else -p)))
    w=min((prices[0]-v)*R(860,943 if i==1 else 1840) for i,v in enumerate(prices) if i)
    assert w>0 and R(64,16*15)/R(8*35,43*42)==R(43,25)
    for j in range(128):
        l=lo+(hi-lo)*j/128
        r=lo+(hi-lo)*(j+1)/128
        upper=(prices[0]-w)*(1-l*l)+w*((r+R(69,50000))**2/R(153,500)+R(11,100)*r*r)
        for x in (0,R(144,625)):
            v=(1+R(43,25)*r)*(R(1,2)-x/(1+r))
            assert (k0+(1-k0)*x-l+(R(8,35)-k0)*v)*upper<x*(1-r)**2
    print('reflection',128)

def gain():
    m=43
    def fourth(l):
        N=16
        def moment(i):
            lo=max(0,N-(m-l))
            return R(sum(C(l,j)*C(m-l,N-j)*(m*j-N*l)**i for j in range(lo,min(N,l)+1)),C(m,N))
        return R(l*(m-l)**4+(m-l)*l**4,(m*l*(m-l))**2),moment(4)/moment(2)**2
    x0,y0=fourth(1)
    x1,y1=fourth(m//2)
    slope=(y0-y1)/(x0-x1)
    assert slope<0 and y0+slope*(R(1,m)-x0)<R(2941,1000)

    from math import isqrt
    def up(x):
        return R(isqrt(int(2**110*x))+1,2**55)
    k=R(2255,10000)
    v=R(226868,10**6)**2/R(15349,50000)
    t=R(26,100);g=R(2941,1000)
    b=t*(1-g*t*t/6)
    q=t**4*g/4-(t**2/2-t**4*g/24)**2
    # Bound the admissible imaginary component by the larger quadratic root.
    for i in range(4096):
        l,r=k*i/4096,k*(i+1)/4096
        H=k-l*(1-t*t/2)
        u=(b*H+up(q*((b*b+q)*(1-l*l)-H*H)))/(b*b+q)
        U=405+43*(r*r-(1-R(111,100)*r*r-v-min(v,u*u))*R(20,23))
        assert U<R(19131,50)
    print('gain replay',4096)

if __name__=='__main__':phases()
