"""Independent exterior-algebra controls. Sparse increasing determinants."""
from itertools import combinations
from fractions import Fraction as Q
from math import comb as C, prod

def prodw(a,b):
    z={}
    for x,r in a.items():
        for y,s in b.items():
            if x&y:continue
            sgn=(-1)**sum((x>>(i+1)).bit_count() for i in range(y.bit_length()) if y>>i&1)
            z[x+y]=z.get(x+y,0)+sgn*r*s
    return {x:y for x,y in z.items() if y}
def add(a,b,scale=1):
    return {x:a.get(x,0)+scale*b.get(x,0) for x in set(a)|set(b)
            if a.get(x,0)+scale*b.get(x,0)}
def low(f,d):
    a={}
    for x,v in f.items():
        for i,r in enumerate(d):
            b=3<<(2*i)
            if b&x==b:a[x-b]=a.get(x-b,0)+r*v
    return {i:j for i,j in a.items() if j}
def power(m,p):
    return {sum(3<<(2*i) for i in J):1 for J in combinations(range(m),p)}
def mass(a):
    return sum(x.real**2+x.imag**2 for x in a.values())
def diag(f,d):
    return {x:y for x,t in f.items() if (y:=t*sum(r*(x>>(2*i)&3).bit_count() for i,r in enumerate(d)))}
def checks():
    count=lifts=bad=0
    for m in range(4,10):
        e=[1]*m
        d=[2*i-m+1 for i in range(m)]
        psi={3<<(2*i):v for i,v in enumerate(d) if v}
        for j in range(1,m//2+1):
            a={sum(1<<(2*i) for i in range(2*j)):1}
            b={0:1}
            for i in range(j):b=prodw(b,{3<<(4*i):1,12<<(4*i):-1})
            for x in (a,b,add(a,b,2j)):
                assert not low(x,e)
                H=prodw(psi,x)
                L=low(H,e);K=low(L,e)
                assert not add(L,diag(x,d))
                assert not add(K,low(x,d),2)
                assert not low(K,e)
                if K:assert add(K,low(x,d));bad+=1
                count+=1
                for t in range(m-2*j+1):
                    J=prodw(x,power(m,t))
                    assert mass(J)==C(m-2*j,t)*mass(x)
                    if t:assert not add(low(J,e),prodw(x,power(m,t-1)),-(m-2*j+1-t))
                    lifts+=1
    print("lowering, lifts, wrong coefficient rejected",count,lifts,bad)
def tangent():
    count=0
    for m in (6,7,8,9):
        for a in range(1,m//2+1):
            d=[2*i-m+1 for i in range(m)]
            w={3<<(2*i):v for i,v in enumerate(d) if v}
            T=prodw(w,power(m,a-1))
            P=power(m,a)
            assert mass(T)==C(m-2,a-1)*sum(i*i for i in d)
            u=prodw(T,T)
            assert sum(u.values())==-C(m-2,2*a-2)*C(2*a-2,a-1)*sum(i*i for i in d)
            for S in combinations(range(m),2*a):
                k=sum(3<<(2*i) for i in S)
                assert -u.get(k,0)==C(2*a-2,a-1)*(sum(d[i]**2 for i in S)-sum(d[i] for i in S)**2)
                count+=1
    print("tangent squares",count)
def nuclear():
    from itertools import combinations_with_replacement
    count=0
    for b in range(3,7):
        for d in combinations_with_replacement(range(5),b):
            x={3<<(2*i):v for i,v in enumerate(d) if v}
            y=sum(a*a for a in d);c=sum(a**4 for a in d)
            assert mass(prodw(x,x))==2*(y*y-c)
            assert c*sum(d)**2>=y**3
            if y:
                for s in (Q(0),Q(1,7),Q(1),Q(y,sum(d)**2)):
                    assert y-Q(c,y)<=(1-2*s)*y+s*s*sum(d)**2
            count+=1
    print('canonical two-form squares',count)

def bracket_signs():
    hits=0
    def partner(x):
        z=0;s=1
        # Ascending pair positions. A whole pair is fixed with sign +.
        for i in range(0,x.bit_length(),2):
            p=(x>>i)&3
            z|=(0,2,1,3)[p]<<i
            s*=(1,1,-1,1)[p]
        return z,s
    for m in range(2,9):
        top=(1<<(2*m))-1
        for j in range(1,m//2+1):
            for r in range(j+1):
                for shift in (0,1):
                    x=sum(1<<(2*i+(i+shift)%2) for i in range(2*r))
                    a={x:1}
                    for i in range(r,j):
                        a=prodw(a,{3<<(4*i):1,12<<(4*i):-1})
                    assert not low(a,[1]*m)
                    b={partner(k)[0]:partner(k)[1]*v for k,v in a.items()}
                    for u,v in [(a,b),(add(a,b,2j),add(b,a,3j))]:
                        bracket=prodw(prodw(u,v),power(m,m-2*j)).get(top,0)
                        expected=sum(c*partner(i)[1]*v.get(partner(i)[0],0) for i,c in u.items())
                        assert expected and bracket==(-1)**j*expected
                        hits+=1
    print('primitive bracket signs',hits)

def trial():
    row=[1];choose=None
    for n in range(1,41):
        row=[a+b for a,b in zip(row+[0],[0]+row)]
        if n==16:choose=row[8]
        if n==32:assert row[16]==601080390
    assert Q(choose**2*row[16],row[8]**2)==Q(21036600,11951)
    print('paired count',row[16],row[8],choose)
def cross():
    def inner(f,h):return sum(a.conjugate()*h.get(k,0) for k,a in f.items())
    def imag(f):return {k:1j*a for k,a in f.items()}
    count=detected=0
    for m in range(6,11):
        d=[i*i*m-sum(j*j for j in range(m))for i in range(m)]
        assert sum(d)==0
        e={3<<(2*i):v for i,v in enumerate(d)}
        paired=prodw({3:1,12:-1},{48:1,192:-1})
        singles={sum(1<<(2*i) for i in range(4)):1+2j,
                 sum(2<<(2*i)for i in range(4)):1-2j}
        mixed=prodw({5:1-3j,10:1+3j},{48:1,192:-1})
        inputs=[paired,singles,mixed,add(paired,mixed,2),add(singles,mixed,-1)]
        assert all(not low(p,[1]*m) for p in inputs)
        for t in range(2,(m-2)//2+1):
            T=imag(prodw(e,power(m,t-1)))
            def row(f,h):
                r=prodw(T,prodw(f,power(m,t-2)))
                o=prodw(h,power(m,2*t-2))
                a=inner(r,imag(o));b=inner(imag(r),o)
                rhs=-C(2*t-3,t-1)*(2*t-2)*C(m-4,2*t-2)*inner(diag(f,d),h)
                assert a.imag==0 and b.imag==0
                assert a*(m-4)==rhs and b*(m-4)==-rhs
                return a,b
            for f,h in product(inputs,repeat=2):
                u,v=row(f,h);p,q=row(h,f)
                assert u+q==v+p==0
                if u:
                    assert 5*u+3*q==2*u and 5*u-3*q!=2*u
                    detected+=1
                count+=1
    assert detected
    print("second level signs, nonzero wrong-sign detections",count,detected)
from itertools import product
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    bracket_signs();checks();tangent();nuclear();trial();cross()
