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
    for n in range(1,43):
        row=[a+b for a,b in zip(row+[0],[0]+row)]
        if n==16:choose=row[8]
        if n==32:assert row[16]==601080390
    assert Q(choose**2*row[16],row[8]**2)==Q(399436488,201761)
    print('paired count',row[16],row[8],choose)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    bracket_signs();checks();tangent();nuclear();trial()
