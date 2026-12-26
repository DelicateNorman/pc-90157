"""Exact determinant and counting controls for paired strings and their neighboring degrees."""
from fractions import Fraction as F
from math import comb as C,prod
from itertools import product
from functools import cache
from checkprimitive80 import prodw,low,power,mass,add

def det(u,w):
    return {sum(1<<(2*t+w) for t in u):1}

def test(n,l,p,q):
    m=max(p,q)
    # Two small disjoint primitives and the partners of their union.
    if p>=q:
        y=[det(range(l),0),det(range(m),1),det(range(l,m),0)]
    else:
        y=[det(range(l),0),det(range(l,m),0),det(range(m),1)]
    assert all(not low(a,[1]*n)for a in y)
    assert [next(iter(a)).bit_count() for a in y]==[l,p,q]
    count=bad=0
    for r in range(n-m+1):
        for s in range(n-m-r+1):
            u=n-m-r-s
            z=[prodw(a,power(n,i))for a,i in zip(y,[r,s,u])]
            assert [mass(a)for a in z]==[C(n-l,r),C(n-p,s),C(n-q,u)]
            val=prodw(z[0],prodw(z[1],z[2])).get((1<<(2*n))-1,0)
            assert abs(val)==C(n-m,r)*C(n-m-r,s)
            bad+=abs(val)!=C(n-m+1,r)*C(n-m+1-r,s)
            count+=1
    return count,bad

@cache
def assignments(r,s,t):
    if min(r,s,t)<0:return 0
    if r+s+t==0:return 1
    return assignments(r-1,s,t)+assignments(r,s-1,t)+assignments(r,s,t-1)

def allcounts():
    for d in (1,2,3,4):
        n=28-d
        N=exception=0
        J=[8,9,11]
        for i in range(3):
            s,t=(i+1)%3,(i+2)%3
            for w in range(2*d+1):
                ell=w%2
                r=J[i]-(w+ell)//2
                for u in range(2*d+1-w):
                    v=2*d-w-u
                    for p in range(u%2,2*J[s]-u+1,2):
                        for q in range(v%2,2*J[t]-v+1,2):
                            if abs(p-q)!=ell:continue
                            h=max(p,q)
                            x=J[s]-(u+p)//2
                            y=J[t]-(v+q)//2
                            assert r+x+y+h==n
                            assert assignments(r,x,y)==C(n-h,y)*C(n-h-y,x)
                            N+=1
                            if ell and h==2 and (u if p==h else v) in (0,2*d):exception+=1
        print('outside pairs, couplings, exceptional',d,N,exception)
        assert N==[0,209,523,947,1455][d]

def mixed():
    # Dense integer primitive tensors correlated with the outside space.
    from random import Random
    rng=Random(2834)
    stats=[0,0,0]
    for n,d in [(3,1),(4,2),(3,3),(4,4)]:
        for L in (1,2,3):
            for b in range(2*d+1):
                if b%2==0:continue
                for c in range(2*d+1-b):
                    a=2*d-b-c
                    if (L+c)%2:continue
                    for r in range(n-L+1):
                        z=n-L-r
                        vec=[]
                        for order,out,t in [(1,b,r),(L,c,z),(L-1,a,0)]:
                            A={}
                            for _ in range(18):
                                ind=rng.sample(range(n),order)
                                mask=sum(1<<(2*i+rng.randrange(2)) for i in ind)
                                mask+=sum(1<<(2*n+i)for i in rng.sample(range(2*d),out))
                                A=add(A,{mask:1},rng.choice([1,-1,1j,-1j]))
                            assert not low(A,[1]*n)
                            vec.append(prodw(A,power(n,t)))
                        v=prodw(vec[0],prodw(vec[1],vec[2])).get((1<<(2*(n+d)))-1,0)
                        g=1 if L==2 and c in (0,2*d) else L
                        den=C(n-1,r)*C(n-L,z)
                        if min(a,b,c)>1:
                            assert sorted([a,b,c])==[2,3,3]
                            g*=F(4,3)
                        assert int(v.real**2+v.imag**2)*den<=g*C(n-L,r)**2*prod(int(mass(e))for e in vec)
                        stats[0]+=1;stats[1]+=bool(v);stats[2]+=bool(v and g!=L)
    assert min(stats)>0
    print('mixed tensors, nonzero, nonzero exceptional',*stats)
def combine():
    from random import Random
    rng=Random(28)
    P=F(37,100)
    def cn():
        return complex(rng.randrange(-3,4),rng.randrange(-3,4))
    def mag(z):return int(z.real)**2+int(z.imag)**2
    def norm(v):return sum(mag(z) for z in v)
    def apply(a,X):return [sum(t*x for t,x in zip(a,b))for b in zip(*X)]
    bad=checks=0
    j=(8,9,11)
    for _ in range(128):
        a=[cn() for _ in j]
        if _<8:a=[z*(_>>i&1)for i,z in enumerate(a)]
        X=[[cn()for _ in range(15)]for i in range(3)]
        actual=error=0
        for i in range(3):
            s,t=(i+1)%3,(i+2)%3
            p,q=26-j[t],26-j[s]
            v=[p*a[s]*x+q*a[t]*y for x,y in zip(X[t],X[s])]
            actual+=F(norm(v),p*q)
            error+=F(p,q)*mag(a[s])*norm(X[t])+F(q,p)*mag(a[t])*norm(X[s])
        error-=sum(mag(u)*norm(v)for u,v in zip(a,X))
        assert actual-error==norm(apply([z.conjugate()for z in a],X))
        bad+=actual-error!=norm(apply(a,X))
        checks+=1
    assert bad>100
    print('disk cross terms, conjugation errors detected',checks,bad)
    tests=0
    for k in range(1001):
        x=P*k/1000
        for p in (P/3,F(3,20),F(17,100),P/2):
            cost=p*(P-p)**2/P+(P-p)*(P-3*p)/P*(x-p)
            assert cost-x*(P-x)**2/P==(x-p)**2*(2*P-2*p-x)/P>=0
            tests+=1
    # Failure of a tangent beyond the stated range at the right endpoint.
    p=3*P/4
    assert p*(P-p)**2+(P-p)*(P-3*p)*(P-p)<0
    print('tangent tests, outside-range failures',tests,1)
    # Test both sharp eight-orbital constants with paired determinants.
    w=power(4,1)
    v=power(4,2)
    assert 2*mass(prodw(w,v))==3*mass(w)*mass(v)
    a=prodw(power(3,1),{1<<6:1})
    assert 3*mass(prodw(power(3,1),a))==4*mass(a)*mass(power(3,1))
    print('outside saturation tests',2)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    cases=[test(n,abs(p-q),p,q)for n in range(2,8)for p,q in product(range(n+1),repeat=2) if abs(p-q)<=1]
    print('string tests, shifted counts rejected',*(sum(y) for y in zip(*cases)))
    allcounts()
    mixed()
    combine()
