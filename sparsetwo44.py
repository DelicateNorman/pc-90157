from math import comb, factorial, prod
from fractions import Fraction as Q
from collections import defaultdict
from itertools import combinations,permutations
from random import Random
from pathlib import Path
import gzip,json,runpy
folder=Path(__file__).resolve().parent
g=runpy.run_path(str(folder/'params44.py'))
rows=g['triples']
P=g['prefix70']
def C(n,r): return comb(n,r) if 0<=r<=n else 0
def inv(A,B):return (-1)**sum(a>b for a in A for b in B)
def matrix(c,h):
    M=defaultdict(dict)
    for D,t in c.items():
        for I in combinations(D,h):
            I=frozenset(I)
            A=D-I
            M[I][A]=t*inv(I,A)
    return sum(round(abs(sum(a*v.get(i,0).conjugate()for i,a in u.items()))**2)
          for u in M.values()for v in M.values())
def sparse(c):
    # Group four exterior determinants by the ordered asymmetric differences.
    L=defaultdict(list)
    for D,r in c.items():
        for E,s in c.items():
            L[D-E,E-D].append((D&E,r*s.conjugate()))
    p=len(next(iter(c)))
    out=[0]*(p+1)
    for (S,T),vals in L.items():
        for A,u in vals:
            for B,v in vals:
                f=inv(S|T,A^B)*int((u*v.conjugate()).real)
                for r in range(len(A&B)+1):
                    out[len(S)+r]+=f*C(len(A&B),r)
    return out
R=Random(9015770)
for N,p in [(8,5),(10,7),(70,36),(70,40),(70,38),(70,34),(70,32)]:
    U=frozenset(range(N))
    for _ in range(4):
        base=frozenset(R.sample(range(N),p))
        ds=[base]+[frozenset(R.sample(range(N),p)) for _ in range(10)]
        for k in [1,2,min(4,p,N-p)]:
            l,r=R.sample(sorted(base),k),R.sample(sorted(U-base),k)
            A=base-set(l)|set(r)
            ds.extend([A,frozenset(base-{l[0]}|{r[0]}),A-{r[0]}|{l[0]}])
        c={D:complex(R.randrange(-3,4),R.randrange(-3,4))for D in ds}
        a=sparse(c)
        b=sparse({U-D:inv(D,U-D)*v.conjugate() for D,v in c.items()})
        if N<=10:
            assert a==[matrix(c,h)for h in range(p+1)]
        if p<N-p:a,b=b,a
        d=abs(N-2*p)
        assert a==a[::-1] and b==b[::-1]
        assert a==[sum(C(d,h-i)*v for i,v in enumerate(b))for h in range(len(a))]
        assert a[1]!=b[1]+(d-1)*b[0]
        # Formal reciprocal series for negative binomial coefficients.
        assert b==[sum((-1)**(h-i)*C(d+h-i-1,h-i)*a[i] for i in range(h+1))for h in range(len(b))]
    print(N,p,'four Gaussian-integer tests including reverse transforms passed')
def val(j):return Q(prod(factorial(35-u)for u in j),factorial(35)*prod(factorial(u)for u in j))
def dest(j,a,c,q):return tuple(sorted(z+q*((i==c)-(i==a))for i,z in enumerate(j)))
def rank(j):return sum(j[:2]),j[0]
allrows=[(i,n-i,35-n)for n in range(16,23)for i in range(max(5,2*n-35),n//2+1) if n<22 or i<11]
assert allrows==rows
prior=set();ncases=0;perms=0;excluded=0;couplings=0;basic=0;equal=0
cert=g['read_all']()
for idx,j in enumerate(rows):
    f=val(j)
    assert all( val(z)==f for z in permutations(j))
    moves=[]
    for q in range(1,4):
        for a,c in permutations(range(3),2):
            k=dest(j,a,c,q)
            accept=k==j or k in prior or k[0]<=4 or sum(k[:2])<=15
            assert accept==(rank(k)<=rank(j))==((k[2],-k[0])>=(j[2],-j[0]))
            if not accept:
                excluded+=1;continue
            ncases+=1
            perms+=int(k==j)
            assert val(k)/f==Q(C(j[a],q)*C(35-j[a]+q,q),C(j[c]+q,q)*C(35-j[c],q))
            if q<3:moves.append((a,c,q,val(k)/f))
    for i in j[:2]:
        if i<8 or i==8 and idx>=4:
            k=tuple(sorted((i,i,35-2*i)))
            assert k in prior or sum(k[:2])<=15
    prior.add(j)
    for i in range(3):
        a,b=[2*x for t,x in enumerate(j) if i!=t]
        n=a+b
        def cf(t,k,h):return Q(C(t-k,h-k),C(n-2*k,h-k))
        for h in range(5):
            for k in range(h+1):
                assert C(a-k,h-k)*C(n-h-k,b-k)==cf(a,k,h)**2*C(n-2*k,h-k)*C(n-2*k,a-k)
        u=Q(b-3,n-6);tau=u*cf(a,2,4)+(1-u)*cf(b,2,4)
        k1=(u*cf(a,1,4)-(1-u)*cf(b,1,4))/(3*tau)
        v=k1+Q(b-1,n-2)
        assert 0<v<1 and 0<u<1 and tau>0
        assert not (u*cf(a,3,4)-(1-u)*cf(b,3,4))
    for d,raw in enumerate(cert[idx][2]):
        n=35-d
        # Independent parametrization by raising index; no explicit l cutoff.
        sectors=[]
        for i,w0 in enumerate(j):
            for w in range(2*d+1):
                A=2*w0-w
                for z in range(max(0,A-n),A//2+1):
                    L=A-2*z
                    sectors.append((i,w,L,z,n-z-L))
        if d in P[idx]:
            assert len([s for s in sectors if s[2]<2])==3*(2*d+1)
            for i,w,L,z,h in sectors:
                if L>1:continue
                for k,r,p,u,e in sectors:
                    if k!=(i+1)%3:continue
                    for l,s,m,t,f0 in sectors:
                        if l!=(i+2)%3 or s+r+w!=2*d or abs(p-m)!=L:continue
                        assert z+u+t+max(p,m)==n
                        couplings+=1
            continue
        fees=[Q(x,10**9)for x in raw]
        assert len(fees)==10+len(moves)
        for i,w,L,z,h in sectors:
            cost=fees[i]+fees[3]*w
            if not L and w in (0,2*d,2):
                q=Q(C(n,z),C(35,j[i]))
                pay=fees[5+2*i]
                for u in range(3):
                    if w in (0,2*d) or i==u or idx in (12,23,24,28) and j[i]==j[u]:
                        pay+=fees[4+2*u]
                        if idx in (12,23,24,28) and i!=u and w==2 and j[i]==j[u]:equal+=1
                cost+=q*pay
            for (a,c,mul,ratio),fee in zip(moves,fees[10:]):
                if i==a:cost+=fee*C(z,mul)*C(h+mul,mul)/C(n,mul)
                if i==c:cost-=fee*ratio*C(h,mul)*C(z+mul,mul)/C(n,mul)
            assert cost>=z*(h+1)
            basic+=1
print('admitted',ncases,'permutation',perms,'excluded',excluded,'couplings',couplings,'basic',basic,'shared charge slots',equal)
