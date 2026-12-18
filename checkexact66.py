"""Complex exterior algebra, spectral extremes and rejection tests."""
from math import comb as C
from itertools import combinations
from fractions import Fraction as F
from pathlib import Path
import json
import gzip
import verifyexact66 as V
import replayexact66 as A
from checkmiddle66 import paired, reject

def words():
    # Integer real and imaginary parts. Each test mode has squared norm four.
    def ip(a,b):return sum(x.conjugate()*b.get(k,0) for k,x in a.items())
    def norm(a):return ip(a,a).real
    def term(out,k,x):out[k]=out.get(k,0)+x
    def sign(i,j):return (-1)**sum(a>b for a in i for b in j)
    def drop(v,A):
        out={}
        for k,x in A.items():
            for p,y in v.items():
                if p<=k:term(out,k-p,sign(p,k-p)*y.conjugate()*x)
        return out
    def one_body(v):
        for p,z in v.items():
            a,b=sorted(p)
            yield a,b,z
            yield b,a,-z
    modes=[{frozenset(p):1j**k for k,p in enumerate(lst)}
           for lst in [[(0,1),(2,3),(4,5),(6,7)],[(0,2),(0,3),(1,4),(5,7)]]]
    columns=[]
    for v in modes:
        for i in range(8):
            col={frozenset([j]):x for j,k,x in one_body(v) if k==i}
            if col:columns.append(col)
    def step(forms):
        return [r for v in modes for z in forms if (r:=drop(v,z))]
    def mass(forms):
        a=sum(norm(z) for z in forms)
        assert 0<=a<2**52 and a==int(a)
        return int(a)
    for n in (8,9,23,24):
        X={frozenset(range(n+3))-frozenset(j):((1j)**i)*(1+i%5)
           for i,j in enumerate(combinations(range(8),3))}
        X[frozenset(range(n))]=3+2j
        original=[X]
        single=[drop(v,X) for v in columns]
        E=[]
        T=[]
        for t in range(6):
            T.append(F(mass(original),4**t))
            e0=mass([drop(v,w) for v in columns for w in original])
            assert e0==mass(single)
            E.append(F(e0,4**(t+1)))
            original,single=step(original),step(single)
        assert T[4] and not T[5]
        for t in range(1,5):
            assert T[t]**2<=T[t-1]*(T[t]+T[t+1]+E[t]/t)
            assert E[t]<=2*(n-2*t)*T[t]
    print('word inequalities and reordered one-body contractions at 8, 9, 23 and 24 particles')


def examples(m):
    def base(n,q):return F(q*(n-q+1),n)
    def low(n,q):return F(q*(q-1),n*(n-1))
    x=F(33,10)
    c=base(m,12)
    p=low(m,12)
    for blocks in ([(12,m)],[(12,m//2)],[(5,m//3),(7,m-m//3)],[(4,m//4)]*3,[(12,12)]):
        # Exterior product of disjoint pairing powers, possibly with unused orbitals.
        spectrum=[]
        purity=0
        for i,(q,n) in enumerate(blocks):
            purity+=F(2*q*q,n)
            spectrum.extend([(1,base(n,q)),(C(2*n,2)-1,low(n,q))])
            for r,k in blocks[:i]:
                spectrum.append((4*n*k,F(q*r,n*k)))
        spectrum.append((C(2*m,2)-sum(j for j,d in spectrum),0))
        assert all(j>=0 and 0<=d<=c for j,d in spectrum)
        assert sum(j*d for j,d in spectrum)==276
        cost=sum(j*(d-p)**2*(d-x) for j,d in spectrum)
        bound=(c-p)**2*(c-x)+320*(purity-F(288,m))
        assert cost<=bound and (cost==bound)==(blocks==[(12,m)])


def checks(y):
    raw,sizes=V.V.system(V.K(33,10))
    raw[-1]=raw[-1]+(V.V.Row({(0,0,1):V.K(1)})-V.V.one*V.K(72,V.m))*1280
    bad=0
    for n in [30000,30001,90000,10**6,10**12]:
        paired(n,raw)
        examples(n)
        A.node(n,y)
    for i in range(116):
        alt=y[:]
        alt[i]=y[i][:] or [0]
        alt[i][0]+=1
        bad+=reject(A.node,30001,alt)
    for i in [3,4,10,23,24,27,33,115]:
        z=[V.P(p) for p in y]
        z[i]=-z[i]
        bad+=reject(V.signs,z,sizes)
        trial=y[:]
        trial[i]=[-t for t in trial[i]]
        bad+=reject(A.coefficients,trial)
    print('5 paired tests; 25 explicit spectra;',bad,'rejections')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    words()
    with gzip.open(Path(__file__).with_name('exact66.json.gz'),'rt') as f:y=json.load(f)
    checks(y)
