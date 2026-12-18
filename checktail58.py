"""Supplementary tests for the ten-particle interval."""
from math import comb as C
from fractions import Fraction as R
from itertools import permutations
from pathlib import Path
import sympy as S
import gzip
import json
import replaytail58 as A
import verifytail58 as V


def reject(fn,*args):
    try:fn(*args)
    except AssertionError:return 1
    raise AssertionError('a mutation survived')


def rank_signs(k,side):
    # Eliminate the odd w's, then solve for six even weights from mass and Q.
    def scaled(m):
        n=2*m
        b=2*(k if side==1 else m-5-k)
        rows=[]
        for s in range(0,11,2):
            T=[sum((-1)**i*C(10-s,i)*C(b-s,i)*C(s,h-i) for i in range(h+1))
               for h in range(11)]
            Q=[R(0)]*11
            for i in reversed(range(11)):
                Q[i]=R(T[i])-sum(C(h,i)**2*Q[h]/C(n-b-10+2*h,h-i) for h in range(i+1,11))
            rows.append([1]+[Q[h]*C(n-b-10+11+h,10-h) for h in range(1,10,2)])
        return S.Matrix(rows).det(method='bareiss')
    limit=25 if side==1 else 50
    seq=[scaled(400+i) for i in range(limit+2)]
    v=seq[0]
    assert v
    count=0
    while seq:
        assert seq[0]*v>=0
        count+=bool(seq[0])
        if len(seq)==1:assert not seq[0]
        seq=[y-x for x,y in zip(seq,seq[1:])]
    assert scaled(10**6)*v>0
    print(k,side,count,'nonzero rank differences')

def moves(m,k):
    j=(5,k,m-5-k)
    n=0
    for i,a,_ in permutations(range(3)):
        x,y,z=sorted(q+(a==v)-(i==v) for v,q in enumerate(j))
        inside=(x==4 and y<=9) or (x==5 and y in (5,6,7))
        use=i==0 or (i==1 and (a==2 or k==6)) or (i==2 and a==1 and k==6)
        assert inside==use
        if use:
            f=R(C(k+5,5)*C(m-k,5),C(m,5))
            b=R(C(m-y,x)*C(m-z,x),C(m,x))
            assert b/f==R(j[i]*(m-j[i]+1),(j[a]+1)*(m-j[a]))
            n+=1
    return n

def test(k,raw):
    bad=0
    polys=[V.P(p) for p in raw]
    _,dims=V.system(k)
    # Sign failures independent of the identity test, including PSD with zero diagonal.
    for i in (5,6,5+dims.index(2),len(polys)-1):
        t=polys[:]
        t[i]=-t[i]
        bad+=reject(V.signs,t,dims)
    for strict in [True,False]:
        bad+=reject(V.psd,[[0,1],[1,3]],strict)
        bad+=reject(A.check_block,[3,1,0],2,strict)
    for m in (400,401,700,701,10000,1000000):
        assert moves(m,k)==3
        weights=[int(p(m)) for p in polys]
        # Check dynamic move enumeration against the number of blocks.
        X=list(A.alternate(m,k))
        assert [n for n,_ in X if n]==dims
        A.identity(k,m,weights)
        # Perturb a free equation, a projection, an off diagonal and a cubic move and the spectral row.
        for i in [0,6,6+dims.index(2),len(weights)-2,len(weights)-1]:
            w=weights[:]
            w[i]+=1
            bad+=reject(A.identity,k,m,w)
        bad+=reject(A.identity,k,m,weights+[0])
    return bad



def spectral():
    q=13
    y=R(22,5)
    B=2*q*sum(R(1,j) for j in range(1,q+1))-2*q
    for m in [400,401,500,1000,50000,10**8]:
        c=R(q*(m-12),m)
        p=R(156,m*(m-1))
        assert c+(C(2*m,2)-1)*p==325
        for s in range(2,int(325/y)+1):
            assert (B-R(24,s))*(1/(4*(c-1))+(s-1)/(4*(y-1)))<(s-1)*y
        # Explicit second moments and the two-body spectra for disjoint paired products.
        for parts in [[(q,m)],[(q,m//2)],[(5,m//2),(8,m-m//2)],[(q,q)]]:
            d=[]
            P=0
            for i,(k,l) in enumerate(parts):
                P+=R(2*k*k,l)
                d.extend([(1,R(k*(l-k+1),l)),(C(2*l,2)-1,R(k*(k-1),l*(l-1)))])
                for j,n in parts[:i]:d.append((4*n*l,R(j*k,n*l)))
            d.append((C(2*m,2)-sum(i for i,z in d),0))
            assert sum(i*z for i,z in d)==325
            assert sum(i*max(z-y,0) for i,z in d)<=c-y
            bound=(c-p)**2*(c-4)+100*(P-R(338,m))
            lhs=sum(i*(z-p)**2*(z-4) for i,z in d)
            assert lhs<=bound and (lhs==bound)==(parts==[(q,m)])


def contractions():
    # Compare a direct split at one orbital with both ways of bounding a single
    # normalized two-form eigenvector. Test a complex input without full pairing.
    import numpy as np
    from itertools import combinations
    N=30
    forms={tuple(sorted(set(range(N))-set(J))):((1j)**i)*(1+i%3)+1j
           for i,J in enumerate(combinations(range(8),4))}
    norm=sum(abs(x)**2 for x in forms.values())
    def split(h):
        labels=list(combinations(range(N),h))
        ix={v:i for i,v in enumerate(labels)}
        cols={}
        for J,v in forms.items():
            for I in combinations(J,h):
                K=tuple(t for t in J if t not in I)
                w=v*(-1)**sum(t>z for t in I for z in K)
                cols.setdefault(K,[]).append((ix[I],w))
        out=np.zeros((len(labels),len(labels)),dtype=complex)
        for vec in cols.values():
            i,x=zip(*vec)
            out[np.ix_(i,i)]+=np.outer(x,np.conj(x))
        return out/norm
    r=split(1)
    d,V=np.linalg.eigh(split(2))
    assert abs(d.sum()-325)<1.e-9
    rows,cols=np.triu_indices(N,1)
    total=np.zeros_like(r)
    for i,t in enumerate(d):
        G=np.zeros_like(r)
        G[rows,cols]=V[:,i]
        G-=G.T.copy()
        partial=t*(G@G.conj().T)
        assert np.linalg.eigvalsh(r-partial).min()>-1.e-9
        total+=partial
    assert np.max(abs(total-25*r))<1.e-9
    print(len(d),'one-mode tests; common contraction checked')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    spectral()
    contractions()
    with gzip.open(Path(__file__).with_name('tail58.json.gz'),'rt') as f:y=json.load(f)
    for side in (1,2):rank_signs(8,side)
    bad=test(8,y)
    print('24 explicit spectra; 2 rank polynomials; 18 moves;',bad,'rejections')
