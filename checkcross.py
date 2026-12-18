"""Direct controls on rectangular maps, paired powers and altered certificates."""
from itertools import combinations, permutations
from math import comb, factorial, prod
from fractions import Fraction as Q
from random import Random
from pathlib import Path
from functools import cache
import json
from integer import norm, inner, plus, scale
from split import matrix, mm, star, lin, split_sign
from verifycross import verify, evaluate, cases, setup, trial, parse


def lower(A):
    out={}
    for (i,j),v in A.items():
        for x in set(i)&set(j):
            r,t=i.index(x),j.index(x)
            plus(out,(i[:r]+i[r+1:],j[:t]+j[t+1:]),scale(v,(-1)**(r+t)))
    return out


def raise_map(A,N):
    out={}
    for (i,j),v in A.items():
        for x in range(N):
            if x in i or x in j:continue
            r=sum(t<x for t in i);s=sum(t<x for t in j)
            plus(out,(i[:r]+(x,)+i[r:],j[:s]+(x,)+j[s:]),scale(v,(-1)**(r+s)))
    return out


def direct(N,a,b,first):
    rng=Random(N+7*a)
    def sample(p):
        # Intersecting supports, independent non-real coefficients.
        X={(1<<p)-1:(3,-4)}
        for _ in range(7):
            mask=sum(1<<k for k in rng.sample(range(min(N,p+4)),p))
            X[mask]=(rng.randrange(-4,6),rng.randrange(-6,6))
        return X
    X,Y=sample(a),sample(b)
    upper={};nonzero=0
    for i in range(a,first-1,-1):
        A=matrix(X,i)
        # Only rows occupied by A can contribute to either trace.
        B={}
        for I in {s for s,t in A}:
            mask=sum(1<<j for j in I)
            for h,y in Y.items():
                if h&mask!=mask:continue
                J=tuple(j for j in range(N) if ((h^mask)>>j)&1)
                B[I,J]=scale(y,split_sign(I,J))
        if N<=12:
            rows={s for s,t in A}
            assert B=={(s,t):y for (s,t),y in matrix(Y,i).items() if s in rows}
        G=mm(star(A),B)
        assert norm(G)==inner(mm(A,star(A)),mm(B,star(B)))[0]
        if i<a:assert lower(G)==lin((i+1,next_map))
        else:assert not lower(G)
        w=norm(G)-sum(Q(comb(j,i)**2,comb(N-a-b+2*j,j-i))*z for j,z in upper.items())
        upper[i]=w
        P=G.copy()
        H=G
        for j in range(1,a-i+1):
            H=lower(H)
            Z=H
            for _ in range(j):Z=raise_map(Z,N)
            P=lin((1,P),(Q((-1)**j,factorial(j)**2*comb(N-a-b+2*i+j+1,j)),Z))
        assert not lower(P) and norm(P)==w and inner(P,G)==(w,0)
        if i<a and norm(next_map):
            assert lower(G)!=lin((i,next_map))
            nonzero+=1
        next_map=G
    assert nonzero and any(w>0 for w in upper.values())
    print('direct',N,a,b,len(upper),'projections;',nonzero,'wrong factors rejected')

def choose(n,k):
    return comb(n,k) if 0<=k<=n else 0


@cache
def paired(m,p,q,i):
    # Trace product from the common pairing levels.
    def eig(k,l):
        return Q(choose(m-k+l,l)*choose(m-i+l,k-i+l),comb(m,k))
    return sum((choose(2*m,i-2*l)-choose(2*m,i-2*l-2))*eig(p//2,l)*eig(q//2,l)
               for l in range(max(0,i-m),i//2+1))


def controls(ks):
    m=sum(ks)
    ds,slots,blocks,coords,cubes=setup(ks)
    v=factorial(m)//prod(factorial(t) for t in ks)
    f=Q(v*v,prod(comb(m,t) for t in ks))
    assert f==trial(*ds)
    def T(a,b,i):return paired(m,a,b,i)
    def S(a,b,r):
        return sum((-1)**i*choose(b-i,r)*T(a,b,i) for i in range(min(a,b)+1))
    for a,b,c in set(permutations(ds)):
        assert S(a,b,0)==f
        for r in range(2,min(10,a)+1,2):
            for w in slots:
                if r<=w:assert f*T(a,w,r)<=trial(a-r,b+r,c)*T(2*m-b,w,r)
    for a,b in blocks:
        for i in range(min(a,2*m-b)+1):
            assert S(b,a,a-i)==T(a,2*m-b,i)
        if a<b:
            norms={}
            for i in reversed(range(a+1)):
                norms[i]=T(a,b,i)-sum(Q(comb(j,i)**2,comb(2*m-a-b+2*j,j-i))*z
                                      for j,z in norms.items())
                assert norms[i]>=0 and (i%2==0 or norms[i]==0)
    return len(cubes)

def mistakes(ks,raw,cert,final):
    count=0
    for row in cert:
        if row[0] in ('one','f'):continue
        w=row[-1]
        bad=row[:-1]+[[-1]+w[1:] if isinstance(w,list) else -1]
        try:parse(ks,[bad])
        except AssertionError:count+=1
        else:raise AssertionError('sign accepted')
    rows=parse(ks,cert)
    _,slots,_,_,cubes=setup(ks)
    for i,j,k in cubes:
        n=len(slots)
        R=rows['pos',slots[i-1],2] if i<=n else rows['us',slots[i-n-1]]
        gain=1 if i<=n else sum(ks)+1-slots[i-n-1]//2
        R[j][k]+=1
        if k!=j:R[k][j]+=1
        assert evaluate(ks,raw,rows,cube=(i,j,k))==gain*(1 if j==k else 2)
        R[j][k]-=1
        if k!=j:R[k][j]-=1
    if final:
        bad=[t.copy() for t in cert]
        next(t for t in bad if t[0]=='one')[-1]+=10**45
        try:verify(ks,raw,bad)
        except AssertionError as ex:assert ex.args and ex.args[0]>0
        else:raise AssertionError('false final bound accepted')
    return count,len(cubes),int(final)


def run():
    for arg in ((10,4,6,0),(12,4,7,0),(30,8,12,6),(42,6,32,5)):direct(*arg)
    data=json.loads(Path(__file__).with_name('cross42.json').read_text())
    tested=[]
    for m in range(15,22):
        for i,ks in enumerate(cases(m)):
            controls(ks)
            raw,cert=data['-'.join(map(str,ks))]
            tested.append(mistakes(ks,raw,cert,i==0))
        print('paired and negative controls through',2*m,flush=True)
    print('case count; sign/pivot, cubic and final errors rejected:',
          len(tested),*[sum(v) for v in zip(*tested)])


if __name__=='__main__':
    run()
