"""Exact controls: noncommuting operators, norming, paired powers, mutations."""
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import comb, factorial
from random import Random
from pathlib import Path
import json
from integer import wedge, norm, adjoint, inner, sgn, scale, conj, plus
from split import lin, mm, star
from verifyweight30 import keys, setup, evaluate, parse, verify, trial, target
from functools import cache
from math import prod

degrees=(8,10,12)

if not __debug__:
    raise RuntimeError("run with assertions enabled")

basis = [sum(1<<i for i in t) for t in combinations(range(30),2)]
I = {(i,i):(1,0) for i in basis}
full = (1<<30)-1


def col(inputs,fn):
    return {(i,j):v for j in inputs for i,v in fn({j:(1,0)}).items()}


def remove(X,r):
    # Linear in the conjugated input, use conjugated output as well.
    J=basis if r==2 else [1<<i for i in range(30)]
    W=col(J,lambda g:{i:conj(z) for i,z in adjoint(g,X).items()})
    return mm(star(W),W)


def lift(T):
    R={}
    for (i,j),v in T.items():
        for h in range(30):
            k=1<<h
            if not k&(i|j):plus(R,(i|k,j|k),scale(v,sgn(i,k)*sgn(j,k)))
    return R


def comp(X):
    return {full^i:scale(conj(w),sgn(i,full^i)) for i,w in X.items()}


def direct():
    rng=Random(356)
    U=[];H=[];L=[];norms=[]
    for b in degrees:
        J=[sum(1<<i for i in s) for s in combinations(range(b+2),b)]
        X={i:(rng.randrange(-5,5),rng.randrange(-5,5)) for i in rng.sample(J,11)}
        R=remove(X,1);V=lift(R);B=remove(X,2)
        W=col(basis,lambda g:wedge(g,X))
        assert mm(star(W),W)==lin((norm(X),I),(-1,V),(1,B))
        U.append(B);H.append(V);L.append(R);norms.append(norm(X))
    for i,j in permutations(range(3),2):
        t=inner(L[i],L[j])[0]
        assert inner(U[i],H[j])==((degrees[i]-1)*t,0)
        assert inner(H[i],H[j])==(28*t+degrees[i]*degrees[j]*norms[i]*norms[j],0)
    z=inner(U[0],mm(U[1],U[2]))
    assert z[1]!=0
    for i,j,k in permutations(range(3)):
        assert inner(U[i],mm(U[j],U[k]))[0]==z[0]
    print('Noncommuting triple: real trace invariant; ordered trace pair',z)

def stationary(degrees):
    # Lower-dimensional paired triple with separate spectator determinants.
    # It is norming in each slot, not a global optimum in dimension 30.
    omega={3:(0,1),12:(0,-1),48:(1,0)}
    X=[];start=6
    for b in degrees:
        X.append(wedge(omega,{((1<<(b-2))-1)<<start:(1,0)}))
        start+=b-2
    assert start==30
    for i,j,k in permutations(range(3)):
        A,B,C=X[i],X[j],X[k]
        assert comp(wedge(A,C))==lin((2,B))
        W=col(basis,lambda g:wedge(g,B))
        M=col(basis,lambda g:comp(wedge(adjoint(g,A),C)))
        Z=mm(star(W),M)
        assert Z==lin((2,remove(A,2))) and Z!=lin((-2,remove(A,2)))
        assert any(im for re,im in Z.values())
        assert len({j for _,j in W})<435
    assert any(j not in {col for _,col in W} for j in basis)



def choose(n,k):
    return comb(n,k) if 0<=k<=n else 0


@cache
def paired_overlap(p,q,i):
    # Split each i-determinant into pairs, singletons and empty positions.
    def eig(k,l):
        return Q(choose(15-k+l,l)*choose(15-i+l,k-i+l),comb(15,k))
    return sum((choose(30,i-2*l)-choose(30,i-2*l-2))*eig(p//2,l)*eig(q//2,l)
               for l in range(max(0,i-15),i//2+1))


def controls(key):
    ds,slots,blocks,coords,cubes=setup(key)
    a,b,c=[x//2 for x in ds]
    v=factorial(15)//prod(factorial(t) for t in (a,b,c))
    f=Q(v*v,prod(comb(15,t) for t in (a,b,c)))
    assert f==trial(*ds)
    stage=key[0]
    def weight(d):
        s=sorted(d)
        if stage=='W' and s==[6,10,14]:return 1003
        if stage=='W' and s==[8,10,12]:return 1060
        return 1000
    for x,y,z in permutations(ds):
        assert Q(weight(ds),1000)==target(stage,x,y,z)
        for r in range(2,x+1,2):
            dest=(x-r,y+r,z)
            assert Q(weight(dest),1000)==target(stage,*dest)
            for w in slots:
                if r<=w:
                    assert f*paired_overlap(x,w,r)<=trial(*dest)*paired_overlap(30-y,w,r)
        for i in (2,4,6):
            if i>min(x,z):continue
            assert paired_overlap(30-y,30-y,i)==sum(
                (-1)**k*comb(30-y-k,i-k)*paired_overlap(y,30-y,k) for k in range(i+1))
    def S(a,b,r):
        return sum((-1)**i*choose(b-i,r)*paired_overlap(a,b,i) for i in range(min(a,b)+1))
    for a,b in blocks:
        for i in range(min(a,30-b)+1):
            assert S(b,a,a-i)==paired_overlap(a,30-b,i)
        aa,bb=sorted([a,b])
        # Recover the two-copy decomposition without assuming the cutoff or parity.
        w=[]
        for i in range(aa+1):
            y=S(aa,bb,i)
            y-=sum(v*comb(bb-j,bb-i)*comb(aa+bb-j-i,bb-i) for j,v in enumerate(w))
            w.append(y/comb(aa+bb-2*i,bb-i))
            assert w[-1]>=0 and (not w[-1] or (aa,bb,i) in coords)
        assert sum(w)==1
    assert all(S(a,b,0)==f for a,b,c in permutations(ds))
    return f,sorted({comb(a+b,b) for a,b,c in permutations(ds)})

def mutations(key,raw):
    _,degrees,_,_,cubes=setup(key)
    n=len(degrees)
    rows=parse(key,raw)
    negatives=0
    for k,w in rows.items():
        if type(w)==list or k[0] in ('F','tr'):
            bad=[t.copy() for t in raw]
            row=next(t for t in bad if tuple(t[:-1])==k)
            row[-1]=[-1]+row[-1][1:] if type(w)==list else -1
            try:parse(key,bad)
            except AssertionError:negatives+=1
            else:raise AssertionError(k)
    for i,j,k in cubes:
        w=rows['pos',degrees[i-1],2] if i<=n else rows['us',degrees[i-n-1]]
        gain=1 if i<=n else 16-degrees[i-n-1]//2
        w[j][k]+=1
        if k!=j:w[k][j]+=1
        assert evaluate(key,rows,cube=(i,j,k))==gain*(1 if j==k else 2)
        w[j][k]-=1
        if k!=j:w[k][j]-=1
    bad=[t.copy() for t in raw]
    next(t for t in bad if t[0]=='one')[-1]+=10**40
    try:verify(key,bad)
    except AssertionError as exc:assert exc.args and exc.args[0]>0
    else:raise AssertionError("large equality-row change accepted")
    return negatives,len(cubes),1


if __name__=='__main__':
    direct()
    raw=json.loads(Path(__file__).with_name('weight30.json').read_text())
    count=[]
    for key in keys:
        if key[0]=='W':stationary(setup(key)[0])
        print(key,*controls(key))
        count.append(mutations(key,raw[key]))
    print('Nonreal norming in all orders for ten degree patterns.')
    print('Rejected signs or pivots, cubic failures, false final bounds:',
          [sum(v) for v in zip(*count)])
