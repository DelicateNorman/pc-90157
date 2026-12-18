"""Exact controls: noncommuting operators, norming, paired powers, mutations."""
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import comb, factorial
from random import Random
from pathlib import Path
import json
from integer import wedge, norm, adjoint, inner, sgn, scale, conj, plus
from split import lin, mm, star
from verifyjoint28 import degrees, cubes, evaluate, parse, verify

if not __debug__:
    raise RuntimeError("run with assertions enabled")

basis = [sum(1<<i for i in t) for t in combinations(range(28),2)]
I = {(i,i):(1,0) for i in basis}
full = (1<<28)-1


def col(inputs,fn):
    return {(i,j):v for j in inputs for i,v in fn({j:(1,0)}).items()}


def remove(X,r):
    # Linear in the conjugated input, use conjugated output as well.
    J=basis if r==2 else [1<<i for i in range(28)]
    W=col(J,lambda g:{i:conj(z) for i,z in adjoint(g,X).items()})
    return mm(star(W),W)


def lift(T):
    R={}
    for (i,j),v in T.items():
        for h in range(28):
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
        assert inner(H[i],H[j])==(26*t+degrees[i]*degrees[j]*norms[i]*norms[j],0)
    z=inner(U[0],mm(U[1],U[2]))
    assert z[1]!=0
    for i,j,k in permutations(range(3)):
        assert inner(U[i],mm(U[j],U[k]))[0]==z[0]
    print('Noncommuting triple: real trace invariant; ordered trace pair',z)

def stationary():
    # Lower-dimensional paired triple with separate spectator determinants.
    # It is norming in each slot, not a global optimum in dimension 28.
    omega={3:(0,1),12:(0,-1),48:(1,0)}
    X=[];start=6
    for b in degrees:
        X.append(wedge(omega,{((1<<(b-2))-1)<<start:(1,0)}))
        start+=b-2
    assert start==28
    for i,j,k in permutations(range(3)):
        A,B,C=X[i],X[j],X[k]
        assert comp(wedge(A,C))==lin((2,B))
        W=col(basis,lambda g:wedge(g,B))
        M=col(basis,lambda g:comp(wedge(adjoint(g,A),C)))
        Z=mm(star(W),M)
        assert Z==lin((2,remove(A,2))) and Z!=lin((-2,remove(A,2)))
        assert any(im for re,im in Z.values())
        assert len({j for _,j in W})<378
    print('All six orders: nonreal norming, 378 columns each, including zero creation.')


def paired():
    # One common direction and 377 orthogonal directions.
    n=1
    for b in degrees:n*=comb(14,b//2)
    v=factorial(14)//(factorial(3)*factorial(5)*factorial(6))
    f=Q(v*v,n)
    assert f==Q(168,13)
    for i,j,k in permutations([3,5,6]):
        r=Q(i*(15-i),14)
        d=Q((j+1)*(14-j),14)
        assert r*f==d*Q(comb(i+j,i-1)*comb(i-1+k,i-1),comb(14,i-1))
        assert r+377*Q(i*(i-1),182)==comb(2*i,2)
        assert d+377*Q((14-j)*(13-j),182)==comb(28-2*j,2)
    print('Paired trial:',f,'traces:',sorted({comb(i+j,i) for i,j in permutations(degrees,2)}))


def mutations():
    raw=json.loads(Path(__file__).with_name('joint28.json').read_text())
    rows=parse(raw)
    negatives=0
    for k,w in rows.items():
        if type(w)==list or k[0] in ('F','tr'):
            bad=[t.copy() for t in raw]
            row=next(t for t in bad if tuple(t[:-1])==k)
            row[-1]=[-1]+row[-1][1:] if type(w)==list else -1
            try:parse(bad)
            except AssertionError:negatives+=1
            else:raise AssertionError(k)
    assert negatives==83
    for i,j,k in cubes:
        w=rows['pos',degrees[i-1],2] if i<4 else rows['us',degrees[i-4]]
        gain=1 if i<4 else 15-degrees[i-4]//2
        w[j][k]+=1
        if k!=j:w[k][j]+=1
        assert evaluate(rows,cube=(i,j,k))==gain*(1 if j==k else 2)
        w[j][k]-=1
        if k!=j:w[k][j]-=1
    next(t for t in raw if t[0]=='one')[-1]+=10**32
    try:verify(raw)
    except AssertionError as exc:assert exc.args and exc.args[0]>0
    else:raise AssertionError("large equality-row change accepted")
    print('Rejected:',negatives,'sign or diagonal failures,',len(cubes),
          'cubic failures and a false final bound.')


if __name__=='__main__':
    direct()
    stationary()
    paired()
    mutations()
