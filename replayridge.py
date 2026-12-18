"""Symbolic replay, opposite trace coordinates and transfer-space end checks."""
from math import comb,factorial,prod
from pathlib import Path
from sympy.polys.fields import field
from sympy import QQ
import json
import replayspectrum as alt


K,k,l=field('k,l',QQ)


def binom(x,t):
    return prod((x-j for j in range(t)),start=K(1))/factorial(t)


def reconstruct(r):
    # Use U_1,...,U_a, T=D U; recover Q by descending substitution.
    a=2*r
    def triangular(y,p):
        v=y[:]
        for i in reversed(range(1,a)):
            v[i]-=sum(v[j]*comb(j,i)**2/binom(2*p+2*j,j-i)
                      for j in range(i+1,a+1))
        return [v[h] for h in range(1,a,2)]
    mat=[]
    for i in range(1,a+1):
        U=[K(int(i==j)) for j in range(a+1)]
        T=[K((-1)**i*comb(a-i,j-i) if i<=j else 0) for j in range(a+1)]
        mat.append([x for pair in zip(triangular(U,l-r),triangular(T,k)) for x in pair])
    # Transposing and switching the two projections while changing basis
    # preserves the determinant: both sign factors are (-1)^r.
    det=K(1)
    for i in reversed(range(a)):
        v=mat[i][i]
        assert v
        det*=v
        for j in range(i):
            c=mat[j][i]/v
            for u in range(i):
                mat[j][u]-=c*mat[i][u]
    for i in range(1,a,2):
        for p in [k,l-r]:
            det*=binom(2*p+a+i+1,a-i)*factorial(a-i)
    assert det.denom==K(1).numer
    return (det*(-1)**r).numer

def main():
    from verifywide import cuts as cuts6
    from verifywide8 import cuts as cuts8
    for r,cuts in ((3,cuts6),(4,cuts8)):
        D=reconstruct(r)
        count=0
        for a,b in list(enumerate(cuts,7 if r==3 else 15))+([(38,35),(37,36)] if r==4 else []):
            P=D.compose([(k.numer,k.numer+a),(l.numer,l.numer+b)])
            assert P[(0,0)]>0 and min(P.values())>0
            count+=len(P)
        print(2*r,'determinant degree',max(i+j for i,j in D),'terms',len(D),'shifted',count,flush=True)
    from verifywide8 import solve
    count=0
    for y in solve():
        for D in (y.numer,y.denom):
            for a,b in ((38,35),(37,36)):
                P=D.compose([(k.numer,k.numer+a),(l.numer,l.numer+b)])
                assert P[(0,0)]>0 and min(P.values())>0
                count+=len(P)
    print('reverse shifted terms',count)
    total=[0]*3
    pairs=set()
    for line in Path(__file__).with_name('ridge6.jsonl').read_text().splitlines():
        i,j,_,w,h,v=json.loads(line)
        pairs.add((i,j))
        stats=alt.replay(i,j,w,h,v)
        total=[x+y for x,y in zip(stats,total)]
    assert pairs=={(i,j) for i in range(15,18) for j in range(i+1,21) if i+j>=35}
    print('end checks',len(pairs),total)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    main()
