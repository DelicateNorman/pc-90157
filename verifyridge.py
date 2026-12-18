"""Exact Newton signs, end cases and transfer steps. Standard library."""
from math import comb,prod,factorial
from pathlib import Path
import json
import verifyspectrum as six

CORNERS={3:dict(enumerate([160,66,44,35,29,26,24,22,20,19,18,18],7)),
         4:dict(enumerate([9481,364,195,138,108,91,79,71,64,59,56,52,50,47,45,44,42,41,40,39,38,37,37],15))}
ENDS=[[15,20],[16,19],[17,18],[16,20],[17,19],[17,20]]


def matrix(r,k,l):
    a=2*r
    def cleared(p,i):
        # Coefficients indexed by 0,...,a before omitting the constant.
        return [(-1)**(h-i)*comb(h,i)**2*factorial(h-i)
                *prod(range(2*p+h+i+2,2*p+a+i+2))
                if h>=i else 0 for h in range(a+1)]
    A=[]
    for i in range(1,a,2):
        A.append(cleared(k,i)[1:])
        z=cleared(l-r,i)
        A.append([sum(z[h]*((-1)**v*comb(a-v,h-v))
                      for h in range(v,a+1)) for v in range(1,a+1)])
    return A


def det(A):
    n=len(A)
    d=sign=1
    for i in range(n-1):
        if not A[i][i]:
            t=next(j for j in range(i+1,n) if A[j][i])
            A[i],A[t]=A[t],A[i]
            sign=-sign
        for u in range(i+1,n):
            for v in range(i+1,n):
                A[u][v],rem=divmod(A[u][v]*A[i][i]-A[u][i]*A[i][v],d)
                assert not rem
        d=A[i][i]
    return sign*A[-1][-1]


def newton(vals):
    col=[]
    while vals:
        col.append(vals[0])
        vals=[v-u for u,v in zip(vals,vals[1:])]
    return col


def signs(fn,a,b,m,n):
    rect=[newton([fn(i+a,j+b) for j in range(n+1)]) for i in range(m+1)]
    vals=[x for row in zip(*rect) for x in newton(row)]
    assert vals[0]>0 and min(vals)>=0
    return len(vals)

def main():
    for r,cuts in CORNERS.items():
        n=0
        for a,b in list(cuts.items())+([(38,35),(37,36)] if r==4 else []):
            n+=signs(lambda x,y:(-1)**r*det(matrix(r,x,y)),a,b,r*r,r*r)
        print('order',2*r,'determinant signs',n,flush=True)
    data=json.loads(Path(__file__).with_name('wide8.json').read_text())
    n=0
    for pair in data:
        for p in pair:
            for a,b in [(38,35),(37,36)]:
                n+=signs(lambda x,y:sum(c*x**i*y**j for i,j,c in p),a,b,
                         max(i for i,j,c in p),max(j for i,j,c in p))
    print('reverse signs',n,flush=True)

    # A single step suffices for each induction assertion.
    for r,cuts in CORNERS.items():
        base=max(cuts)
        for i in range(min(cuts),base-r):
            assert cuts[i]-r>=cuts[i+r]
    assert CORNERS[3][18]==18 and CORNERS[4][37]==37
    for k in (15,16,17):
        assert k+3>=18 and 21-3>=18
    assert sorted(ENDS)==[[k,l] for k in range(15,18) for l in range(CORNERS[3][k],21)]
    for k in (33,34):
        v=CORNERS[4][k]-4
        assert k+4>k and v>k
        assert (k+4>=36 and v>=37) or (k+4>=37 and v>=36) or (k+4>=38 and v>=35)
    assert CORNERS[4][35]==38 and CORNERS[4][36]==37

    total=[0]*3
    with Path(__file__).with_name('ridge6.jsonl').open() as f:
        for pair,line in zip(ENDS,f,strict=True):
            rec=json.loads(line)
            assert rec[:2]==pair
            a,b,c,_=six.check(rec)
            total=[x+y for x,y in zip(total,(a,b,c))]
    print(len(ENDS),'ends',total)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    main()
