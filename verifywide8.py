"""Exact symbolic eight-particle calculation. Use SymPy 1.14 with assertions."""
from math import comb,factorial
from sympy.polys.fields import field
from sympy import QQ
from pathlib import Path
import json

K,k,l=field('k,l',QQ)
cuts=[9481,364,195,138,108,91,79,71,64,59,56,52,50,47,45,44,42,41,40,39,38,37,37]


def C(a,b):
    v=K(1)
    for i in range(b):
        v*=a-i
    return v/factorial(b)


def solve():
    m=k+l+4
    f=C(k+4,4)*C(l+4,4)/C(m,4)
    # Coordinates T_0,...,T_8. Transfer weights of X and Y.
    S=[[(-1)**i*C(2*l-i,h) for i in range(9)] for h in range(9)]
    W=[]
    for j in range(9):
        v=[C(2*l-h,j-h)*C(8+2*l-h-j,8-h) for h in range(j+1)]
        W.append([(s-sum(v[h]*W[h][i] for h in range(j)))/v[j]
                  for i,s in enumerate(S[j])])
    V=[]
    for j in (1,3,5,7):
        q=[(-1)**(h-j)*K(comb(h,j)**2)/C(2*k+h+j+1,h-j)
           if h>=j else K(0) for h in range(9)]
        V.extend((W[j],q))
    B=[f*int(i==0)-S[0][i] for i in range(9)]
    mat=[[v[i] for v in V]+[B[i]] for i in range(9)]
    for i in range(8):
        assert mat[i][i]
        mat[i]=[s/mat[i][i] for s in mat[i]]
        for h in range(9):
            if i!=h:mat[h]=[t-mat[h][i]*s for t,s in zip(mat[h],mat[i])]
    assert all(not w for w in mat[-1])
    y=[z[-1] for z in mat[:-1]]
    assert all(sum(s*v[i] for s,v in zip(y,V))==B[i] for i in range(9))
    return y


def verify():
    data=[]
    for z in solve():
        pair=[]
        for p in (z.numer,z.denom):
            assert all(c==int(c) for c in p.values())
            pair.append([[int(i),int(j),int(c)] for (i,j),c in sorted(p.items())])
            for a,b in enumerate(cuts,15):
                v=p.compose([(k.numer,k.numer+a),(l.numer,l.numer+b)])
                assert v[(0,0)]>0 and min(v.values())>0
        print('degrees',*(max(i+j for i,j,c in w) for w in pair),
              'terms',*map(len,pair))
        data.append(pair)
    return data


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    result=verify()
    assert result==json.loads(Path(__file__).with_name('wide8.json').read_text())
    print("All nine coordinates and all 23 quadrants pass.")
