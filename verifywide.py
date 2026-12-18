"""Exact symbolic six-particle calculation. Use SymPy 1.14 with assertions."""
from math import comb,factorial
from sympy.polys.fields import field
from sympy import QQ
from pathlib import Path
import json

K,k,l=field('k,l',QQ)
cuts=[160,66,44,35,29,26,24,22,20,19,18,18]


def C(a,b):
    v=K(1)
    for i in range(b):
        v*=a-i
    return v/factorial(b)


def solve():
    m=k+l+3
    f=C(k+3,3)*C(l+3,3)/C(m,3)
    # Coordinates T_0,...,T_6. Transfer weights of X and Y.
    S=[[(-1)**i*C(2*l-i,h) for i in range(7)] for h in range(7)]
    W=[]
    for j in range(7):
        v=[C(2*l-h,j-h)*C(6+2*l-h-j,6-h) for h in range(j+1)]
        W.append([(s-sum(v[h]*W[h][i] for h in range(j)))/v[j]
                  for i,s in enumerate(S[j])])
    V=[]
    for j in (1,3,5):
        q=[(-1)**(h-j)*K(comb(h,j)**2)/C(2*k+h+j+1,h-j)
           if h>=j else K(0) for h in range(7)]
        V.extend((W[j],q))
    B=[f*int(i==0)-S[0][i] for i in range(7)]
    mat=[[v[i] for v in V]+[B[i]] for i in range(7)]
    for i in range(6):
        assert mat[i][i]
        mat[i]=[s/mat[i][i] for s in mat[i]]
        for h in range(7):
            if i!=h:mat[h]=[t-mat[h][i]*s for t,s in zip(mat[h],mat[i])]
    assert all(not w for w in mat[-1])
    y=[z[-1] for z in mat[:-1]]
    assert all(sum(s*v[i] for s,v in zip(y,V))==B[i] for i in range(7))
    return y


def verify():
    data=[]
    for z in solve():
        pair=[]
        for p in (z.numer,z.denom):
            assert all(c==int(c) for c in p.values())
            pair.append([[int(i),int(j),int(c)] for (i,j),c in sorted(p.items())])
            for a,b in enumerate(cuts,7):
                v=p.compose([(k.numer,k.numer+a),(l.numer,l.numer+b)])
                assert v[(0,0)]>0 and min(v.values())>0
        print('degrees',*(max(i+j for i,j,c in w) for w in pair),
              'terms',*map(len,pair))
        data.append(pair)
    return data


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    result=verify()
    assert result==json.loads(Path(__file__).with_name('wide.json').read_text())
    print("All seven coordinates and all twelve quadrants pass.")
