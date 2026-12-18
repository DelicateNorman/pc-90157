"""Reconstruct the six-particle identities from transfer coordinates. Standard library."""
from fractions import Fraction as R
from math import comb as C
from pathlib import Path
import json


def value(p,x,y):
    return sum(c*x**i*y**j for i,j,c in p)


def at(data,k,l):
    m=3+k+l
    y=[R(value(n,k,l),value(d,k,l)) for n,d in data]
    f=R(C(3+k,k)*C(m-3,k),C(m,k))
    # A single weight W_s is set to one and all other weights to zero.
    for s in range(7):
        T=[sum((-1)**i*C(6-s,i)*C(2*l-s,i)*C(s,h-i) for i in range(h+1))
           for h in range(7)]
        # T_h are transfer sums on X and the complement of Y.
        q=[R(0)]*7
        for j in range(6,-1,-1):
            q[j]=R(T[j])-sum(C(h,j)**2*q[h]/C(2*k+2*h,h-j) for h in range(j+1,7))
            assert isinstance(q[j],(int,R))
        F=C(2*l+6,6) if s==0 else 0
        facts=[v for j in (1,3,5) for v in (int(s==j),q[j])]
        assert f-F==sum(a*b for a,b in zip(facts,y,strict=True))


def sign(p,a,b):
    # Forward differences on a triangular grid, first in the second variable.
    d=max(i+j for i,j,c in p)
    rows=[]
    for i in range(d+1):
        vals=[value(p,a+i,b+j) for j in range(d-i+1)]
        z=[]
        while vals:
            z.append(vals[0])
            vals=[v-u for u,v in zip(vals,vals[1:])]
        rows.append(z)
    assert rows[0][0]>0
    tested=0
    for j in range(d+1):
        col=[rows[i][j] for i in range(d-j+1)]
        while col:
            assert col[0]>=0
            col=[v-u for u,v in zip(col,col[1:])]
            tested+=1
    return tested


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    data=json.loads(Path(__file__).with_name('wide.json').read_text())
    assert len(data)==6 and all(len(p)==2 for p in data)
    degrees=[(max(i+j for i,j,c in n),max(i+j for i,j,c in d)) for n,d in data]
    assert sum(b for a,b in degrees)==57 and max(a-b for a,b in degrees)==6
    cuts=(160,66,44,35,29,26,24,22,20,19,18,18)
    count=sum(sign(p,a,b) for a,b in enumerate(cuts,7) for pair in data for p in pair)
    print('Newton coefficients',count,flush=True)
    nodes=0
    for i in range(82):
        for j in range(82-i):
            at(data,18+i,18+j)
            nodes+=1
    print(nodes,'nodes',7*nodes,'weight equations',flush=True)
    bad=0
    for pair in data:
        for p in pair:
            p[0][-1]+=1
            try:at(data,19,26)
            except AssertionError:bad+=1
            else:raise AssertionError('changed coefficient undetected')
            p[0][-1]-=1
    assert bad==12
    print('altered numerator/denominator controls',bad)
