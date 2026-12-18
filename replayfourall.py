"""Alternate transfer reconstruction and finite differences, no dependencies."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations_with_replacement
from math import comb as C
from pathlib import Path
import json

if not __debug__:
    raise RuntimeError('enable assertions')


def read():
    data=json.loads(Path(__file__).with_name('fourall.json').read_text())
    assert len(data)==18
    for t in data:
        assert all(type(v)==int for row in t for v in row)
        assert all(min(a,b)>=0 and a+b<=18 and c for a,b,c in t)
    return data


def evaluate(data,u,v):
    k=u+2
    m=2*k+2+v
    powers={(a,b):k**a*m**b for a in range(19) for b in range(19-a)}
    return [sum(c*powers[a,b] for a,b,c in row) for row in data]


@cache
def transfer(b,l):
    # Coordinates T_i on a unit mass at transfer level l of (4,b).
    z=[]
    for i in range(5):
        f=C(b-l,i)*C(4+i-l,i)
        z.append((-1)**i*(f-sum((-1)**j*C(b-j,i-j)*z[j] for j in range(i))))
    return z


def signs(y):
    assert min(y[4:12])>0
    for a,b,c in [y[12:15],y[15:18]]:
        assert a>0 and c>0 and a*c>b*b


def differences(V):
    # Values on the lattice triangle of total degree at most 36.
    out=[]
    while V:
        row=V[0]
        while row:
            out.append(row[0])
            row=[[y-x for x,y in zip(a,b)] for a,b in zip(row,row[1:])]
        V=[[[y-x for x,y in zip(a,b)] for a,b in zip(r,s)] for r,s in zip(V,V[1:])]
    assert min(out[0])>0 and min(min(row) for row in out)>=0
    print('Newton coefficients:',len(out),sum(len(r) for r in out))


def identity(k,m,y):
    N=2*m
    deg=[4,2*k,2*k+4]
    # Coefficients of traces, collected before changing the two mixed blocks.
    t=defaultdict(int)
    def add(i,j,r,c):
        if r==0:t[None]+=c
        else:t[min(i,j),max(i,j),r]+=c
    for i in range(3):
        for j,e in enumerate([1,1,-1]):add(i,j,1,e*y[i])
    add(0,2,4,y[3])
    f=Q(C(k+2,2)**2*C(m,k+2),C(m,2)*C(m,k))
    t[None]-=y[4]*f
    for j,h,w in [(1,1,y[5]),(1,3,y[6]),(2,3,y[9])]:
        for r in range(h,5):
            a=Q((-1)**(r-h)*C(r,h)**2,C(N-4-deg[j]+h+r+1,r-h))
            add(0,j,r,w*a)
    for i in range(2):
        add(i,i,1,y[i+10])
        t[None]-=Q(y[i+10]*deg[i]**2,N)
    high=[Q(j*(m+1-j),m) for j in (2,k,k+2)]
    low=[(C(d,2)-a)/(C(N,2)-1) for a,d in zip(high,deg)]
    h=[a-b for a,b in zip(high,low)]
    p=[[-h[1]/h[0],1,0],[-h[2]/h[0],0,1]]
    w=[[1,0,-low[0]/low[2]],[0,1,-low[1]/low[2]]]
    D=[C(d,2) for d in deg]
    for a,b in combinations_with_replacement(range(2),2):
        z=(1 if a==b else 2)
        v=z*y[12+a+b]
        g=z*y[15+a+b]
        for i in range(3):
            for j in range(3):
                l=v*p[a][i]*p[b][j]
                # Alternating projector at r=2, including its scalar term.
                add(i,j,2,l-g*w[a][i]*w[b][j]/high[2])
                add(i,j,1,-Q((deg[i]-1)*(deg[j]-1),N-2)*l)
                t[None]+=l*Q(D[i]*D[j],C(N-1,2))
        t[None]+=g*(D[a]+D[2]*w[a][2])*(D[b]+D[2]*w[b][2])/D[2]
    # Evaluate the transfer Gram directly on a level rather than via the T sum.
    residual=defaultdict(int)
    for key,c in t.items():
        if key is None or key[0]!=0 or key[1]==0:residual[key]+=c
    for j in (1,2):
        vals=[]
        for l in range(5):
            s=sum(t[0,j,i]*z for i,z in enumerate(transfer(deg[j],l)) if i)
            if j==2:
                if l==1:s+=y[7]
                if l==3:s+=y[8]
            else:
                F=C(2*k+4,4) if not l else 0
                s+=(y[4]-y[3])*F
                def S(b):return C(b-l,b-2)*C(2*k+2-l,b-2)
                off=(-1)**l*C(2*k+2-l,2-l)*C(2*k,2) if l<=2 else 0
                G=y[15]*S(4)+2*y[16]*off+y[17]*S(2*k)
                W=y[15]*D[0]**2+2*y[16]*D[0]*D[1]+y[17]*D[1]**2
                s+=(G-Q(F*W,D[2]))/f
            vals.append(s)
        residual[None]+=vals[0]
        for l in range(1,5):residual[0,j,l]=vals[l]-vals[0]
    assert len(residual)==17
    assert not any(residual.values()),(k,m,dict(residual))


def damage(y):
    def reject(fn,*args):
        try:fn(*args)
        except AssertionError:return
        raise AssertionError('bad data accepted')
    for i in range(18):
        w=y.copy();w[i]+=1
        reject(identity,7,19,w)
    for i in range(4,18):
        w=y.copy()
        w[i]=1+max(y)**2 if i in (13,16) else 0
        reject(signs,w)
    print('18 coefficient and 14 positivity errors rejected')


def run():
    data=read()
    damage(evaluate(data,5,3))
    values=[]
    count=0
    for u in range(48):
        row=[]
        for v in range(48-u):
            y=evaluate(data,u,v)
            signs(y)
            identity(u+2,2*u+6+v,y)
            count+=1
            if u+v<=36:
                row.append(y[4:13]+[y[14],y[15],y[17]]+
                           [y[i]*y[i+2]-y[i+1]**2 for i in (12,15)])
        if row:values.append(row)
    print('lattice points checked:',count)
    differences(values)


if __name__=='__main__':
    run()
