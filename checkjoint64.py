"""Exact tests of the joint identity over Gaussian integers, before normalization."""
from itertools import combinations,product
from collections import defaultdict
from typing import NamedTuple

class G(NamedTuple):
    a:int=0
    b:int=0
    def __add__(x,y):
        if isinstance(y,int):y=G(y)
        return G(x.a+y.a,x.b+y.b)
    __radd__=__add__
    def __neg__(x):return G(-x.a,-x.b)
    def __sub__(x,y):return x+(-y)
    def __mul__(x,y):
        if isinstance(y,int):return G(y*x.a,y*x.b)
        return G(x.a*y.a-x.b*y.b,x.a*y.b+x.b*y.a)
    __rmul__=__mul__
    def bar(x):return G(x.a,-x.b)

def dot(x,y):
    return sum((v.bar()*y.get(i,G()) for i,v in x.items()),G())

def exterior(x,y,lower=False):
    out=defaultdict(G)
    for a,r in x.items():
        for b,s in y.items():
            if lower:
                if a&b!=a:continue
                c=b^a
                v=r.bar()*s
                t=c
            else:
                if a&b:continue
                c=a|b
                v=r*s
                t=b
            k=a
            while k:
                if (t&((k&-k)-1)).bit_count()%2:v=-v
                k&=k-1
            out[c]+=v
    return dict(out)

def opposite(n,x):
    return {((1<<n)-1)^i:exterior({i:v},{((1<<n)-1)^i:G(1)},False)[(1<<n)-1].bar() for i,v in x.items()}

def run(n,z,Gs):
    indices=range(n)
    e=[{1<<i:G(1)} for i in indices]
    def matrix(g):return [[g.get((1<<i)|(1<<j),G())*((j>i)-(i>j)) for j in indices] for i in indices]
    def adj(A):return [[r.bar() for r in col] for col in zip(*A)]
    def times(A,B):return [[sum(x*y for x,y in zip(r,c)) for c in zip(*B)] for r in A]
    def action(A,X):
        out=defaultdict(G)
        for i,j in product(indices,repeat=2):
            if A[i][j]==G():continue
            for a,v in exterior(e[i],exterior(e[j],X,True)).items():out[a]+=A[i][j]*v
        return dict(out)
    def t(A):return sum(row[i] for i,row in enumerate(A))
    def occupation(g,h,Z):
        l=exterior(g,Z,True)
        r=exterior(h,Z,True)
        return sum(dot(exterior(exterior(p,g,True),l),exterior(exterior(p,h,True),r)) for p in e)
    count=imag=0
    Z=opposite(n,z)
    norm=dot(z,z)
    assert norm==dot(Z,Z)
    for g,h in product(Gs,repeat=2):
        X,Y=matrix(g),matrix(h)
        A=times(Y,adj(X))
        J=adj(A)
        B=action(A,g)
        C=action(J,h)
        m=dot(g,h)
        assert not m.b and (g==h or not m.a)
        k=t(times(A,J))
        assert k==dot(B,h)==dot(g,C)
        u,v=exterior(g,z,True),exterior(h,z,True)
        r,s=exterior(g,z),exterior(h,z)
        c=dot(v,action(J,u))
        f=2*m*dot(r,s)-dot(r,action(J,s))
        assert occupation(h,g,z)==2*m*dot(v,u)-c
        assert occupation(h,g,Z)==2*m*dot(r,s)-f
        w=action(A,z)
        direct=2*m*dot(r,s)-m*dot(z,action(J,z))+dot(w,w)
        direct-=dot(exterior(C,z,True),u)+dot(v,exterior(B,z,True))+k*norm
        direct+=dot(z,action(times(Y,adj(matrix(B))),z))
        assert c+f==direct
        count+=1
        imag+=bool(c.b)
    return count,imag
def verify():
    total=imag=0
    for n in (6,8):
        masks=lambda k:[sum(1<<j for j in I) for I in combinations(range(n),k)]
        modes=[]
        for d in range(3):
            modes.append({b:G((i+2)%4-1,(2*i+1)%5-2) for i,b in enumerate(masks(2)) if i%3==d})
        for k in range(2,n-1):
            z={b:G((i*i+3*i+1)%7-3,(i*5+1)%9-4) for i,b in enumerate(masks(k))}
            r,s=run(n,z,modes)
            total+=r
            imag+=s
    assert imag>0
    print('complex identities',total,imag)

if __name__=='__main__':verify()
