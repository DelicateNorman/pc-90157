"""Opposite removal order and determinant differences. Python standard library only."""
from fractions import Fraction as F
from math import comb as C, prod, lcm, factorial
from pathlib import Path
import json


def det(rows):
    A=[list(r) for r in rows]
    n=len(A)
    sign=d=1
    for i in range(n-1):
        v=next((j for j in range(i,n) if A[j][i]),None)
        if v is None:return 0
        if v!=i:
            sign=-sign
            A[i],A[v]=A[v],A[i]
        for j in range(i+1,n):
            for h in range(i+1,n):
                A[j][h],r=divmod(A[i][i]*A[j][h]-A[i][h]*A[j][i],d)
                assert not r
        d=A[i][i]
    return A[-1][-1]*sign


def tail_node(l):
    # Reverse the order of the factors when expanding removal products.
    rows=[[-1]*9]+[[int(i==s) for s in range(9)] for i in (1,2,5,7)]
    T=[]
    for s in range(9):
        U=[C(8-s,i)*C(2*l+i-s,i) if i<=8-s else 0 for i in range(9)]
        T.append([sum((-1)**i*C(8-i,h-i)*U[i] for i in range(h+1)) for h in range(9)])
    for i in (1,3,5,7):
        coeff=[F((-1)**(h-i)*C(h,i)**2,C(21+i+h,h-i)) for h in range(i,9)]
        d=lcm(*(q.denominator for q in coeff))
        rows.append([sum(int(d*u)*v for u,v in zip(coeff,col[i:],strict=True)) for col in T])
    weight=C(2*l+8,8)*C(l+14,4)
    base=1001*C(l+4,4)
    vals=[base*det(rows)]
    for j in range(9):
        vals.append(det(rows[:j]+[[-weight]+[0]*8]+rows[j+1:]))
    return vals+[207*vals[0]-199*vals[1]]


def forward(t):
    out=[]
    while t:
        out.append(t[0])
        t=[b-a for a,b in zip(t,t[1:])]
    return out


def old_basis(k,l):
    # Reconstruct the eight multipliers' identity on unit trace coordinates.
    W=[]
    for h in range(9):
        col=[]
        for i in range(9):
            z=F((-1)**h*C(2*l-h,i))
            for j,w in enumerate(col):
                z-=w*C(2*l-j,i-j)*C(8+2*l-i-j,8-j)
            col.append(z/C(8+2*l-2*i,8-i))
        W.append(col)
    rows=[]
    for i in range(1,9,2):
        rows.append([c[i] for c in W])
        rows.append([F((-1)**(h-i)*C(h,i)**2,C(2*k+i+h+1,h-i)) if h>=i else F(0) for h in range(9)])
    return rows


def uniform_again(n):
    k=10
    z=n-k-4
    sigma=F(10*n-57,10*n)
    eta=F(2*n-21,2*n)
    j=(4,k,z)
    odds=[F(i,n-i) for i in j]
    p0,p1,p2=[F(i*(i-1),(n-i)*(n-i-1)) for i in j]
    assert (2*sigma-1)**2>1-8*prod(odds)
    assert sigma**2>p0*p1
    assert sigma*(sigma**2-p0*p1)>p2*(sigma*(p0+p1)+2*p0*p1)
    r=((3*sigma/(2-sigma)-eta)/2)**2
    assert 0<r<eta<1 and ((eta-r)/(1-r))**2>odds[0]*odds[2]
    def g(i):return F(i*(n-i),n-1)
    def d(i):return F((i+1)*(n-i),n)
    def mean(i):return F(i*(2*i-1),n*(2*n-1))
    L=1-F(1,n*(2*n-1))
    b=F(4*z,n-k-1)
    S=1-b/g(4)
    T=1-b/g(z)
    beta=d(n-k)/d(z)
    r0=g(k)-beta*T*g(z)
    assert r0>0
    delta=(beta*mean(4+k)-mean(k))/(r0*L)
    a=beta*b/r0
    assert a+delta==1 and all(0<q<1 for q in (S,T,delta))
    mass=k*(2*k-1)/g(k)
    U=1-(1-eta**2)*k/(2*k+1)/d(k)/L
    V=(U+delta*mass)/(2-a)
    Z=a*V+delta*mass
    return (1-S)*(1-T)*U+(S+T-2*S*T)*V+S*T*Z

def main():
    terms=json.loads(Path(__file__).with_name('wide8.json').read_text())
    def weights(k,l):
        def at(poly):return sum(c*k**a*l**b for a,b,c in poly)
        return [F(at(p),at(q)) for p,q in terms]
    count=0
    envelope=[]
    low=[212,63,55]+[51]*11
    high=[355,133,91,74,65,60,56,54,52,52,51,51,51,51]
    for k,(u,v) in enumerate(zip(low,high,strict=True),10):
        for m in range(u,v+1):
            l=m-4-k
            w=weights(k,l)
            assert len(w)==8 and min(w)>0
            B=old_basis(k,l)
            f=F(C(4+k,4)*C(4+l,4),C(m,4))
            assert [sum(a*b for a,b in zip(w,col)) for col in zip(*B)]==[f-1]+[(-1)**(i+1) for i in range(1,9)]
            count+=1
            if k==10:
                rows=[]
                for row in B:
                    d=lcm(*(v.denominator for v in row))
                    rows.append([int(d*q) for q in row[1:]])
                assert det(rows)
                envelope.append(uniform_again(m))
    assert count==319 and len(envelope)==144 and max(envelope)<1
    for k,l in ((10,342),(11,47),(11,119)):
        assert min(weights(k,l))<0
    values=[tail_node(342+i) for i in range(45)]
    checks=[]
    for col in zip(*values):
        c=forward(list(col))
        assert c[0]<0 and max(c)<=0
        checks.append(sum(bool(v) for v in c))
    assert tail_node(341)[3]>0
    # 26/25 fails for this certificate: first nonzero leading difference has wrong sign.
    weak=forward([26*v[0]-25*v[1] for v in values])
    assert next(t for t in reversed(weak) if t)>0
    print(count,'trace identities;',len(envelope),'determinants and upper envelopes; 5 boundary controls')
    print('nonzero forward differences',checks,'total',sum(checks))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    main()
