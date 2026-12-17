"""Rational separation for sharp24.md. Standard library only."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement, permutations
from math import comb as C
from pathlib import Path

D = (6,8,10)
pairs = tuple(combinations_with_replacement(D,2))
F0 = Q(98,11)
ops = ((8,2),(8,4),(10,1),(10,2),(10,4),(6,2),(6,4))
widths = (3,)*5 + tuple(3 if r==2 else 2 for b,r in ops)

def positive(row,n):
    assert len(row)==n*(n+1)//2
    P = [[0]*n for _ in range(n)]
    for (i,j),x in zip(combinations_with_replacement(range(n),2),row):
        P[i][j]=P[j][i]=x
    def det(k):
        if k==1:return P[0][0]
        if k==2:return P[0][0]*P[1][1]-P[0][1]**2
        a,b,c,d,e,f=row
        return a*d*f+2*b*c*e-a*e*e-d*c*c-f*b*b
    assert all(det(k)>0 for k in range(1,n+1))
    return P

def read(txt):
    rows = [list(map(int,s.split())) for s in txt.splitlines()]
    assert list(map(len,rows[:3]))==[6,5,3] and min(rows[2])>=0
    assert len(rows)==len(widths)+3
    return sum(rows[:3],[]),[positive(h,n) for h,n in zip(rows[3:],widths)]

def dot(x,y):
    assert len(x)==len(y)
    return sum(a*b for a,b in zip(x,y))

def trace(P,Qm):
    return sum(dot(x,y) for x,y in zip(P,Qm,strict=True))

def column(key,w,P):
    e = int(key is None)
    p,q,j = key or (0,0,0)
    def hit(a,b):
        return int((min(a,b),max(a,b))==(p,q))
    def t(a,b,i):
        if not hit(a,b):return 0
        return sum((-1)**l*C(a-j,l)*C(b-j,l)*C(j,i-l) for l in range(i+1))
    def s(a,b,r):
        if not hit(a,b):return 0
        return C(b-j,b-r)*C(a+b-j-r,b-r)
    F=s(6,8,0)
    lin=[hit(a,b)-e for a,b in pairs]
    lin.extend([s(6,10,0)-F,s(8,10,0)-F])
    lin.extend(sum(t(a,b,1) for b in D)-a*e for a in D)
    lin.extend([Q(7,2)*s(6,6,0)-F0*t(6,8,6),
                Q(70,11)*s(6,6,0)-F0*t(6,10,6),F-F0*e])
    total=dot(w,lin)
    prev=[]
    for i in range(6):
        m=t(p,q,i)-sum(Q(C(p-l,i-l)*C(q-l,i-l),C(24-2*l,i-l))*prev[l]
                       for l in range(i)) if not e else 0
        prev.append(m)
        if i:
            total+=trace(P[i-1],[[hit(a,b)*m for b in D] for a in D])
    for U,(b,r) in zip(P[5:],ops,strict=True):
        a,c=[u for u in D if u!=b]
        d=C(24-b,r)
        n=[C(a,r),C(c,r)]
        cross=sum((-1)**i*C(i,r)*t(a,c,i) for i in range(r,a+1))
        G=[[s(c,a,r),cross],[cross,s(a,c,r)]]
        H=[[G[i][k]-Q(n[i]*n[k],d)*F for k in range(2)] for i in range(2)]
        yy=sum((-1)**i*C(24-b-i,r-i)*s(b,b,b-i) for i in range(r+1))
        Z=[[t(a,a,r),t(a,c,r),s(b,a,a-r)],
           [t(a,c,r),t(c,c,r),s(b,c,c-r)],
           [s(b,a,a-r),s(b,c,c-r),yy]]
        if r==2:
            cap={6:Q(29,10),8:Q(31,10),10:Q(16,5)}[b]
            B=[h+[0] for h in H]+[[0,0,0]]
            v=n+[d]
            Qm=[[cap*(B[i][k]/F0+Q(v[i]*v[k],d)*e)-Z[i][k]
                 for k in range(3)] for i in range(3)]
        else:
            cap=1 if r==1 else {6:Q(60,11),8:Q(70,11),10:Q(147,22)}[b]
            Qm=[[cap*H[i][k]/F0-Z[i][k]+Q(n[i],d)*Z[2][k]
                 +Q(n[k],d)*Z[i][2]-Q(n[i]*n[k],d*d)*yy
                 for k in range(2)] for i in range(2)]
        total+=trace(U,Qm)
    return total

def verify(txt,verbose=False):
    w,P=read(txt)
    out={None:column(None,w,P)}
    for a,b in pairs:
        block=[(a,b,j) for j in range(0,a+1,2 if a==b else 1)]
        out.update({k: column(k,w,P) for k in block})
        if verbose:print(a,b,len(block),max(out[k] for k in block))
    if verbose:print("constant",out[None],"overall maximum",max(out.values()))
    assert len(out)==39 and max(out.values())<0
    return out

if __name__=="__main__":
    assert __debug__
    verify(Path(__file__).with_name("sharp24.txt").read_text(),True)
