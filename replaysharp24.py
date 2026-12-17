"""Independent rebuild of the separation and scalar controls, using SymPy."""
from pathlib import Path
from itertools import combinations_with_replacement
from sympy import Matrix, zeros, eye, Rational as R, binomial as C, sqrt, diag, simplify
from verifysharp24 import verify

def split(s,n):
    m=zeros(n)
    for (i,j),a in zip(combinations_with_replacement(range(n),2),s,strict=True):
        m[i,j]=m[j,i]=a
    return m

def rebuild(txt):
    h,g,l,*rows=[list(map(int,s.split())) for s in txt.splitlines()]
    blocks=[(6,6),(6,8),(6,10),(8,8),(8,10),(10,10)]
    forms=[6,8,10]
    test=[(8,2),(8,4),(10,1),(10,2),(10,4),(6,2),(6,4)]
    P=[split(s,3 if len(s)==6 else 2) for s in rows]
    assert all(W.is_positive_definite for W in P)
    labels=[None]+[(a,b,j) for a,b in blocks for j in range(a+1) if a!=b or j%2==0]
    out={}
    inv={}
    for label in labels:
        E=int(label is None)
        T,M={},{}
        for a,b in blocks:
            # (5) as a triangular system for mixed traces, then (7)
            v=Matrix([C(b-label[2],i)*C(a-label[2]+i,i)
                      if label and label[:2]==(a,b) else 0 for i in range(a+1)])
            if (a,b) not in inv:
                A=Matrix(a+1,a+1,lambda i,j:(-1)**j*C(b-j,i-j))
                B=Matrix(a+1,a+1,lambda i,j:C(a-j,i-j)*C(b-j,i-j)/C(24-2*j,i-j) if i>=j else 0)
                inv[a,b]=A.inv(),B.inv()
            L,U=inv[a,b]
            T[a,b]=T[b,a]=L*v
            M[a,b]=M[b,a]=U*T[a,b]
        def S(a,b,r):
            return sum((-1)**j*C(b-j,r)*x for j,x in enumerate(T[a,b]))
        A=S(6,8,0)
        score=sum(x*(T[k][0]-E) for x,k in zip(h,blocks))
        score+=g[0]*(S(6,10,0)-A)+g[1]*(S(8,10,0)-A)
        for u,a in zip(g[2:],forms):
            score+=u*(sum(T[a,b][1] for b in forms)-a*E)
        f=R(98,11)
        score+=l[2]*(A-f*E)
        for u,b,c in [(l[0],8,R(7,2)),(l[1],10,R(70,11))]:
            score+=u*(c*S(6,6,0)-f*T[6,b][6])
        for i,W in enumerate(P[:5],1):
            score+=(W*Matrix([[M[a,b][i] for a in forms] for b in forms])).trace()
        for (b,r),W in zip(test,P[5:]):
            a,c=sorted(set(forms)-{b})
            d=C(24-b,r)
            u,v=C(a,r),C(c,r)
            # Cross entry from swapping the two input strings.
            ac=0
            if label and label[:2]==(a,c):
                j=label[2]
                ac=(-1)**j*C(a+c-j-r,a-r)*C(c-j,c-r)
            G=Matrix([[S(c,a,r),ac,0],[ac,S(a,c,r),0],[0,0,0]])
            N=Matrix([u,v,0])
            U=Matrix([u,v,d])
            gram=(G-A*N*N.T/d)/f+E*U*U.T/d
            # Alternate formula via the common-index lift of the complemented input.
            def part(p,q):
                x,y=abs(p),abs(q)
                i=x if p>0 else 24-x
                j=y if q>0 else 24-y
                return sum((-1 if p*q<0 else 1)**k*C(i-k,r-k)*C(j-k,r-k)*M[x,y][k]
                           /C(24-2*k,r-k) for k in range(r+1))
            Z=Matrix([[part(p,q) for p in (a,c,-b)] for q in (a,c,-b)])
            cap={1:1,2:R({6:29,8:31,10:32}[b],10),4:{6:R(60,11),8:R(70,11),10:R(147,22)}[b]}[r]
            J=eye(3) if r==2 else Matrix([[1,0],[0,1],[-u/d,-v/d]])
            score+=(J*W*J.T*(cap*gram-Z)).trace()
        out[label]=score
    return out

def scalars():
    v=Matrix([sqrt(27),sqrt(32),sqrt(35)])
    w=Matrix([sqrt(R(k,12-k)) for k in (3,4,5)])
    L=w*w.T-diag(*[x*x for x in w])
    assert (L*v-v).applyfunc(simplify)==zeros(3,1)
    K=diag(*w)
    assert (K*(L+R(8,13)*eye(3))*K).applyfunc(simplify).is_positive_definite
    w=Matrix([sqrt(R(k*(k-1),(12-k)*(11-k))) for k in (3,4,5)])
    L=w*w.T-diag(*[x*x for x in w])
    assert all(sum(L.row(i))<R(8,13) for i in range(3))
    for k,h,r,d in [(3,65,60,29),(4,57,49,31),(5,52,41,32)]:
        h,r,d=R(h,100),R(r,100),R(d,10)
        i,j=sorted({3,4,5}-{k})
        assert r*r>R(i*j,(12-i)*(12-j))
        s=4*(h-r)/(1-r)-(R(4,3)-h)**2
        t=d*(d-1)*(k+1)/(3*k)-(R((12-k)*(k+1),12)-1+h*h)
        assert min(s,t)>0
        print("half-degree",k,"strict gaps",s,t)
    print("level and overlap controls verified")

def controls(txt):
    lines=txt.splitlines()
    for index,pos,x in [(0,0,0),(1,4,0),(2,1,-1),(2,2,0),(3,1,10**12),
                        (9,0,0),(14,2,1),(11,1,0)]:
        ss=lines[:]
        row=ss[index].split()
        row[pos]=str(x)
        ss[index]=' '.join(row)
        try:verify('\n'.join(ss))
        except AssertionError:continue
        raise ValueError((index,pos,x))
    print("eight bad certificates rejected")

if __name__=='__main__':
    txt=Path(__file__).with_name('sharp24.txt').read_text()
    scalars()
    result=rebuild(txt)
    assert max(result.values())<0
    base=verify(txt)
    assert all(x==base[k] for k,x in result.items()) and len(result)==39
    print("39 exact coordinates agree; maximum",max(result.values()))
    controls(txt)
