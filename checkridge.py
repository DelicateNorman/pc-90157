"""Supplementary exact checks for the rigidity and size arguments."""
from fractions import Fraction as F
from math import comb as C,factorial
from itertools import combinations
from pathlib import Path
import json

from integer import wedge,adjoint,norm,conj,scale,sgn
from split import matrix,star,mm,lin
from checkfourall import paired
from checkwide import exact_dual
import verifyspectrum as raw
import replayspectrum as alt
import verifyridge as V


def scalar():
    e=F(1,6)
    A,H=F(7,40),F(53,50)
    # The sum after d=3 is bounded by the first omitted term
    # times the geometric bound with the next quotient.
    for start,parity,cap in [(1,0,A),(0,1,H)]:
        def term(i):
            return (2*e)**i/factorial(2*i+parity)
        assert sum(term(j) for j in range(start,4))+term(4)/(1-term(5)/term(4))<cap
    slacks=[F(1,4)-max(F(7,5)*A,e*H**2),
            F(2,5)-max(A,F(7,5)*e*H**2),
            F(3,4)*(1-e/4)/(H*(1+A)+A)-F(1,2),
            2-F(7,5)*H/(1-H*A),
            F(3,4)*(1-e)-F(1,2),2-F(7,5)*H]
    assert slacks[2]==F(17,2841)
    assert min(slacks)>0
    print('rational cone margins',*[str(v) for v in slacks])
    count=0
    for r in range(1,11):
        c=max(t*t*(2*r+1-t) for t in range(1,2*r+1))
        for a,b in ((6,6),(4,12),(12,4),(5,19),(19,5)):
            k=a*c
            l=b*c+r
            assert c*(F(1,2*k)+F(1,2*(l-r)))<=e
            # Stronger ratio checks on these samples only.
            exact_dual(r,k,l)
            count+=1
    print('exact normalized dual solves',count)

def paths(r,k,l):
    # Interpolate each projection and conjugate the scaled involution.
    # Use the reverse column equations and check the first system afterward.
    a=2*r
    tau=F(1,2*k)+F(1,2*(l-r))
    c=max(i*i*(a+1-i) for i in range(1,a+1))
    assert tau*c<=F(1,6)
    s=[F(1)]
    for i in range(1,a+1):
        s.append(s[-1]*(a+1-i if i%2 else 1/(i*i*tau)))
    def P(d,u):
        P=[]
        for h in range(1,a,2):
            row=[F(0)]*(a+1)
            row[h]=1
            row[h+1]=-(1-u)*F(1,2*d)/tau
            for j in range(h+1,a+1):
                row[j]+=u*(-1)**(j-h)*C(j,h)**2*s[j]/(C(2*d+j+h+1,j-h)*s[h])
            P.append(row)
        return P
    for u in (F(0),F(1,7),F(1,2),F(6,7),F(1)):
        D=[[(-1)**j*C(a-j,h-j)*s[j]/s[h]*u**(h//2-j//2) if j<=h else 0
            for j in range(a+1)] for h in range(a+1)]
        def transform(z):
            return [sum(t*row[j] for t,row in zip(z,D)) for j in range(a+1)]
        for h in range(a+1):
            assert transform(D[h])==[int(i==h) for i in range(a+1)]
        x=P(k,u)
        y=P(l-r,u)+[[F(0)]*a+[F(1)]]
        R=[transform(z) for z in x]+y
        H=[list(row) for row in zip(*R)][1:]
        # Pivot on columns in reverse order, row swaps only.
        for j in reversed(range(a)):
            t=next(i for i in range(j+1) if H[i][j])
            H[j],H[t]=H[t],H[j]
            H[j]=[F(s0)/H[j][j] for s0 in H[j]]
            for i in range(a):
                if i!=j:H[i]=[p-H[i][j]*v for p,v in zip(H[i],H[j])]
        v=[-h[-1] for h in H]+[F(1)]
        for i in range(r):
            assert 0<3*v[i+r]/4<v[i]<7*v[i+r]/5
            assert v[i+r]/2<v[i+r+1]<2*v[i+r]
        original=x+[transform(z) for z in y]
        w=[sum(t*f for t,f in zip(v,col)) for col in zip(*original)]
        assert not any(w[1:])
        if u==1:assert w[0]*s[a]==F(C(k+r,r)*C(l+r,r),C(k+l+r,r))


def direct(r,l,k):
    m=r+k+l
    p=r+l
    X,Y=paired(m,r),paired(m,l)
    Z=wedge(X,Y)
    full=(1<<(2*m))-1
    def complement(Q):
        return {full^j:scale(conj(z),sgn(j,full^j)) for j,z in Q.items()}
    W=complement(Z)
    def unit(i):return {1<<i:(1,0)}
    def remove(i,Q):return adjoint(unit(i),Q)
    for R in (Y,W):
        q=next(iter(R)).bit_count()//2
        L=wedge(X,R)
        assert all(not lin((r+q,wedge(remove(i,X),R)),(-r,remove(i,L)))
                   for i in range(2*m))
    assert F(norm(Z),norm(X)*norm(Y))==F(C(p,r)*C(k+r,r),C(m,r))
    h=adjoint(X,Y)
    assert F(norm(h),norm(X)*norm(Y))==F(C(l,r)*C(k+2*r,r),C(m,r))
    assert norm(wedge(X,complement(Y)))==norm(h)
    def U(A):
        B=matrix(A,2)
        return lin((F(1,norm(A)),mm(B,star(B))))
    A,B,D=map(U,(X,Y,Z))
    assert not lin((p,A),(-p,B),(l-r,D))
    assert lin((p,A),(-p,B),(r-l,D))
    assert not lin((m-l,A),(-(m-l),U(W)),(k-r,U(complement(Y))))
    t=F(C(r,2),C(p,2))
    J=lin((1,A),(-t,D))
    count=0
    G=0
    for i,j in combinations(range(2*m),2):
        g={(1<<i)+(1<<j):(1,0)}
        x=wedge(adjoint(g,X),Y)
        y=wedge(X,adjoint(g,Y))
        z=adjoint(g,Z)
        assert not lin((p,x),(-p,y),(l-r,z))
        d=lin((1,x),(-t,z))
        G+=norm(d)
        count+=bool(d)
        assert bool(d)==(i%2==0 and j==i+1)
    assert count==m and G>0
    assert F(norm(J)*norm(Z),G)==F(p*(m-p+1),m)
    # A disjoint determinant pair does not pass the first-order condition.
    M={(1<<(2*r))-1:(1,0)}
    N={((1<<(2*l))-1)<<(2*r):(0,1)}
    assert lin((p,wedge(remove(0,M),N)),(-r,remove(0,wedge(M,N))))
    print('complex paired and unpaired controls',r,l,k,count)

def reject(fn,*args):
    try:fn(*args)
    except AssertionError:return 1
    raise AssertionError('alteration not detected')


def bad():
    count=0
    for line in Path(__file__).with_name('ridge6.jsonl').read_text().splitlines():
        rec=json.loads(line)
        k,l,v,w,h,y=rec
        count+=reject(raw.check,[k,l,[1]+v[1:],w,h,y])
        count+=reject(raw.check,[k,l,v,[[10001,10000]]+w[1:],h,y])
        count+=reject(raw.check,[k,l,v,w,[25,25],y])
        for j in (5,6,8,-1):
            z=y[:]
            z[j]+=1
            count+=reject(raw.check,[k,l,v,w,h,z])
            count+=reject(alt.replay,k,l,w,h,z)
    print('wrong-data rejections',count)

def walk():
    # Test both orders, corner transitions and the large-l tail.
    for r,cuts in V.CORNERS.items():
        seen=set()
        terminal=set()
        for k,l0 in cuts.items():
            for l in range(l0,l0+2*max(cuts)+1):
                x,y=k,l
                while True:
                    if x>=max(cuts):break
                    assert y>=cuts[x] and x<=y
                    if r==4 and ((x>=35 and y>=38) or (x>=36 and y>=37)):break
                    if [x,y] in V.ENDS and r==3:
                        terminal.add((x,y));break
                    seen.add((x,y))
                    assert min(x+r,y-r)>x
                    x,y=sorted((x+r,y-r))
        if r==3:assert terminal==set(map(tuple,V.ENDS))
        print(2*r,'distinct transport steps sampled',len(seen))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    scalar()
    walk()
    for r in (1,2,3,5,7,10):
        c=max(t*t*(2*r+1-t) for t in range(1,2*r+1))
        for x,y in ((6,6),(4,12),(12,4)):paths(r,c*x,c*y+r)
    print('90 interpolated reverse systems and forward substitutions')
    for a in [(2,3,2),(3,4,2),(4,5,2)]:direct(*a)
    bad()
