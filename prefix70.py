"""Exact comparisons of simultaneous partial sums at m=35."""
from math import comb,prod,isqrt
from functools import cache
from itertools import product
try:
    from gmpy2 import mpq as Q
except ImportError:
    from fractions import Fraction as Q
k=Q(2963,10000)
C=Q(1078,1000);V=Q(276,1000);A0=Q(2118,1000);aa=Q(538,1000)
N=comb(35,16);W=[Q(comb(33,16-j),N) for j in range(3)]
# directed positive rounding of product coefficients
b1=Q(72404,10**6);b2=Q(695562,10**6)
endpoint=Q(343665,10**8)
hA=(Q(464,100)/90);lA=(Q(82,100)/68)
assert (hA+lA-4*endpoint)**2<4*hA*lA
assert W[0]*W[1]*2==Q(isqrt(2*comb(33,16)*comb(33,15)),N)**2
assert abs(A0*Q(isqrt(2*comb(33,16)*comb(33,15)),N)-24*C/35)<b1
assert b2*b2>(C/35)**2*510
def up(x):
    assert x>=0
    return Q(1+isqrt(int(x*10**24)),10**12)
def diag(H):
    return [[x if j==i else Q(0) for j in range(len(H))] for i,x in enumerate(H)]
def pd(M):
    for i in range(len(M)):
        assert M[i][i]>0,i
        for j in range(i+1,len(M)):
            r=M[j][i]/M[i][i]
            for k in range(i+1,len(M)):M[j][k]-=r*M[i][k]

@cache
def form(l,u,i,j):
    n=31-u
    z=(32-u-i-j-l)//2
    I=[(s,t) for s,t in product(range(2-i),range(2-j)) if 0<=z-s-t<=n]
    if not I:return None
    r=[z-s-t for s,t in I]
    d=len(I)
    scales=[comb(n,h) for h in r]
    def coeff(y,t):
        # lower one pair: active divided power goes to its predecessor with factor n+1-r
        H=[]
        for p,(s,v) in enumerate(I):
            col={}
            if r[p]:col[s,v]=n+1-r[p]
            if s:col[0,v]=y
            if v:col[s,0]=t
            H.append(col)
        return [[sum((a[g]*b[g]*comb(n,z-1-s-v) for g in a.keys()&b.keys() for s,v in [g]),Q(0)) for a in H] for b in H]
    K=coeff(Q(1),Q(1))
    def projection(mask,sign1=1,sign2=1,weights=None):
        def entry(p,q):
            if u or (i and mask&1) or (j and mask&2):return 0
            s,t=I[p];a,b=I[q]
            if (not mask&1 and s!=a) or (not mask&2 and t!=b):return 0
            w=l+(0 if mask&1 else i+2*s)+(0 if mask&2 else j+2*t)
            if w%2:return 0
            v=1 if weights is None else weights[w//2]
            return Q(scales[p]*scales[q],N)*sign1**abs(s-a)*sign2**abs(t-b)*v
        return [[entry(p,q) for q in range(d)] for p in range(d)]
    projections=[projection(3,x,y) for x,y in [(1,1),(-1,1),(1,-1),(-1,-1)]]
    projections.extend(projection(mask,a,a) for mask in (1,2) for a in (1,-1))
    projections.extend(projection(0,weights=w) for w in [[1,1,0,0,1],[1,0,0,1,1],[1,0,Q(6,70),0,1]])
    # primitive degree-one lift on the active 33 pairs
    if l%2:
        U=[[Q(s*t,comb(32,(31-l)//2)) if u+i+j==1 else 0 for s in scales] for t in scales]
    else:
        U=[[s/W[l//2] for s in row] for row in projections[0]]
    out=[]
    for p,(s,t) in enumerate(I):
        for q in range(p+1):
            Z=Q(scales[p] if p==q else 0)
            T=[x[p][q] for x in projections]
            H=T[0];J=H if l==2 else 0;P=H-J
            G=K[p][q]+max(l-2,0)*Z
            T.extend([G,G-68*P,G+90*H,G+Z*(l==2)/3])
            L=Z-U[p][q]
            M=U[p][q]*(1 if not u else -1) if l==1 else -U[p][q] if l==3 else 0
            Y=(U[p][q]*(1 if not u else -2)-L if l==1 else -Z if l==3 else -2*Z if l==2 else 0)
            D=C*(285*Z-G)/35+A0*(P+2*J)
            if l==1:D+=aa*U[p][q]-Z-C*(K[p][q]-285*Z)/35
            def extra(g,h):
                if l==0:return b1*g*U[p][q]+b2*h*L
                if l==2:return b1/g*U[p][q]+b2/h*L
                return 0
            for g,h in product((Q(3,20),Q(1,2),2,8),(Q(1,2),1,2)):
                T.append(aa*(M-2*L)-D-extra(g,h))
            for g,h in product((Q(1,5),1,5),(Q(1,2),Q(3,2))):
                T.append(aa*Y-D-extra(g,h))
            w=[2*s+i,2*t+j,l]
            price=-sum(a*(x-Q(32*b,35)) for a,x,b in zip((36,49,63),w,(1,1,2)))*Z/4000
            tail=[price,*(x*Z for x in w),Z]
            assert len(T)==33
            out.append((p,q,T,G,P,J,l,tail))
    return d,coeff,out
def constraints(tag,nu):
    rhs=[k*k]*11+[Q(27285,100),Q(27050,100),Q(27596,100),Q(27285,100)]+[2*V-1]*18
    if tag<=2:rhs.extend([-Q(27132,100),Q(27050,100),endpoint,Q(27290,100),Q(27707,100),Q(27596,100)])
    else:rhs.append(Q(27132,100))
    return rhs+[nu,Q(32,35),Q(32,35),Q(64,35),Q(1)]
@cache
def groups(tag):
    data=[]
    for l,u,i,j in product(range(5),range(32),range(2),range(2)):
        if (l+u+i+j)%2:continue
        node=form(l,u,i,j)
        if not node:continue
        d,coeff,out=node
        cols=[]
        for s,t,T,G,P,J,w,R in out:
            if tag<=2:
                Y=P*(w==(0 if tag==1 else 4))
                Z=P-Y
                middle=[-G,G-68*Y,Z,G+165*J,G+120*(P+4*Z),G+90*(P+2*Z)+90*J]
            else:middle=[G]
            cols.append((s,t,T+middle+R))
        data.append(((l,u,i,j),d,coeff,cols))
    return data
def verify(tag,nu,ga,y,z,prices):
    rhs=constraints(tag,nu)
    assert len(prices)==len(rhs) and min(prices[:-4])>=0
    assert ga==0
    total=sum(a*b for a,b in zip(prices,rhs))
    support=[(i,v) for i,v in enumerate(prices) if v]
    count=0
    for key,d,coeff,cols in groups(tag):
        mat=coeff(y,z)
        for i,j,t in cols:
            mat[j][i]=mat[i][j]=sum(a*t[h] for h,a in support)-mat[i][j]
        try:pd(mat)
        except AssertionError as e:raise ValueError(key,e) from e
        count+=d
    return total,count

from functools import cache
from itertools import combinations
@cache
def prefix(g,d):
    m=35;t=Q(9,10)
    def sq(p):
        f=(p+t*d)*p*(1-p)
        b=d*d*(t+(1-t)*p)-(2*d-1)*p*p
        u=f/b
        a=((p+t*d)*(1-2*p)+p-p*p-u*(d*d*(1-t)-2*(2*d-1)*p))/b
        assert a>0 and u>a*p and u>0
        return d*u
    U=[Q(0)]
    for j in range(1,31):
        P=Q(16,m)+up(g*j*(m-j)/(2*m))/j
        z=sq(P) if P<=Q(13,25) else d*Q(19,80)/(d-1)
        U.append(up(j*j*z))
    for b in range(5,12):
        n=m-b
        A=[(16-i)*(n-15+i) for i in range(b+1)]
        V=up(2*g*b*n/m)
        for i in range(b):
            s=Q(A[i+1]-A[i],2)
            U[n]=min(U[n],up(A[i]+s*(Q(32*b,m)-2*i)+abs(s)*V))
    U.extend([up(Q(27285,100))]*5)
    return tuple(U)

def slopes(t):
    out=[]
    for i in range(1,len(t)):
        out.append((t[i]-t[i-1],1))
        while len(out)>1:
            u,c=out[-1];v,b=out[-2]
            if u*b<=v*c:break
            out[-2:]=[(u+v,b+c)]
    v=tuple(z/b for z,b in out for _ in range(b))
    assert len(v)==35 and v[-1]>=0
    return v

def cross(u,v):
    return tuple(u[i-2]*v[i-1]-u[i-1]*v[i-2] for i in range(3))
def dot(u,v):return sum(x*y for x,y in zip(u,v))
def vertices(V):
    A=[tuple(map(Q,a[:3])) for a in V]
    b=[Q(a[-1]) for a in V]
    W=set()
    for i,j,k in combinations(range(len(V)),3):
        c=cross(A[i],A[j]);D=dot(c,A[k])
        if not D:continue
        p=cross(A[j],A[k]);q=cross(A[k],A[i])
        z=tuple((x*b[i]+y*b[j]+w*b[k])/D for x,y,w in zip(p,q,c))
        if z not in W and all(dot(a,z)<=r for a,r in zip(A,b)):W.add(z)
    return W

S=Q(78,5)
def small(g,d):
    U=prefix(g,d)
    cuts={Q(0),S/31}
    for j in range(36):
        if j==31:continue
        x=(U[j]-S)/(j-31)
        if 0<x<S/31:cuts.add(x)
    return [slopes([min(u,S+(j-31)*x) for j,u in enumerate(U)]) for x in cuts]

from pathlib import Path
import gzip,json
@cache
def load(tag):
    tab={}
    with gzip.open(Path(__file__).with_name('planes70.jsonl.gz'),'rt') as stream:
        data=list(map(json.loads,stream))
    assert len(data)==315 and {p[0] for p in data}=={1,2,3}
    for case,i,j,u in data:
        if tag!=case:continue
        assert all(type(n) is int for n in [case,i,j,*u]) and 0<=j<=i<=5
        a,b=Q(i,5),Q(j,5)
        prices=[Q(x,10**6) for x in u]
        base,count=verify(tag,Q(0),Q(0),a,b,prices)
        assert count==663
        r,s,t=prices[-4:-1]
        Y=2*(r*r+s*s+2*t*t-(r+s+2*t)**2/35)
        Y+=(2*aa)**2*(sum(prices[15:27])**2+sum(prices[27:33])**2)
        tab.setdefault((a,b),[]).append((base,Y,prices[-5]))
    assert len(tab)==21 and all(len(v)==5 for v in tab.values())
    return tab
def vertex(tag,g,u):
    L=[]
    for (a,b),lst in load(tag).items():
        val=min(s+up(g*t)+u*w for s,t,w in lst)
        L.append((1-a,a-b,b,up(val)))
    L.extend([(0,0,1,up(Q(27285,100))),(1,-1,0,0),(0,1,-1,0),(-1,0,0,-S),(1,-2,1,0)])
    return vertices(L)

def certify(z,h,t):
    lam=Q(21,100)
    d=Q(11200-h,1225)
    g=Q(z,1000);D=d-Q(1,20)
    b=[Q(0)]*31+list(map(Q,['-9/500','-49/2000','-63/2000','-63/2000']))
    r=up(g/2*(dot(b,b)-sum(b)**2/35))
    U=prefix(g,D);T=prefix(g,d)
    cuts=[-r]+[Q(j,1000) for j in [-10,-8,-6,-4,-2,0,2,4,6] if abs(j)<r*1000]+[r]
    def check(v,l):
        A=dot(v,v)
        w=[x*x-d*t for x,t in zip(v,b)]
        right=d-A+lam*d*(l+Q(t-2,10000))-lam*lam*Q(3,10)*g/2
        assert v[0]*v[0]<=Q(3,10)
        assert right>0 and right**2>lam*lam*g/2*(dot(w,w)-sum(w)**2/35),(z,l,float(right/lam/d))
    base=small(g,d)
    S=[dot(v,v) for v in base]
    nc=len(base);ns=0
    if z<=150:
        for v in small(g,D):check(v,-r);ns+=1
    for tag in (1,2,3):
        for l,u in zip(cuts,cuts[1:]):
            if z>150 and u<r:continue
            W=vertex(tag,g,u)
            assert W
            for a in W:
                if u==r:
                    v=slopes(T[:31]+a+T[34:])
                    S.append(dot(v,v));nc+=1
                if z<=150:
                    check(slopes(U[:31]+a+U[34:]),l)
                    ns+=1
    assert max(S)<d
    return nc,ns,int((d-max(S))*10**9)
