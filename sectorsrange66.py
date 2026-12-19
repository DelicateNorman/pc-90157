"""Active pairing bounds by scalar norming and weighted sector estimates, across dimensions."""
from functools import cache
from pathlib import Path
from math import comb as C,isqrt
import json,gzip
try:
    from gmpy2 import mpq as Q
except ImportError:
    from fractions import Fraction as Q
GRID=10**8
MULT=10**11
RAD=10**18
def upper(u):
    return Q(isqrt(int(u*RAD**2))+1,RAD)
def lower(u):
    return upper(u)-Q(1,RAD)
def wedge(m,r,k):
    return Q(C(r+k,r)*C(m-k,r),C(m,r))
def outside(b,u,v):
    i,j,k=sorted([u,v,2*b-u-v])
    assert i>=0 and k<=2*b
    if i<=1:return Q(1)
    if i==2 and j%2:return wedge(b-1,1,(j-1)//2)
    if all(not w%2 for w in (i,j,k)):return wedge(b,i//2,j//2)
    return wedge(b+1,(i+1)//2,(j+1)//2)
def levels(b):
    return [(s,2*j+s%2) for s in range(4 if b==3 else 3) for j in range(b+1-s%2)]
from math import factorial as fact
@cache
def coeff(m,b):
    n=m-b
    L=levels(b);q=len(L)
    p0=2*b+1 if b==3 else b+1
    P=2*p0
    U=[[] for _ in range(P)]
    f=wedge(m,8,8)
    for part in (0,1):
        for h,(u,j) in enumerate(L):
            for t,(v,k0) in enumerate(L):
                k=k0 if part else 2*b-k0
                i=2*b-j-k
                if i<0:continue
                if i%2 and b!=3:continue
                g=outside(b,i,j)/f
                idx=2*b-i if part else i
                z=part*p0+(b+1 if i%2 else 0)+idx//2
                if i%2==0:
                    if v!=u:continue
                    a=(m-16 if part else 8)-i//2
                    s=8-(j+u)//2
                    r=(8 if part else m-16)-(k+u)//2
                    assert min(a,s,r)>=0 and a+s+r==n-u
                    price=upper(wedge(n-u,a,s)*Q(C(n-u,a),C(n,a))*g)
                else:
                    if abs(u-v)!=1:continue
                    price=0
                    a=(m-16 if part else 8)-(i+1)//2
                    for diff in (-1,1):
                        best=0
                        for l in range(u,(n+1 if u>=2 else u+1),2):
                            w=l+diff
                            if w<v or w>n or (v<2 and w!=v):continue
                            s=8-(j+l)//2
                            r=(8 if part else m-16)-(k+w)//2
                            if min(s,r)<0 or r+w>n or s+l>n:continue
                            f0=max(l,w)
                            assert a+s+r==n-f0
                            if f0==2 and (j if l==2 else k) in (0,2*b):f0=1
                            price0=Q(fact(a+s+r),fact(a)*fact(s)*fact(r))
                            sq=g*f0*price0**2/(C(n-1,a)*C(n-l,s)*C(n-w,r))
                            best=max(best,sq)
                        if best:price+=upper(best)
                if price:U[z].append((h,t+(0 if part else q),price))
    wa=[lower(Q(C(n,8-i),C(m,8))) for i in range(2)]
    wz=[lower(Q(C(n,16-i),C(m,16))) for i in range(2)]
    return U,wa,wz
def check_PD(M):
    N=len(M)
    for i in range(N):
        for j in range(i,N):
            y=M[i][j]
            assert i==j or y<=0
            M[i][j]=int((y*2**78)//1)
    d=list(range(N))
    for i in d:
        a=M[i][i]
        assert a>0,i
        nxt=[j for j in range(i+1,N) if M[i][j]]
        for u,x in enumerate(nxt):
            k=M[i][x]
            for y in nxt[u:]:M[x][y]+=(-k*M[i][y])//a
    return N
def leaf(m,b,price,tilt,l,H,row):
    assert all(type(v) is int for v in row)
    if b!=3:row=[row[0],*[1]*10,*row[1:]]
    weights=row[1:6];rr=[Q(v,10**10) for v in row[6:11]]
    assert min(weights)>0 and min(rr)>0
    row=[row[0],*row[11:]]
    m0=2*b+1 if b==3 else b+1
    s=2*m0
    extra=0 if b==3 else (b-1)//2
    assert len(row)==12+3*s+(2*extra+3 if b!=3 else 0) and row[0] in (0,1)
    assert min(row[7:])>=0
    mode=row[0]
    a0,a1,a2=[Q(x,10**7) for x in row[1:4]]
    assert min(a0,a1,a2)>0
    if b!=3:weights,rr=[0,0,0,0,1],[0,0,0,0,a0]
    else:assert a0==1
    E,F,V,o, *rest=[Q(v,MULT) for v in row[4:]]
    B=rest[:s]
    x,k=rest[s:s+2]
    up=rest[s+2:2*s+2]
    lo=rest[2*s+2:3*s+2]
    hiocc,loocc,*more=rest[3*s+2:]
    L=levels(b);q=len(L)
    n=m-b
    U,aw,zw=coeff(m,b)
    K,X=[Q(v,10000) for v in data[m][:2]]
    bound=mode*(380-Q(price,100))+E+F+x*X+k*K+hiocc*b
    size=2*q+extra+int(b!=3)
    M=[[Q(0)]*size for _ in range(size)]
    add=more[-1] if more else 0
    for i,(a,j) in enumerate(L):
        r=16-(j+a)//2
        gain=r*(n-a-r+1)+Q(tilt,100)*(Q(j,2)-Q(16*b,m))
        M[i][i]=E-V*j-2*o*(a%2)
        M[i+q][i+q]=F+Q(j,2)*(V+hiocc-loocc)+o*(a%2)+mode*(380-gain)
    for i,h in enumerate([*range(m0),*range(q,q+m0)]):
        u=Q(l[i],GRID)
        v=Q(H[i],GRID)
        c=B[i]+(add if i==m0+2 else 0)
        if i<2:c+=aw[i]*x
        if m0<=i<=m0+1:c+=zw[i-m0]*k
        bound+=up[i]*v*v-lo[i]*u*u-c*u*v/(u+v)
        M[h][h]+=up[i]-lo[i]+c/(u+v)
        for a,d,t in U[i]:
            if (i==1 and a==1 and d==q+2) or (i==m0+2 and a==d==1):continue
            val=B[i]
            if i==m0+2 and {a,d}!={0,2}:val+=add
            if b!=3 and m0+3<=i<m0+b and min(a,d)==1 and max(a,d)==i-m0-1:
                w=i-m0-1
                a,d=2*q+min(w,b-1-w)-1,w
            if b!=3 and 2<=i<=b-2 and a==1 and d==q+i+1:
                a=2*q+min(i,b-1-i)-1
            M[min(a,d)][max(a,d)]-=t*val/(2 if a!=d else 1)
    # The short outside two-form squared appears in both types of test.
    r=Q(C(n,8),C(m,8))/X
    s1=Q(C(n,7),C(m,8))
    u=Q(l[0],GRID);v=Q(H[0],GRID)
    qc=(X**2-r*r*u*u*v*v)/s1
    qd=(r*r*(u*u+v*v)-2*X*r)/s1
    c=upper(wedge(n,7,7)*2/wedge(m,8,8))
    Y=c*(B[1]/a2+B[m0+2]/a1)/2
    if more:
        for w in range(1,extra+1):
            u1,v1=more[2*w-2:2*w]
            M[2*q+w-1][2*q+w-1]+=u1+v1
            t=v1*b/((w+1)*(b-w))
            M[1][1]-=u1+t
            M[-1][-1]-=t*w/(4*(w+1))
        u1,v1,z=more[-3:]
        M[-1][-1]+=u1-v1-Y*a0**2
        M[1][1]+=v1-Y*(1-2*a0)
        for i in range(q):M[i][i]-=u1*qc
        M[0][0]-=u1*qd
        # Charge the alternative z_{04} norming inequality.
        aa=wedge(n,7,7)/wedge(m,8,8)
        ss=4*wedge(n,8,6)/wedge(m,8,8)
        D=Q(C(b,2))
        delta,eta,beta,y0,r0=[Q(i,1000) for i in {6:(242,370,960,355,1500),4:(100,290,580,290,950)}[b]]
        l1,h1=Q(l[1],GRID)**2,Q(H[1],GRID)**2
        const=upper(aa)*eta/2+upper(aa)*(y0**3/r0-l1*h1)/eta
        const+=delta**2/(2*lower(ss)*beta)
        M[1][1]-=z*(upper(aa)*(l1+h1-3*y0*y0/r0)+delta*u/upper(D))/eta
        M[-1][-1]-=z*(upper(aa)*y0**3/r0**2-delta*u/upper(D))/eta
        M[0][0]-=z*(upper(ss)*beta+delta**2/(eta*lower(aa)))/2
        M[2][2]-=z*upper(ss)/(2*beta)
        scale=D*Q(C(n,6),C(m,8))
        const+=delta*X/(beta*lower(scale))
        M[0][0]+=z*delta*r/(beta*upper(scale))
        M[-1][-1]+=z*delta*s1/(beta*upper(scale)*max(Q(1,40),X-aw[0]*u))
        for i in range(q):M[i][i]-=z*const
        weights=[0]*5
    pc=X**2-2*X*aw[0]*u*v/(u+v)
    pd0=r*X-2*X*aw[0]/(u+v)
    for j,(weight,val) in enumerate(zip(weights,rr)):
        if not weight:continue
        mul=Y*Q(weight,sum(weights))
        if j==4:co,diag=qc,qd
        else:
            x,y,z=[Q(i,1000) for i in [(730,260,10),(600,380,20),(840,150,10),(900,95,5)][j]]
            co=pc/(x*s1);diag=pd0/(x*s1)
            M[2][2]-=mul*val**2*3*Q(C(n,6),C(n,7))/y
            M[3][3]-=mul*val**2*Q(C(n,5),C(n,7))/z
        for i in range(q):M[i][i]-=mul*val**2*co
        M[0][0]-=mul*val**2*diag
        M[1][1]-=mul*(1-2*val)
    M[1][1]-=c*B[m0+2]*a1/2
    M[q+2][q+2]-=c*B[1]*a2/2
    assert bound<0,float(bound)
    return check_PD(M)
def check(record):
    m,b,t,p,tree=record
    size=4*b+2 if b==3 else 2*b+2
    assert [m,b,t,p] in LIST and all(type(v) is int for v in (m,b,p,t))
    nodes=iter(tree)
    def walk(l,h):
        row=next(nodes)
        if len(row)>2:return 1,1-row[0],leaf(m,b,p,t,l,h,row)
        i,u=row
        assert type(i) is int and type(u) is int and 0<=i<size and l[i]<u<h[i]
        a=h.copy();a[i]=u
        d=l.copy();d[i]=u
        return tuple(j+k for j,k in zip(walk(l,a),walk(d,h)))
    result=walk([0]*size,[GRID]*size)
    assert next(nodes,False) is False and result[0]*2==len(tree)+1
    return result


from rangeparams66 import data
LIST=[[39,6,500,27352],[39,4,450,30195],[39,3,160,31525],[38,4,400,28785],[38,3,180,30116],[37,3,170,28760],[36,3,160,27340],[35,3,160,25950],[34,3,150,24560],[33,3,150,23170]]
def records():
    with gzip.open(Path(__file__).with_name('sectorsrange66.jsonl.gz')) as f:
        data=list(map(json.loads,f))
    assert [w[:4] for w in data]==LIST
    return data
def sectors():
    for record in records():print('sectors',*record[:4],*check(record))
if __name__=='__main__':sectors()
