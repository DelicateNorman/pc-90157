"""Independent active comparison by direct raising and elimination from the other end."""
from functools import lru_cache
from itertools import product
from math import comb, factorial, isqrt, prod
from pathlib import Path
import gzip,json
try:
    from gmpy2 import mpq as Rat
except ImportError:
    from fractions import Fraction as Rat

def root(z,up):
    return Rat(isqrt(int(z*2**122))+int(up),2**61)
def sphere(dim,*degrees):
    assert sum(degrees)==dim
    return Rat(prod(factorial(dim-u) for u in degrees),factorial(dim)*prod(factorial(u) for u in degrees))
def ext(b,deg):
    assert sum(deg)==2*b
    if any(j<=1 for j in deg):return 1
    if any(j%2 for j in deg):
        if 2 in deg:return sphere(b-1,*(j//2 for j in deg))
        return sphere(b+1,*((j+1)//2 for j in deg))
    return sphere(b,*(j//2 for j in deg))
def basis(b):
    return [(a,w,h) for a in (0,1) for h in range(4 if b==3 else 3) for w in range(h%2,2*b+1,2)]
def num(b,slot,l,flag):
    return slot*(4*b+2 if b==3 else 3*b+2)+(flag//2)*(2*b+1)+(flag%2)*(b+1)+l//2
@lru_cache(None)
def weights(m,b):
    S=basis(b);q=len(S)//2
    n=m-b;trial=sphere(m,8,8,m-16)
    terms=[]
    def ro(h):
        return range(h,n+1 if h>=(2 if b==3 else 1) else h+1,2)
    for h,(a,i,e) in enumerate(S[:q]):
        for t,(c,j,d) in enumerate(S):
            l=j-i if c else i+j
            if not 0<=l<=2*b:continue
            if l%2 and b>3:continue
            measure=ext(b,[i,2*b-j,l] if c else [i,j,2*b-l])
            index=num(b,1-c,l,l%2)-(1-c)*q+(1-c)*(2*b+1 if b==3 else b+1)
            H={}
            for u,v in product(ro(e),ro(d)):
                if abs(u-v)!=l%2:continue
                s=(16-i-u)//2
                k=(2*(m-16-b)+j-v if c else 16-j-v)//2
                r=(16-l-l%2 if c else 2*(m-16-b)+l-l%2)//2
                if min(s,k,r)<0 or k+v>n or s+u>n:continue
                tot=r+s+k
                if not l%2:
                    val=Rat(comb(n-u,r+s)*comb(r+s,r)**2,comb(n,r)*comb(n-u,s))
                else:
                    multiplicity=1+min(u,v)
                    if u+v==3 and (j if v==2 else i) in [0,2*b]:multiplicity=1
                    val=Rat(multiplicity*comb(tot,s)**2*comb(r+k,r)**2,comb(n-1,r)*comb(n-u,s)*comb(n-v,k))
                assert tot==n-max(u,v)
                H[v-u]=max(H.get(v-u,0),val)
            if H:
                terms.append((h,t,index,sum(root(x*measure/trial,True) for x in H.values())))
    return S,terms
def positive(M):
    # Use a decimal approximation to find a rational positive-vector witness.
    n=len(M);unit=10**22
    A=[[(M[i][j]*unit)//1 for j in range(i+1)] for i in range(n)]
    A=[[int(v) for v in row] for row in A]
    D=[v.copy() for v in A]
    w=[max(r[i] for i,r in enumerate(A))]*n
    for i in reversed(range(n)):
        row=A[i];d=row[i]
        assert d>0
        ids=[j for j,x in enumerate(row[:i]) if x]
        for s in ids:
            z=row[s]
            assert z<0
            w[s]-=z*w[i]//d
            for j in ids:
                if j>s:break
                A[s][j]-=z*row[j]//d
    Y=[]
    for i,r in enumerate(A):
        Y.append((unit*w[i]-sum(x*y for x,y in zip(Y,r)))//r[i])
    assert min(Y)>0
    for i in range(n):
        assert sum(y*D[max(i,j)][min(i,j)] for j,y in enumerate(Y))>0
    return n

def replay(m,b,t,lim,records):
    S,c=weights(m,b)
    assert all(type(u) is int for u in [m,b,lim,t]) and [m,b,t,lim] in LIST
    assert all(num(b,*v)==i for i,v in enumerate(S))
    stride=(2*b+1 if b==3 else b+1)
    P=2*stride;n=m-b
    costs=tuple(Rat(i,10000) for i in params[m][1::-1])
    senses=[[root(Rat(comb(n,r-i),comb(m,r)),False) for i in (0,1)] for r in (8,16)]
    g0=[]
    for i,(a,j,h) in enumerate(S):
        r=16-Rat(j,2)
        u=h
        g0.append(r*(n+1-r)-Rat(u*(2*n+2-u),4)+Rat(t*(m*j-32*b),200*m))
    stack=[[(0,10**8)]*P]
    hits=empty=cnt=0
    for rec in records:
        assert all(type(i) is int for i in rec)
        region=stack.pop()
        if len(rec)==2:
            pos,j=rec
            assert pos in range(P)
            low,hi=region[pos]
            assert low<j<hi
            for s in ((j,hi),(low,j)):
                ch=region.copy();ch[pos]=s;stack.append(ch)
            continue
        if b>3:rec=[rec[0],*[1]*10,*rec[1:]]
        assert min(rec[1:11])>0 and len(rec)>11
        mix=rec[1:6];tang=rec[6:11]
        rec=[rec[0],*rec[11:]]
        assert min(rec[7:])>=0
        extra=(b+1)//2 if b>3 else 0
        assert len(rec)==3*P+12+2*extra+int(b>3)
        if extra:
            tails=rec[3*P+12:]
            rec=rec[:3*P+12]
        s0,s1,k=(Rat(g,10000000) for g in rec[1:4])
        assert min(s0,s1,k)>0
        if b==3:assert s0==1
        else:mix=[0,0,0,0,1];tang=[0]*4+[rec[1]*1000]
        rec=rec[:1]+rec[4:]
        mu,nu=rec[-2:]
        rec=rec[:-2]
        mode,L,R,d,o=rec[:5]
        assert mode in (0,1)
        psi=k
        B=rec[5:5+P]
        k=rec[5+P:7+P]
        y,z=rec[-2*P:-P],rec[-P:]
        scale=10**11*mode
        # Signed quadratic form. All off diagonal coefficients are nonpositive.
        base=scale*(380-Rat(lim,100))+L+R+sum(x*s for x,s in zip(k,costs))
        base+=b*mu
        N=len(S)+extra
        M=[[Rat(0)]*N for _ in range(N)]
        for i,(a,j,h) in enumerate(S):
            if a:value=R+scale*(380-g0[i])+Rat(j*(d+mu-nu),2)+o*(j%2)
            else:value=L-j*d-2*o*(j%2)
            if h==0 or (b==3 and h==1):
                index=a*stride+(b+1)*(h%2)+j//2
                l,r=region[index]
                total=B[index]
                if extra and index==stride+2:total+=tails[-1]
                if j<=2 and not h:total+=k[a]*senses[a][j//2]
                delta=Rat(10**8,l+r)*total
                value+=y[index]-z[index]+delta
                base+=Rat(y[index]*r*r-z[index]*l*l,10**16)-delta*Rat(l*r,10**16)
            M[i][i]=value
        for i,j,pos,x in c:
            if (pos==1 and i==1 and j==num(b,1,4,0)) or (pos==stride+2 and i==j==1):continue
            rate=B[pos]
            if extra:
                if pos==stride+2 and not (i==0 or j==0):rate+=tails[-1]
                if pos in range(stride+3,stride+b) and min(i,j)==1:
                    i,j=sorted((i,j))
                    assert j==pos-stride-1
                    i=N-1-extra+min(j,b-j-1)
                if pos in range(2,b-1) and i==1:
                    assert j==num(b,1,2*(pos+1),0)
                    i=len(S)-1+min(pos,b-pos-1)
            M[max(i,j)][min(i,j)]-=rate*x/(1+(i!=j))
        # Linear interpolation of the squared derivative cap as a function of mass.
        a,h=s0,s1
        lo,hi=[Rat(v*v,10**16) for v in region[0]]
        X=costs[0]
        def sq(t):
            return (X*X-t*Rat(comb(n,8),comb(m,8)))**2*comb(m,8)/(X*X*comb(n,7))
        slope=(sq(hi)-sq(lo))/(hi-lo)
        start=sq(lo)-lo*slope
        # Direct sector multiplication for the short two-form square.
        r=7
        power=Rat(2*comb(14,7)**2*comb(n,14),comb(n,7)**2)/sphere(m,8,8,m-16)
        norm=root(power,True)/2
        for price,j,eta in [(B[1],num(b,1,4,0),psi),(B[stride+2],1,h)]:
            rate=price*norm/eta
            M[j][j]-=rate*eta**2
            for idx,blend in enumerate(mix):
                if not blend:continue
                a=Rat(tang[idx],10**10)
                cost=rate*blend/sum(mix)
                M[1][1]+=cost*(2*a-1)
                charge=cost*a*a
                if extra:
                    M[-1][-1]-=charge
                    continue
                start0,slope0=start,slope
                if idx<4:
                    i0,i2,i3=[Rat(u,1000) for u in [[730,260,10],[600,380,20],[840,150,10],[900,95,5]][idx]]
                    l,r=[Rat(v,10**8) for v in region[0]]
                    w=[Rat(comb(n,8-k),comb(m,8)) for k in range(4)]
                    slope0=(w[0]-2*X*senses[0][0]/(l+r))/(w[1]*i0)
                    start0=(X**2-2*X*senses[0][0]*l*r/(l+r))/(w[1]*i0)
                    M[2][2]-=charge*3*w[2]/(i2*w[1])
                    M[3][3]-=charge*w[3]/(i3*w[1])
                M[0][0]-=charge*slope0
                for ii in range(len(S)//2):M[ii][ii]-=charge*start0
        if extra:
            for j in range(1,extra):
                p0,p1=tails[2*j-2:2*j]
                den=Rat((1+j)*(b-j),b)
                i=len(S)+j-1
                M[i][i]=p0+p1
                M[1][1]-=p0+p1/den
                M[-1][-1]-=p1/den*Rat(j,4*j+4)
            a1,a2,price=tails[-3:]
            M[-1][-1]+=a1-a2
            M[0][0]-=a1*slope
            M[1][1]+=a2
            for i in range(len(S)//2):M[i][i]-=a1*start
            # Evaluate the shifted test on each coordinate axis.
            delta,alpha,beta,Y,R0=[Rat(g,1000) for g in {4:(100,290,580,290,950),6:(242,370,960,355,1500)}[b]]
            unit=root(power/2,True)
            pair=Rat(4*comb(14,6)**2*comb(n,14),comb(n,6)*comb(n,8))/sphere(m,8,8,m-16)
            w=[Rat(comb(n,8-j),comb(m,8)) for j in range(3)]
            small=Rat(region[0][0],10**8)
            line=max(Rat(1,40),X-root(w[0]*lo,False))
            l1,h1=[Rat(j*j,10**16) for j in region[1]]
            def cost(i):
                tot=int(i<len(S)//2)
                U,V,W,Z=[int(k==i)for k in (0,1,2,N-1)]
                cap=(l1+h1)*V-l1*h1*tot
                sub=3*Y**2/R0*V-Y**3/R0*(tot+Z/R0)
                a=unit*(alpha*tot/2+(cap-sub)/alpha)
                a+=root(2/power,True)*delta**2*U/(2*alpha)
                a+=delta/alpha*small*(root(Rat(1,comb(b,2)),True)*V-root(Rat(1,comb(b,2)),False)*Z)
                a+=root(pair,True)*(beta**2*U+W)/(2*beta)+root(1/pair,True)*delta**2*tot/(2*beta)
                ip=(X*tot-w[0]/X*U-w[1]*Z/line)
                a+=delta/beta*ip*root(1/(comb(b,2)*w[2]),ip>0)
                return a
            other=cost(3)
            for i in [*range(len(S)//2),N-1]:
                M[i][i]-=price*(cost(i) if i<3 or i==N-1 else other)
        assert base<0
        cnt+=positive(M)
        hits+=1;empty+=1-mode
    assert not stack
    return hits,empty,cnt



from rangeparams66 import data as params
LIST=[[39,6,500,27352],[39,4,450,30195],[39,3,160,31525],[38,4,400,28785],[38,3,180,30116],[37,3,170,28760],[36,3,160,27340],[35,3,160,25950],[34,3,150,24560],[33,3,150,23170]]
def sectors():
    with gzip.open(Path(__file__).with_name('sectorsrange66.jsonl.gz')) as f:
        for key,data in zip(LIST,map(json.loads,f),strict=True):
            assert key==data[:4]
            print('replay sectors',*key,*replay(*data))
if __name__=='__main__':sectors()
