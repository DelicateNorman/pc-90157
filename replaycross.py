"""Independent inversion, string projectors and formal polynomial check."""
import json
from pathlib import Path
from itertools import combinations_with_replacement as pairs
from math import comb, factorial, isqrt
from fractions import Fraction as Q
from sympy import Matrix, Rational as R, Poly, symbols, expand
from functools import cache

if not __debug__:
    raise RuntimeError("run with assertions enabled")


def trial(*ds):
    m=sum(ds)//2
    v=R(1,factorial(m))
    for d in ds:v*=R(factorial(m-d//2),factorial(d//2))
    return v


LIMITS={
    (10,22,22): 6025,
    (12,14,28): 6077,
    (12,16,26): 6142,
    (12,18,24): 6180,
    (12,20,22): 6206,
    (14,14,26): 6148,
    (14,16,24): 6199,
    (14,18,22): 6224,
    (14,20,20): 6237,
    (16,16,22): 6230,
    (16,18,20): 6249,
}

def weighted_bound(*ds):
    s=sorted(d//2 for d in ds)
    v=R(101,100) if s==[8,9,10] else R(1003,1000) if s==[5,11,11] else 1
    return v*trial(*ds)


def unpack(rows):
    w={}
    for *name,v in rows:
        if isinstance(v,list):
            n=(isqrt(1+8*len(v))-1)//2
            A=Matrix.zeros(n)
            for (i,j),a in zip(pairs(range(n),2),v,strict=True):
                A[i,j]=A[j,i]=a
            assert all(A[:k,:k].det(method='bareiss')>0 for k in range(1,n+1))
            v=A
        elif name[0] not in ('one','f','zero'):assert v>0
        w[tuple(name)]=v
    return w



def polynomial(w,raw,ds,slots,tangent):
    N=sum(ds)
    bound=trial if tangent or (ds==[10,22,22] and ('mean',) in w) else weighted_bound
    n=len(slots)
    x=symbols('x:'+str(2*n))
    t=x[0]
    u=dict(zip(slots,x[1:1+n]))
    if n==3:
        h=dict(zip(slots,(*x[4:],t-x[4]-x[5])))
    else:
        h={slots[0]:x[3],slots[1]:(t-ds.count(slots[0])*x[3])/ds.count(slots[1])}
    dc,uc=[dict(zip(ds,[R(j,1000) for j in col])) for col in (raw[4:7],raw[7:])]
    X=Matrix(x)
    p=0
    for b in slots:
        d=t-2*h[b]+u[b]
        B=(w['inv',b,2][2:,2:]*d + w['pos',b,2]*u[b]
           + w['us',b]*((1+(N-b)//2)*h[b]-u[b])
           + w['ds',b]*((1+b//2)*(t-h[b])-d)+w['dc',b]*(dc[b]*t-d)
           + w['uc',b]*(uc[b]*t-u[b]))
        for a in slots:
            if a!=b or ds.count(a)>1:
                K=(a-2,b+2,N-b-a)
                B+=w['move',b,a]*(bound(*K)*d/bound(*ds)-u[a])
        p+=(X.T*B*X)[0]
        if ('lost',b) in w:
            assert b==14 and N==46
            H=R(661,125) if ds==[14,14,18] else R(1337,250)
            eta=R(47,100)
            p+=w['lost',b]*((d-eta*t)**2*(3*t-d)+(H-eta)**2*(H-3)*t**3/comb(N,2))
    if ('mean',) in w:
        assert N in (48,50,52,54)
        d=sum(t-2*h[b]+u[b] for b in ds)/3
        if N==48:cap,xi=R(279,50),R(5,2)
        elif N==50:
            caps={(12,14,24):5710,(12,16,22):5760,(12,18,20):5780,
                  (14,14,22):5755,(14,16,20):5800,(14,18,18):5810,(16,16,18):5810}
            cap,xi=R(caps[tuple(ds)],1000),R(51,20)
        elif tangent:cap,xi=R(6115,1000),R(27,10)
        elif N==54:cap,xi=R(LIMITS[tuple(ds)],1000),R(53,20)
        else:
            caps={(12,14,26):5901,(12,16,24):5952,(12,18,22):5984,(12,20,20):5997,
                  (14,14,24):5957,(14,16,22):6002,(14,18,20):6020,(16,16,20):6025}
            cap,xi=R(caps[tuple(ds)],1000),R(13,5)
        p+=(X.T*w['mean',]*X)[0]*(cap*t-d)
        for key,coeff in w.items():
            if key[0]=='tail':
                eta=R(key[1],1000)
                p+=coeff*((d-eta*t)**2*(xi*t-d)+(cap-eta)**2*(cap-xi)*t**3/comb(N,2))
    p=Poly(expand(p),*x)
    q,r=p.div(Poly(t,*x))
    assert r.is_zero
    return Matrix(2*n,2*n,lambda i,j:q.coeff_monomial(x[i]*x[j])/(1 if i==j else 2))


@cache
def split(N,p,q,l):
    # Reconstruct traces from the chain of transfer norms.
    v=[]
    for i in range(p+1):
        u=comb(q-l,i)*comb(p+i-l,i)
        v.append((-1)**i*(u-sum((-1)**k*comb(q-k,i-k)*v[k] for k in range(i))))
    # Project straight to the kernel using divided raises and lowers.
    def primitive(i):
        return sum(R((-1)**j*comb(p-i+j,j)*comb(q-i+j,j),comb(N+1-2*i+j,j))*v[i-j]
                   for j in range(i+1))
    return v,[primitive(i) for i in range(min(p,N-q)+1)]

def replay(ks,raw,w,*,tangent=False):
    if tangent:assert ks==(8,9,10)
    ds=[2*k for k in ks]
    N=sum(ds)
    bound=trial if tangent or (ds==[10,22,22] and ('mean',) in w) else weighted_bound
    slots=sorted(set(ds))
    n=len(slots)
    f=trial(*ds)
    target=bound(*ds)
    poly=polynomial(w,raw,ds,slots,tangent)
    scores={}
    for tag in [None]+[(p,q,j) for p,q in pairs(slots,2)
                       for j in range(p+1) if (p!=q or not j%2) and p+q-j<=N]:
        p,q,l=tag or (0,0,0)
        c=int(tag is None)
        v,m=split(N,p,q,l)
        def T(i,j,r):return v[r] if sorted((i,j))==[p,q] else 0
        def M(i,j,r):return m[r] if sorted((i,j))==[p,q] else 0
        def S(i,j,r):
            return sum((-1)**k*comb(j-k,r)*T(i,j,k) for k in range(min(i,j)+1))
        def Z(i,j,r):
            x=i if i>0 else N+i
            y=j if j>0 else N+j
            return sum(R(comb(x-h,r-h)*comb(y-h,r-h),comb(N-2*h,r-h))
                       *M(abs(i),abs(j),h)*((-1)**h if i*j<0 else 1)
                       for h in range(min(r,x,y,N-x,N-y)+1))
        def top(a,b,r):
            z=0
            if p==a and q==b and l<=r:
                z=(-1)**l*comb(a+b-r-l,r-l)*comb(a+b-2*r,a-r)
            return Matrix([[S(b,a,r),z],[z,S(a,b,r)]])
        F=S(*ds[:2],0)
        score=w['F',]*(F-target*c)
        for (op,*args),a0 in w.items():
            if op=='one':
                b,=args
                score+=a0*(sum(T(i,b,1) for i in ds)-b*c)
            if op=='f':score+=a0*(S(*args,0)-F)
            if op=='tr':
                a,b,r,i=args
                dest=(a-r,b+r,N-a-b)
                score+=a0*f*(bound(*dest)*Z(-b,i,r)/target-T(a,i,r))
            if op=='zero':
                a,=args
                assert ds[:2]==[a,a] and ds[2]>a
                score+=a0*(T(a,ds[2],a-1)-R(a,3)*T(a,ds[2],a))
            if op=='trans':
                a,b,r=args
                score+=a0*sum((-1)**j*R(comb(r+j,j)**2,comb(N+1-a-b+2*r+j,j))*T(a,b,r+j)
                              for j in range(a-r+1))
            if op=='M':
                r,=args
                active=[i for i in slots if r<=i<=N-r]
                score+=sum(a0[i,j]*M(a,b,r) for i,a in enumerate(active)
                           for j,b in enumerate(active))
        # Two-body Gram from scalar and primitive parts, with scalar offsets
        # using norm one instead of the sum of each block.
        mass=Matrix([comb(N,2)]+[comb(i,2) for i in slots]+[R((N-1)*i,2) for i in slots[:-1]])
        G=c*mass*mass.T/comb(N,2)
        for i,a in enumerate(slots+slots[:-1],1):
            for j,b in enumerate(slots+slots[:-1],1):
                G[i,j]+=R((a-1 if i<=n else (N-2)//2)*(b-1 if j<=n else (N-2)//2),N-2)*M(a,b,1)
                if max(i,j)<=n:G[i,j]+=M(a,b,2)
        score+=(G*poly).trace()
        if ('res',435) in w:
            # Reconstruct the second moment using all nine hole overlaps.
            H=R(6115,1000) if tangent else R(LIMITS[tuple(ds)],1000)
            eta=R(87,200)
            xi=R(27,10) if tangent else R(53,20)
            a=R(1,3)
            h0=comb(N,2)*c
            h1=R(sum(comb(N-i,2) for i in ds)*c,3)
            h2=sum(Z(-i,-j,2)+(c-M(i,j,0))*R(comb(N-i,2)*comb(N-j,2),comb(N,2))
                   for i in ds for j in ds)*R(1,9)
            # The main expansion has already eliminated the sum of the
            # occupations. For the hole expansion subtract that exact
            # linear combination of the one-body equalities, in the
            # normalized (primitive) block coordinates used here.
            h2-=sum((N-2*j)*M(i,j,1) for i in ds for j in ds)*R(1,9)
            ubar=Matrix([1]+[ds.count(j) for j in slots]+[0]*(n-1))/3
            assert h2==(ubar.T*G*ubar)[0]
            # Coefficients of the polynomial minorant with a correction
            # bounded using the total excess over xi.
            u2=a**2/(eta**2*xi)
            u1=1-(a/eta)**2-2*eta*u2
            u0=-2*a+2*a**2/eta+eta**2*u2
            error=(a/eta-a/H)**2*H*(H-xi)/xi
            score-=w['res',435]*(u0*h0+u1*h1+u2*h2-error*c)
        for b in slots:
            rest=ds.copy();rest.remove(b)
            a,h=rest
            vec=Matrix([comb(a,2),comb(h,2)])
            U=top(a,h,2)/target-(F/target-c)*vec*vec.T/comb(N-b,2)
            if ('res',435) in w:
                score+=w['res',435]*ds.count(b)*sum(U)/12
            B=w['inv',b,2]
            score+=(B[:2,:2]*U).trace()
            score+=2*(B[:2,2:]*G[:,[slots.index(a)+1,slots.index(h)+1]]).trace()
            for r in (4,6,8):
                if ('P',b,r) not in w:continue
                u=Matrix([comb(a,r),comb(h,r),comb(N-b,r)])
                A=F*u*u.T/u[2]
                A[:2,:2]=top(a,h,r)
                ids=[a,h,-b]
                dest=(b,r,N-r-b)
                A=bound(*dest)*A/target-Matrix([[Z(i,j,r) for j in ids] for i in ids])
                score+=(A*w['P',b,r]).trace()
        scores[tag]=Q(score)
    return scores

def run(ks,raw,cert,*,tangent=False):
    from verifycross import verify
    y=replay(ks,raw,unpack(cert),tangent=tangent)
    r,z,values,maxima=verify(ks,raw,cert,tangent=tangent)
    assert set(y)==set(values)|{None}
    shift=0
    for b,mx in maxima.items():
        diffs={y[t]-v for t,v in values.items() if t[:2]==b}
        assert len(diffs)==1,(ks,b,diffs)
        shift+=diffs.pop()
    assert y[None]+shift+sum(maxima.values())==r
    return len(cert),len(z),len(values)


def check(m,data):
    cases=[s for s in pairs3(m)]
    counts=[]
    for ks in cases:
        counts.append(run(ks,*data['-'.join(map(str,ks))]))
    print(m,len(cases),*[sum(s) for s in zip(*counts)],flush=True)


def pairs3(m):
    from itertools import combinations_with_replacement
    for a,b,c in combinations_with_replacement(range(2,m),3):
        if a+b+c==m and b>2 and a<c:yield a,b,c


if __name__=='__main__':
    data=json.loads(Path(__file__).with_name('cross42.json').read_text())
    for m in range(15,22):check(m,data)
