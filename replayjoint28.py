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
    v=R(1,factorial(14))
    for d in ds:v*=R(factorial(14-d//2),factorial(d//2))
    return v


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
        elif name[0] not in ('one','f'):assert v>0
        w[tuple(name)]=v
    return w


slots = (6,10,12)
f = trial(*slots)


def polynomial(w):
    x=symbols('x:6')
    t=x[0]
    u=dict(zip(slots,x[1:4]))
    h=dict(zip(slots,(*x[4:],t-x[4]-x[5])))
    caps=dict(zip(slots,[R(n,1000) for n in (3143,3583,3673)]))
    X=Matrix(x)
    p=0
    for b in slots:
        d=t-2*h[b]+u[b]
        B=(w['inv',b,2][2:,2:]*d + w['pos',b,2]*u[b]
           + w['us',b]*((15-b//2)*h[b]-u[b])
           + w['ds',b]*((1+b//2)*(t-h[b])-d)+w['dc',b]*(caps[b]*t-d))
        for a in slots:
            if a!=b:B+=w['move',b,a]*(trial(b+2,a-2,28-b-a)*d/f-u[a])
        p+=(X.T*B*X)[0]
    p=Poly(expand(p),*x)
    q,r=p.div(Poly(t,*x))
    assert r.is_zero
    return Matrix(6,6,lambda i,j:q.coeff_monomial(x[i]*x[j])/(1 if i==j else 2))


@cache
def split(p,q,l):
    # Reconstruct traces from the chain of transfer norms.
    v=[]
    for i in range(p+1):
        u=comb(q-l,i)*comb(p+i-l,i)
        v.append((-1)**i*(u-sum((-1)**k*comb(q-k,i-k)*v[k] for k in range(i))))
    # Project straight to the kernel using divided raises and lowers.
    def primitive(i):
        return sum(R((-1)**j*comb(p-i+j,j)*comb(q-i+j,j),comb(29-2*i+j,j))*v[i-j]
                   for j in range(i+1))
    return v,[primitive(i) for i in range(p+1)]

def replay(w):
    poly=polynomial(w)
    scores={}
    for tag in [None]+[(p,q,j) for p,q in pairs(slots,2)
                       for j in range(p+1) if p!=q or not j%2]:
        p,q,l=tag or (0,0,0)
        c=int(tag is None)
        v,m=split(p,q,l)
        def T(i,j,r):return v[r] if sorted((i,j))==[p,q] else 0
        def M(i,j,r):return m[r] if sorted((i,j))==[p,q] else 0
        def S(i,j,r):
            return sum((-1)**k*comb(j-k,r)*T(i,j,k) for k in range(min(i,j)+1))
        def Z(i,j,r):
            x=i if i>0 else 28+i
            y=j if j>0 else 28+j
            return sum(R(comb(x-h,r-h)*comb(y-h,r-h),comb(28-2*h,r-h))
                       *M(abs(i),abs(j),h)*((-1)**h if i*j<0 else 1) for h in range(r+1))
        def top(a,b,r):
            z=0
            if p==a and q==b and l<=r:
                z=(-1)**l*comb(a+b-r-l,r-l)*comb(a+b-2*r,a-r)
            return Matrix([[S(b,a,r),z],[z,S(a,b,r)]])
        F=S(6,10,0)
        score=w['F',]*(F-f*c)
        for (op,*args),a0 in w.items():
            if op=='one':
                b,=args
                score+=a0*(sum(T(i,b,1) for i in slots)-b*c)
            if op=='f':score+=a0*(S(*args,0)-F)
            if op=='tr':
                a,b,r,i=args
                score+=a0*(trial(a-r,b+r,28-a-b)*Z(-b,i,r)-f*T(a,i,r))
            if op=='M':
                r,=args
                score+=sum(a0[i,j]*M(a,b,r) for i,a in enumerate(slots)
                           for j,b in enumerate(slots))
        # Two-body Gram from the scalar and primitive parts of each column.
        mass=Matrix([378,15,45,66,81,135])
        G=c*mass*mass.T/378
        for i,a in enumerate(slots+slots[:2],1):
            for j,b in enumerate(slots+slots[:2],1):
                G[i,j]+=R((a-1 if i<=3 else 13)*(b-1 if j<=3 else 13),26)*M(a,b,1)
                if max(i,j)<=3:G[i,j]+=M(a,b,2)
        score+=(G*poly).trace()

        for b in slots:
            a,h=[j for j in slots if j!=b]
            n=Matrix([comb(a,2),comb(h,2)])
            U=top(a,h,2)/f-(F/f-c)*n*n.T/comb(28-b,2)
            B=w['inv',b,2]
            score+=(B[:2,:2]*U).trace()
            score+=2*(B[:2,2:]*G[:,[slots.index(a)+1,slots.index(h)+1]]).trace()
            u=Matrix([comb(a,4),comb(h,4),comb(28-b,4)])
            A=F*u*u.T/u[2]
            A[:2,:2]=top(a,h,4)
            ids=[a,h,-b]
            A=trial(4,b,24-b)*A/f-Matrix([[Z(i,j,4) for j in ids] for i in ids])
            score+=(A*w['P',b,4]).trace()
        scores[tag]=Q(score)
    return scores


def run(cert):
    from verifyjoint28 import verify
    y=replay(unpack(cert))
    r,z,values,maxima=verify(cert)
    # Scalar terms in this computation use mass from the constant column;
    # normalized weights in each block allow a constant shift.
    shift=0
    for b,mx in maxima.items():
        diffs={y[t]-v for t,v in values.items() if t[:2]==b}
        assert len(diffs)==1,(b,diffs)
        shift+=diffs.pop()
    assert y[None]+shift+sum(maxima.values())==r
    print('Independent polynomial division, six block offsets and final result:',r)


if __name__=='__main__':
    run(json.loads(Path(__file__).with_name('joint28.json').read_text()))
