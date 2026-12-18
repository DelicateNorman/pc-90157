"""Independent arithmetic, paired test, corruptions and the cap boundary."""
from fractions import Fraction as R
from math import comb as C,prod
from decimal import Decimal as D,localcontext
from pathlib import Path
import gzip
import json
import verifycomplete28 as V
import replaycomplete28 as W


def trial(cut,m,rows,sizes,ordinary):
    q=(cut,14-cut,m-14)
    # Paired split spectrum, primitive degree u=h-2t with t full pairs.
    def eig(r,k,t):
        u=k-2*t
        if r<u+t or m-r<t:return R(0)
        return R(C(m-u,r-u-t)*C(m-r+t,t)**2,C(m-u,t)*C(m,r))
    def dim(u):return C(2*m,u)-(C(2*m,u-2) if u>1 else 0)
    def mixed(i,j,k):
        for a in (i,j):
            assert sum(dim(k-2*t)*eig(q[a],k,t) for t in range(k//2+1))==C(2*q[a],k)
        return sum(dim(k-2*t)*eig(q[i],k,t)*eig(q[j],k,t) for t in range(k//2+1))
    def cub(i,t):
        return eig(q[i-1],2,t) if i<4 else R(q[i-4],m)
    def coord(key):
        if not key:return R(1)
        if len(key)==3:return mixed(*key)
        return sum(dim(2-2*t)*prod(cub(i,t) for i in key[1:]) for t in (0,1))

    def eval0(p):return R(int(p.a(m)),int(p.b(m)))
    x={k:coord(k) for k in set().union(*rows)}
    values=[sum(eval0(a)*x[k] for k,a in row.items()) for row in rows]
    one=25 if cut==7 else 6+2*(14+cut)
    assert values[:one]==[0]*one and values[one]==1
    d=R(14*(m-13),m)
    p=R(182,m*(m-1))
    edge=R(4) if cut==7 else R(23,5)
    g=lambda z:(z-p)**2*(z-edge)
    if not ordinary:
        assert values[-1]==g(d-R(330,m*m))-g(d)<0
        return len(values)
    assert values[-1]==0
    off=4 if cut==7 else 5
    for n in sizes:
        M=[[R(0)]*n for _ in range(n)]
        for i in range(n):
            for j in range(i+1):
                M[i][j]=M[j][i]=values[off]/(1+(i!=j))
                off+=1
        for i in range(n):
            a=M[i][i]
            assert a>=0
            if not a:assert not any(M[i][i:])
            else:
                for j in range(i+1,n):
                    for k in range(i+1,n):
                        M[j][k]-=M[j][i]*M[i][k]/a
    assert len(values)==off==V.cases[cut][1]
    return off


def checkcap(cut,m):
    # Direct characteristic polynomial and unsquared inequalities.
    with localcontext() as ctx:
        ctx.prec=110
        s=1-D(11)/(2*m)
        a=1-D(15)/m
        j=(cut,14-cut,m-14)
        o=[D(q)/(m-q) for q in j]
        p=[D(C(q,2))/C(m-q,2) for q in j]
        assert s>(1+(1-8*prod(o)).sqrt())/2
        A=sum(x*p[i-1] for i,x in enumerate(p))
        B=2*prod(p)
        root=D(2)
        for _ in range(32):root-=(root**3-A*root-B)/(3*root**2-A)
        assert abs(root**3-A*root-B)<D('1e-92') and root<s
        v=(o[0]*o[1]).sqrt()
        assert a+2*((a-v)/(1-v)).sqrt()>3*s/(2-s)
        c=D(14)*(m-13)/m
        d=c-D(330)/m**2
        L=(m*(c-1+a*a)/d).sqrt()
        t=min((14*(14-d)/13).sqrt(),L/2)
        assert L*t-t*t+(14-d)/13<d
    d=R(14*(m-13)*m-330,m*m)
    x=R(23,5)
    a=1
    b=R(0)
    f=R(1)
    for i in range(2,15):
        a+=f
        b+=f*R(28-2*i,i)
        f*=1-R(2*i+2,i*(m-13+i))
    for s in range(2,int(378/x)+1):
        u=R(1,4)/(d-1)+R(s-1,4)/(x-1)
        assert a+(b+R(26*(s-1),s))*u<d+(s-1)*x
    return 4,int(378/x)-1


def reject(fn,*args):
    try:fn(*args)
    except AssertionError:return 1
    raise AssertionError('accepted a corrupted test')


def controls(cut,lo,rows,sizes,data):
    y=list(map(V.P,data))
    neg=[-p for p in y]
    V.identity(cut,rows,neg)
    count=reject(V.signs,neg,sizes,lo)
    count+=reject(W.coefficients,cut,[[-z for z in p] for p in data])
    count+=reject(V.identity,cut,rows,y[:-1])
    count+=reject(W.node,cut,lo,data[:-2]+[[0],data[-1]])
    one=25 if cut==7 else 6+2*(14+cut)
    for i in (0,3,5,one,one+1,one+6,one+10,one+11,one+13,one+14,len(y)-3,len(y)-5,len(y)-11,len(y)-29,len(y)-1):
        u=data.copy()
        u[i]=[1+int((u[i] or [0])[0]),*u[i][1:]]
        count+=reject(V.identity,cut,rows,list(map(V.P,u)))
        count+=reject(W.node,cut,lo,u)
    assert count==34
    if cut==7:
        # Suppress the short-to-long purity conversion in one equation.
        u=data.copy()
        N=max(len(u[0]),len(u[-1]))
        def at(p,i):return p[i] if i<len(p) else 0
        u[0]=[at(u[0],i)+300*at(u[-1],i) for i in range(N)]
        count+=reject(W.node,cut,lo,u)
        count+=reject(V.identity,cut,rows,list(map(V.P,u)))
    return count


def cube():
    # Unnormalized X, Y=*X^2 on 44 orbitals. Compute T_h(X,Y)
    # directly by contracting matching h-subsets onto the two leftover lists.
    U=(1<<44)-1
    def sign(a,b):
        s=0
        while a:
            i=a&-a
            s+=(b&(i-1)).bit_count()
            a-=i
        return (-1)**s
    def product(x,y):
        t={}
        for a,u in x.items():
            for b,v in y.items():
                if not a&b:t[a|b]=t.get(a|b,0)+u*v*sign(a,b)
        return t
    def norm(t):
        return int(sum((z.conjugate()*z).real for z in t.values()))
    def trace(x,y,h):
        t={}
        for a,u in x.items():
            assert a.bit_count()==14
            for c in ([0] if h==14 else [1<<i for i in range(44) if a>>i&1]):
                common=a^c
                for b,v in y.items():
                    if b&common==common:
                        e=b^common
                        t[c,e]=t.get((c,e),0)+sign(common,c)*sign(common,e)*u.conjugate()*v
        return norm(t)
    A=(1<<14)-1
    x={A:2,A<<14:1+2j,A<<28:-2+1j,A<<30:1j,
       A^1^(1<<14):3j,(A<<14)^1^(1<<14):1-1j}
    x2=product(x,x)
    y={U^a:v.conjugate()*sign(a,U^a) for a,v in x2.items()}
    q=norm(product(x,x2))
    assert q>0 and trace(x,y,14)==q and 9*trace(x,y,13)==42*q
    print('unnormalized cube',q,'traces',trace(x,y,13),trace(x,y,14))


def main():
    cube()
    with gzip.open(Path(__file__).with_name('complete28.json.gz'),'rt') as f:data=json.load(f)
    for cut,y in zip((4,5,6,7),data,strict=True):
        lo=V.cases[cut][0]
        pts=(lo,lo+1,500,1500,5000,23000,10**6,10**10)
        result=[checkcap(cut,m) for m in pts]
        print(cut,tuple(map(sum,zip(*result))),'decimal checks and spectral counts')
        for ordinary in (False,True):
            rows,sizes=V.system(cut,ordinary)
            print(sum(trial(cut,m,rows,sizes,ordinary) for m in pts[:4]),
                  'paired entries; ordinary caps',ordinary)
            if not ordinary:print(controls(cut,lo,V.clear(rows),sizes,y),'corruptions rejected')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    main()
