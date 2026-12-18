"""Independent arithmetic, paired test, corruptions and the cap boundary."""
from fractions import Fraction as R
from math import comb as C,prod
from decimal import Decimal as D,localcontext
import verifytail32 as V
import replaytail32 as W


def trial(cut,m,rows,sizes,ordinary):
    q=(cut,16-cut,m-16)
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
    one=6+2*(16+cut)
    assert values[:one]==[0]*one and values[one]==1
    d=R(16*(m-15),m)
    p=R(240,m*(m-1))
    edge=R(27,10)
    g=lambda z:(z-p)**2*(z-edge)
    if not ordinary:
        assert values[-1]==g(d-R(330,m*m))-g(d)<0
        return len(values)
    assert values[-1]==0
    off=5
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
    assert len(values)==off==V.cases[cut][0]
    return off


def checkcap(cut,m):
    # Direct characteristic polynomial and unsquared inequalities.
    with localcontext() as ctx:
        ctx.prec=110
        s=1-D(11)/(2*m)
        a=1-D(14)/m
        j=(cut,16-cut,m-16)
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
        c=D(16)*(m-15)/m
        d=c-D(330)/m**2
        L=(m*(c-1+a*a)/d).sqrt()
        t=min((16*(16-d)/15).sqrt(),L/2)
        assert L*t-t*t+(16-d)/15<d
    d=R(16*(m-15)*m-330,m*m)
    x=R(5)
    a=1
    b=R(0)
    f=R(1)
    for i in range(2,17):
        a+=f
        b+=f*R(32-2*i,i)
        f*=1-R(2*i+2,i*(m-15+i))
    for s in range(2,int(496/x)+1):
        u=R(1,4)/(d-1)+R(s-1,4)/(x-1)
        assert a+(b+R(30*(s-1),s))*u<d+(s-1)*x
    return 4,int(496/x)-1


def reject(fn,*args):
    try:fn(*args)
    except AssertionError:return 1
    raise AssertionError('accepted a corrupted test')


def controls(cut,lo,rows,sizes,data):
    y=list(map(V.P,data))
    neg=[-p for p in y]
    V.identity(cut,rows,neg)
    count=reject(V.signs,neg,sizes)
    count+=reject(W.coefficients,cut,[[-z for z in p] for p in data])
    count+=reject(V.identity,cut,rows,y[:-1])
    count+=reject(W.node,cut,lo,data[:-2]+[[0],data[-1]])
    one=6+2*(16+cut)
    for i in (0,3,5,one,one+1,one+6,one+10,one+11,one+13,one+14,len(y)-3,len(y)-5,len(y)-11,len(y)-29,len(y)-1):
        u=data.copy()
        u[i]=[1+int((u[i] or [0])[0]),*u[i][1:]]
        count+=reject(V.identity,cut,rows,list(map(V.P,u)))
        count+=reject(W.node,cut,lo,u)
    assert count==34
    # Perturb an unrestricted coefficient by m-40000: invisible at the endpoint.
    u=data.copy()
    u[0]=[int(x) for x in (y[0]+V.P([-40000,1])).coeffs()]
    W.node(cut,40000,u)
    count+=reject(V.identity,cut,rows,list(map(V.P,u)))
    count+=reject(W.node,cut,40001,u)
    # Preserve cancellation and both limiting signs but violate positivity inside.
    factor=V.P([40003**2-2,-80006,1])
    assert factor(40000)>0 and factor(40003)<0 and factor(80000)>0
    wrong=[p*factor for p in y]
    V.identity(cut,rows,wrong)
    count+=reject(V.signs,wrong,sizes)
    count+=reject(W.coefficients,cut,[[int(x) for x in p.coeffs()] for p in wrong])
    return count


if __name__=='__main__':
    if not __debug__:raise RuntimeError("enable assertions")
    for r,data in V.data():
        rows,sizes=V.system(r)
        base,_=V.system(r,True)
        print(r,'trial',sum(trial(r,m,r0,sizes,t) for m in (40000,40001,40003,65000,100000) for t,r0 in enumerate([rows,base])))
        x=list(zip(*(checkcap(r,m) for m in (40000,40001,40003,40150,50000,65536,10**5,10**7,10**10,10**20))))
        print('cap',list(map(sum,x)),'rejections',controls(r,40000,V.clear(rows),sizes,data))
