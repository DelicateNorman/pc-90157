"""Independent arithmetic, paired test, corruptions and the cap boundary."""
from fractions import Fraction as R
from math import comb as C,prod
from checkwindow30 import checkcap,reject
import verifytail30 as V
import replaytail30 as W


def trial(cut,m,rows,sizes,ordinary):
    q=(cut,15-cut,m-15)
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
    one=6+2*(15+cut)
    assert values[:one]==[0]*one and values[one]==1
    d=R(15*(m-14),m)
    p=R(210,m*(m-1))
    edge=R(49,10)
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


def modes(r,rows,sizes):
    old,prior=V.system(r)
    # A cubic group starts with a size-four Gram, size-two sandwich,
    # then four common size-three sandwiches.
    new=list(W.blocks(r,500,joint=True))
    before=list(W.blocks(r,500))
    i=sizes.index(4)+6
    if r<7:
        assert sizes[i]==3 and new[i+5][0]==3
        offset=5+sum(j*(j+1)//2 for j in sizes[:i])
        rows=rows[:offset]+rows[offset+6:]
        sizes=sizes[:i]+sizes[i+1:]
        new.pop(i+5)
    assert new==before and prior==sizes
    for a,b in zip(rows,old,strict=True):
        assert a.keys()==b.keys()
        assert all(a[k].a==b[k].a and a[k].b==b[k].b for k in a)


def controls(cut,lo,rows,sizes,data):
    y=list(map(V.P,data))
    neg=[-p for p in y]
    V.identity(cut,rows,neg)
    count=reject(V.signs,neg,sizes)
    count+=reject(W.coefficients,cut,[[-z for z in p] for p in data])
    count+=reject(V.identity,cut,rows,y[:-1])
    count+=reject(W.node,cut,lo,data[:-2]+[[0],data[-1]])
    one=6+2*(15+cut)
    for i in (0,3,5,one,one+1,one+6,one+10,one+11,one+13,one+14,len(y)-3,len(y)-5,len(y)-11,len(y)-29,len(y)-1):
        u=data.copy()
        u[i]=[1+int((u[i] or [0])[0]),*u[i][1:]]
        count+=reject(V.identity,cut,rows,list(map(V.P,u)))
        count+=reject(W.node,cut,lo,u)
    assert count==34
    # Perturb an unrestricted coefficient by m-500: invisible at the endpoint.
    u=data.copy()
    u[0]=[int(x) for x in (y[0]+V.P([-500,1])).coeffs()]
    W.node(cut,500,u)
    count+=reject(V.identity,cut,rows,list(map(V.P,u)))
    count+=reject(W.node,cut,501,u)
    # Preserve cancellation and both limiting signs but violate positivity inside.
    factor=V.P([503**2-2,-1006,1])
    assert factor(500)>0 and factor(503)<0 and factor(1000)>0
    wrong=[p*factor for p in y]
    V.identity(cut,rows,wrong)
    count+=reject(V.signs,wrong,sizes)
    count+=reject(W.coefficients,cut,[[int(x) for x in p.coeffs()] for p in wrong])
    return count


if __name__=='__main__':
    if not __debug__:raise RuntimeError("enable assertions")
    for r,data in V.data():
        rows,sizes=V.system(r,joint=True)
        modes(r,rows,sizes)
        base,_=V.system(r,True,joint=True)
        print(r,'trial',sum(trial(r,m,r0,sizes,t) for m in (500,501,503,1025,5000) for t,r0 in enumerate([rows,base])))
        x=list(zip(*(checkcap(r,m) for m in (121,122,123,145,151,177,250,351,447,499,500,501,1000,10000,10**6,10**20))))
        print('cap',list(map(sum,x)),'rejections',controls(r,500,V.clear(rows),sizes,data))
