"""Independent arithmetic, paired test, corruptions and the cap boundary."""
from fractions import Fraction as R
from math import comb as C,prod
from decimal import Decimal as D,localcontext
import verifysplit32 as V
import replaysplit32 as W
from checktail32 import checkcap, reject


def trial(cut,m,rows,sizes,ordinary,branch):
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
    assert values[:one]==[0]*one and values[one]==(R(-1,100) if branch=='high' else 1)
    # In the high branch a paired input violates the extra premise.
    if branch=='high':values[one]=0
    d=R(16*(m-15),m)
    p=R(240,m*(m-1))
    edge=R(8,5) if branch=='low' else R(5)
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


def controls(cut,lo,rows,sizes,data,branch):
    y=list(map(V.P,data))
    neg=[-p for p in y]
    V.identity(cut,rows,neg)
    count=reject(V.signs,neg,sizes)
    count+=reject(W.coefficients,cut,[[-z for z in p] for p in data])
    count+=reject(V.identity,cut,rows,y[:-1])
    count+=reject(W.node,cut,lo,data[:-2]+[[0],data[-1]],branch)
    one=6+2*(16+cut)
    for i in (0,3,5,one,one+1,one+6,one+10,one+11,one+13,one+14,len(y)-3,len(y)-5,len(y)-11,len(y)-29,len(y)-1):
        u=data.copy()
        u[i]=[1+int((u[i] or [0])[0]),*u[i][1:]]
        count+=reject(V.identity,cut,rows,list(map(V.P,u)))
        count+=reject(W.node,cut,lo,u,branch)
    assert count==34
    # Perturb an unrestricted coefficient by m-350: invisible at the endpoint.
    u=data.copy()
    u[0]=[int(x) for x in (y[0]+V.P([-350,1])).coeffs()]
    W.node(cut,350,u,branch)
    count+=reject(V.identity,cut,rows,list(map(V.P,u)))
    count+=reject(W.node,cut,351,u,branch)
    # Preserve cancellation and both limiting signs but violate positivity inside.
    factor=V.P([668**2-2,-1336,1])
    assert factor(350)>0 and factor(668)<0 and factor(800)>0
    wrong=[p*factor for p in y]
    V.identity(cut,rows,wrong)
    count+=reject(V.signs,wrong,sizes)
    count+=reject(W.coefficients,cut,[[int(x) for x in p.coeffs()] for p in wrong])
    # Probe a different cutoff, changes to the branch, and the high-case purity row.
    old,_=V.prior(cut,edge=V.K(19,10),price=0)
    if branch=='high':
        old[one]=V.system(cut,branch)[0][one]
    count+=reject(V.identity,cut,V.clear(old),y)
    wrongbranch='low' if branch=='plain' else 'plain'
    count+=reject(W.node,cut,lo,data,wrongbranch)
    if cut==8:
        other,_=V.system(cut,'low' if branch=='high' else 'high')
        count+=reject(V.identity,cut,V.clear(other),y)
        count+=reject(W.node,cut,lo,data,'low' if branch=='high' else 'high')
        count+=reject(V.system,cut,'plain')
    if branch=='high':
        for bad in (R(0),R(1,101),R(-1,100)):
            count+=reject(W.node,cut,lo,data,branch,bad)
    return count


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    import splitmoment32 as P
    print("count rejections",reject(P.trial,1)+reject(P.trial,311))
    total=entries=0
    for r,branch,data in V.data():
        rows,sizes=V.system(r,branch)
        base,_=V.system(r,branch,True)
        n=sum(trial(r,m,r0,sizes,t,branch) for m in (350,351,668,799,800) for t,r0 in enumerate([rows,base]))
        x=list(zip(*(checkcap(r,m) for m in (350,351,364,407,487,605,668,737,799,800))))
        bad=controls(r,350,V.clear(rows),sizes,data,branch)
        print(r,branch,'trial',n,'cap',list(map(sum,x)),'rejections',bad)
        total+=bad
        entries+=n
    print('paired entries, corruptions including counts',entries,total+2)
