"""Check occupation prices, normalizations, examples, coverage and corruptions."""
from decimal import localcontext
from fractions import Fraction as Q
from copy import deepcopy
from checkedges30 import gaps, reject, moves, prod, C, R
from checkinner30 import tangent_sign
import verifyjoint30 as V
import replayjoint30 as A


def trial(r,m,edge,xi):
    q=(r,15-r,m-15)
    # Paired split spectrum, primitive degree u=h-2t with t full pairs.
    def eig(r,k,t):
        u=k-2*t
        if r<u+t or m-r<t:return R(0)
        return R(C(m-u,r-u-t)*C(m-r+t,t)**2,C(m-u,t)*C(m,r))
    def dim(u):return C(2*m,u)-(C(2*m,u-2) if u>1 else 0)
    def mixed(i,j,k):
        if i==j==2 and m>30:
            return sum(dim(k-2*t)*eig(15,k,t)**2 for t in range(k//2+1))
        for a in (i,j):
            assert sum(dim(k-2*t)*eig(q[a],k,t) for t in range(k//2+1))==C(2*q[a],k)
        return sum(dim(k-2*t)*eig(q[i],k,t)*eig(q[j],k,t) for t in range(k//2+1))
    def cub(i,t):
        return eig(q[i-1],2,t) if i<4 else R(q[i-4],m)
    def coord(key):
        if not key:return R(1)
        if len(key)==3:return mixed(*key)
        return sum(dim(2-2*t)*prod(cub(i,t) for i in key[1:]) for t in (0,1))
    caps=[R((r+1)*(m-r),m) for r in (*q,*(m-u for u in q))]
    hu=sum(caps[3:])*R(10000,3) if xi else 0
    rows,sizes=V.system(r,m,R(edge,10),caps,hu,R(xi,100),0)
    x={k:coord(k) for k in set().union(*rows)}
    res=[sum(x[k]*a for k,a in row.items()) for row in rows]
    off=5
    assert res[:off+2]==[0]*(off+1)+[1]
    for n in sizes:
        M=[[R(0)]*n for _ in range(n)]
        for i in range(n):
            for j in range(i+1):
                M[i][j]=M[j][i]=res[off]/(1+(i!=j))
                off+=1
        for i in range(n):
            p=M[i][i]
            assert p>=0
            if not p:assert not any(M[i][i:])
            else:
                for j in range(i+1,n):
                    for k in range(i+1,n):
                        M[j][k]-=M[j][i]*M[i][k]/p
    assert off==len(rows)
    return len(rows)

def outside(m):
    count=0
    j=m-15
    for d in range(m):
        # Two-block one-body perturbations: equality in the squared price.
        for step in (0,1,5):
            a=R(step*(m-d),50*m)
            u=R(j,m)+a
            v=R(j,m)-a*d/(m-d)
            assert 0<=v<=u<=1
            assert 2*d*u+2*(m-d)*v==2*j
            purity=2*d*u*u+2*(m-d)*v*v-R(2*j*j,m)
            assert (2*d*(u-R(j,m)))**2==purity*R(2*d*(m-d),m)
            assert purity==2*d*(1-u)**2+2*(m-d)*(1-v)**2-R(450,m)
            count+=1
    return count


def support_tests(m,r,H):
    # Test the rational supports against the unsquared direct bound
    # by squaring a nonnegative right side, including endpoint limits.
    tau=1-R(2,m-r+1)
    q=lambda y:y*(1-y)/(tau+(1-tau)*y)
    def sq(y,t):
        a=q(y)+2*q((1-y)/2)
        return t*(1+3*tau*t)*a/((1+tau*(6*t-1))*a+(3*t-1)**2)
    count=0
    for a in range(12,36):
        p=R(a,36)
        v,z=V.direction_pair(p,tau,H)
        for b in (a, (a+36)//2, 36):
            y=R(b,36)
            rhs=v-z*(y-p)
            assert rhs>=0 and rhs*rhs>=sq(y,H)>=sq(y,H+1)
            count+=1
    # Concentrating both occupied orbitals in one slot gives Q=0.
    assert q(0)==q(1)==0
    # Paired powers are eigenvectors in the equally weighted direction.
    ks=(r,15-r,m-15)
    vals=[R(k*(m+1-k),m) for k in ks]
    t=sum(vals)/3
    Q0=sum(q(R(k,m)) for k in ks)
    assert R(1,m)*(1+tau*(6*t-1)+(3*t-1)**2/Q0)<=1+3*tau*t
    for k,b in zip(ks,vals):
        p=R(k,m)
        # c=b/sqrt(m), r=1/sqrt(m), z=p for paired powers.
        assert (b-p)**2/(1-p)+tau*b*b/p <= (m-1)*p+tau*b*m
    return count+4


def damage(rec):
    count=0
    for method in (V.check,A.replay):
        idx=next((i for i,p in enumerate(rec[7]) if p[-1]>0),None)
        for p in [9,11]+([13] if rec[13] else [])+([7] if idx is not None else [])+([12,15,8] if rec[5] else []):
            z=deepcopy(rec)
            if p==11:z[11][-1]+=1
            elif p==7:z[7][idx][-1]=-1
            elif p==12:z[12]=[None]
            elif p==8:z[8][-1][-1][-1]=0
            else:z[p]+=1
            count+=reject(method,z)
        if rec[5]:
            # Removing the final prefix or underpricing the slot-2
            # vacuum sector must be caught by both enumerations.
            for remove in (False,True):
                z=deepcopy(rec)
                if remove:z[7].pop()
                else:z[7][-1][2]=-10**15
                count+=reject(method,z)
    return count


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    data=V.records()
    count=0
    for method in (V.cover,A.coverage):
        method(data)
        for i,rec in enumerate(data):
            count+=reject(method,data[:i]+data[i+1:])
            for p in (13,14):
                z=deepcopy(data)
                z[i][p]+=1 if p==13 else -1
                count+=reject(method,z)
    print('gap and missing-interval rejections',count)
    print('Cauchy boundary and complement checks',sum(map(outside,V.INTERVALS)))
    print('occupation supports and paired examples',
          sum(support_tests(t[1],t[0],R(t[5],10000)) for t in data if t[5]))
    with localcontext() as ctx:
        ctx.prec=95
        trials=moves_checked=tests=0
        for rec in data:
            r,m,e,v,w,h,*_=rec
            checks=list(gaps(r,15-r,m-15,v,w))
            assert min(checks)>0
            tests+=len(checks)
            caps=[R(x,y) for x,y in w]
            trials+=trial(r,m,e,rec[-1])
            moves_checked+=moves(r,m,e,caps,h)
            if h:tangent_sign((r,15-r,m-15))
            count+=damage(rec)
        print('paired rows, determinant checks, cap differences, total corruptions',
              trials,moves_checked,tests,count)
        print('tangent signs and all common levels checked')
