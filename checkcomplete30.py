"""Controls for weighted maxima and active pair and hole sectors."""
from decimal import localcontext
from fractions import Fraction as Q
from copy import deepcopy
from math import comb as C
from checkedges30 import gaps, reject, moves, R
from checkinner30 import tangent_sign
from checkjoint30 import trial, outside, support_tests
import verifycomplete30 as V
import replaycomplete30 as A


def sectors(m):
    # Paired-subset counts; omitting one pair from the full outside
    # determinant leaves d choices. Phases distinguish them except at
    # the two obvious coincidences of layer labels.
    total=0
    for d in range(m):
        n=m-d
        for j in (7,8,m-15):
            labels={0,d}
            if d:
                labels.update((1,d-1))
                assert len(labels)==min(4,d+1)
                for p in range(d):
                    # Moving this ordered pair to the front is even.
                    pair=(2*p,2*p+1)
                    rest=[i for i in range(2*d) if i not in pair]
                    assert sum(i>j for i in pair for j in rest)%2==0
                    assert ((1<<d)-1)^(1<<p)==sum(1<<i for i in range(d) if i!=p)
            assert C(m,j)==sum(C(d,t)*C(n,j-t) for t in range(min(d,j)+1))
            assert sum(C(d,t)*C(n,j-t) for t in labels if t<=j)<=C(m,j)
            # Directly count lowering and raising coefficients on each
            # primitive string, with occupation cutoff both ways.
            for b in range(n+1):
                for t in range(n-b+1):
                    q=b+2*t
                    out=2*j-q
                    if not 0<=out<=2*d:continue
                    a=n-b
                    rm=Q(C(a,t-1)*(a-t+1)**2,C(a,t)) if t else 0
                    ad=Q(C(a,t+1)*(t+1)**2,C(a,t))
                    assert rm-ad==q-n
                    assert rm==t*(a-t+1) and ad==(t+1)*(a-t)
                    assert rm>=max(0,q-n)
                    if b>0:
                        assert 4*rm<=q*(2*n+2-q)-(2*n+1 if b%2 else 4*n)
                    total+=1
    return total


def damage(rec):
    count=0
    for method in (V.check,A.replay):
        if rec[5]:
            # Keep prices nonnegative but delete an active contribution.
            # Select one positive price of each kind.
            for col in (5,6,7,8):
                i=max(range(rec[1]),key=lambda k:rec[7][k][col])
                if rec[7][i][col]>0:
                    z=deepcopy(rec)
                    z[7][i][col]=0
                    count+=reject(method,z)
            z=deepcopy(rec)
            z[6]=1
            count+=reject(method,z)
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
    print('sector counts and ladder checks',sum(map(sectors,V.INTERVALS)))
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
