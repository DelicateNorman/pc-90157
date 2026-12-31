"""Adversarial checks on the certificates and on the final branch test."""
from copy import deepcopy
from math import comb, factorial
from pathlib import Path
import json
import records, prefix, bridge, recompute
from prefix import Y,Q,J,P,eta,v,u

count=0
def reject(test,*args):
    global count
    try:
        test(*args)
    except AssertionError:
        count+=1
        return
    raise RuntimeError(f'accepted alteration {count}')

def identities():
    f=Q(comb(18,9)*comb(27,9),comb(36,9))
    assert f==Q(60928725,25172)==Q(comb(27,18)*comb(27,18),comb(36,18))
    def pair(j):
        out=Q(1,factorial(36))
        for a in j:out*=Q(factorial(36-a),factorial(a))
        return out
    assert pair(J)==f
    for i in range(3):
        for k in range(3):
            if i==k:continue
            for q in range(1,7):
                w=list(J);w[i]-=q;w[k]+=q
                l,m,n=sorted(w)
                assert v.prefix_move(J,i,k,q)==(i!=2)==((l+m,l)<(18,9))
                assert pair(w)/f==Q(comb(J[i],q)*comb(36-J[i]+q,q),
                                    comb(J[k]+q,q)*comb(36-J[k],q))
    for n in (19,37):
        assert bridge.odd(n)==recompute.odd_trace(n)
    for a,b in ((18,18),(18,36)):
        alpha,t,k,nu,T,N,sigma=map(Q,v.factors(a,b))
        assert (alpha,nu,t,T,N,sigma)==recompute.lift(a,b)
    print('trial, permutations, moves, odd bounds and lift coefficients agree')

def run():
    identities()
    tree=json.loads(Path('tree8-504.json').read_text())
    wrong=deepcopy(tree)
    wrong[0]=4
    reject(v.boxes,wrong,J,eta,P)
    reject(u.treecheck,wrong,J,eta,P)
    for fun in (v.branches,u.sector):
        bad=json.loads(Path('deep8/p8d1.json').read_text())
        bad[0][1]=0
        reject(fun,8,1,bad)
    reject(v.cap,36,27,Q(502,1000),Q(6))
    for side in ('v','u'):
        for index in (6,122,933,955):
            data=deepcopy(Y)
            data[4][index]=0
            reject(records.audit,side,6,data)
        for key in (0,1,2,3):
            data=deepcopy(Y)
            if key==0:data[0][1]+=1
            if key==1:data[1][0][0]+=1
            if key==2:data[2]=0
            if key==3:data[3][0]=data[3][1]
            reject(records.audit,side,6,data)
        data=deepcopy(Y)
        data[4][122]+=1
        reject(records.audit,side,6,data)
        # The first diagonal of the final six by six block.
        data=deepcopy(Y)
        data[4][934]=-1
        reject(records.audit,side,6,data)
    bands=list(recompute.BANDS)
    bridge.coverage(bands)
    reject(bridge.coverage,bands[:-1])
    reject(bridge.coverage,[1]+bands[1:])
    reject(bridge.coverage,bands[:2]+bands[1:2]+bands[3:])
    reject(bridge.strict,Q(1),Q(1))
    reject(bridge.strict,Q(222),Q(223))
    lo,hi=Q(7273,1000),Q(7276,1000)
    floor=bridge.floor(lo,hi,False)
    target=recompute.required(lo,hi,False,recompute.multipliers())
    bridge.strict(floor,target)
    reject(bridge.strict,floor,target+Q(2,5))
    assert count==31
    print('rejected',count,'alterations and false inequalities')

if __name__=='__main__':run()
