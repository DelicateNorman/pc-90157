"""Independent arithmetic, paired test, corruptions and the cap boundary."""
from checktail32 import trial, checkcap, reject
import verifyfront32 as V
import replayfront32 as W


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
    # Perturb an unrestricted coefficient by m-3600: invisible at the endpoint.
    u=data.copy()
    u[0]=[int(x) for x in (y[0]+V.P([-3600,1])).coeffs()]
    W.node(cut,3600,u)
    count+=reject(V.identity,cut,rows,list(map(V.P,u)))
    count+=reject(W.node,cut,3601,u)
    # Preserve cancellation and both limiting signs but violate positivity inside.
    factor=V.P([3603**2-2,-7206,1])
    assert factor(3600)>0 and factor(3603)<0 and factor(7200)>0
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
        print(r,'trial',sum(trial(r,m,r0,sizes,t) for m in (3600,3601,3603,10000,40000) for t,r0 in enumerate([rows,base])))
        x=list(zip(*(checkcap(r,m) for m in (3600,3601,3603,4225,9999,65536,10**5,10**7,10**10,10**20))))
        print('cap',list(map(sum,x)),'rejections',controls(r,3600,V.clear(rows),sizes,data))
