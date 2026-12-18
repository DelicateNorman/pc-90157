"""Independent arithmetic, paired test, corruptions and the cap boundary."""
from checktail32 import trial, checkcap, reject
import verifywindow32 as V
import replaywindow32 as W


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
    # Perturb an unrestricted coefficient by m-1600: invisible at the endpoint.
    u=data.copy()
    u[0]=[int(x) for x in (y[0]+V.P([-1600,1])).coeffs()]
    W.node(cut,1600,u)
    count+=reject(V.identity,cut,rows,list(map(V.P,u)))
    count+=reject(W.node,cut,1601,u)
    # Preserve cancellation and both limiting signs but violate positivity inside.
    factor=V.P([2262**2-2,-4524,1])
    assert factor(1600)>0 and factor(2262)<0 and factor(3600)>0
    wrong=[p*factor for p in y]
    V.identity(cut,rows,wrong)
    count+=reject(V.signs,wrong,sizes)
    count+=reject(W.coefficients,cut,[[int(x) for x in p.coeffs()] for p in wrong])
    return count


def partitions():
    import windowmoment32 as P
    m,M=1600,1720
    F=P.F
    a,b,p,q=box=F(31,2),P.d(M),F(4,5)-F(512,m),F(32)
    node=P.tree(m,M,box)
    P.audit(m,M,box,node)
    left,right=node[1]
    assert left[0][3]==right[0][2]
    e=F(1,1000000)
    h=left[0][3]
    assert p<h-e<h+e<q
    total=reject(P.audit,m,M,box,(box,(left,)))
    total+=reject(P.audit,m,M,box,(box,()))
    total+=reject(P.audit,m,M,box,(box,(right,left)))
    for x in (h-e,h+e,q+e):
        total+=reject(P.audit,m,M,box,(box,(((a,b,p,x),left[1]),right)))
    total+=reject(P.certificate,(1601,3600))
    total+=reject(P.certificate,(1600,3599))
    total+=reject(P.certificate,(1600,1600,3600))
    total+=reject(P.test,m,M,184)
    total+=reject(P.test,m,M,1)
    total+=reject(P.test,m,M,0,a,b+e,p,q)
    return total


if __name__=='__main__':
    if not __debug__:raise RuntimeError("enable assertions")
    print("range and partition rejections",partitions())
    for r,data in V.data():
        rows,sizes=V.system(r)
        base,_=V.system(r,True)
        print(r,'trial',sum(trial(r,m,r0,sizes,t) for m in (1600,1601,2262,3599,3600) for t,r0 in enumerate([rows,base])))
        x=list(zip(*(checkcap(r,m) for m in (1600,1601,2262,1720,1880,2100,2400,2800,3200,3600))))
        print('cap',list(map(sum,x)),'rejections',controls(r,1600,V.clear(rows),sizes,data))
