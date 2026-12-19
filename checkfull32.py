"""Independent calibrations and negative controls for the five remaining dimensions."""
from checkrange66 import trial,moves,gaps,phase,reject
from checksectorsrange66 import tables,control
from checkprimitive80 import bracket_signs,cross
from checksame32 import polarization
from decimal import localcontext
from fractions import Fraction as R
from math import comb as C
import verifyfull32 as V,replayfull32 as A
from full32params import extend,planes,limits
def controls():
    assert V.source('full32')==A.source('full32')
    data=V.source('full32')
    print('complex polarizations',polarization())
    bracket_signs()
    cross()
    count=0
    for m,b,*_ in planes:
        tables(m,b)
        phase(m)
    for r in V.source('sectorsfull32'):
        count+=control(r)
    print('tree changes rejected',count)
    changes=0
    for reader in [V.cover,A.check]:
        for j in range(len(data)):
            changes+=reject(reader,data[:j]+data[j+1:],False)
            bad=data.copy()
            bad[j]=bad[j].copy()
            bad[j][1]+=1
            changes+=reject(reader,bad,False)
    print('coverage rejected',changes)
    n=ng=nm=nt=ns=nl=nx=0
    with localcontext() as ctx:
        ctx.prec=95
        for i,row in enumerate(data):
            m,z,a,h,x,lo,v,w,den,idx,mu=row
            ch=list(gaps(8,8,m-16,v,w))
            assert min(ch)>0
            ng+=len(ch)
            d=[R(*p) for p in w]
            if h:d[2]=R(16*m*(m-15)-h,m*m)
            nm+=moves(8,m,R(x,100),d,R(0),R(a,1000),R(0),R(lo,100))
            ns+=bool(lo);nl+=bool(a)
            if x:
                nt+=trial(8,m,R(x,100),R(0))
                nx+=1
            bad=mu.copy()
            bad[(0,5,7,-1,-2)[i%5]]+=1
            for fn in [V.read,A.read]:n+=reject(fn,row[:-1]+[bad])
    print('paired, moves, caps, edges, square, purity',nt,nm,ng,nx,ns,nl)
    print('multipliers rejected',n)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    with extend(V.active,A.active):controls()
